"""Q2 driver: origin and persistence of multiple diverse TA systems.

The driver explicitly starts with multi-module or amplifiable repertoires,
then varies mutation, duplication, deletion, recombination, CI loss and
antitoxin loss.  Its key readout is whether individual hosts carry multiple
distinct intact systems, not merely whether multiple module copies exist in
the population as a whole.
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from targeted_drivers import common


def run_job(job: dict) -> dict:
    experiment, metrics = common.run_simulation(
        seed=job["seed"],
        parameter_overrides=job["overrides"],
        days=job["days"],
        width=job["width"],
        height=job["height"],
        carrying_capacity=job["capacity"],
        infected_male_fraction=0.25,
        infected_female_fraction=0.25,
        spatial_diagnostics=False,
    )
    repertoire_summary = experiment.cif_repertoire_summary_json()
    repertoire = experiment.repertoire_series
    metrics.update(
        {
            "combo_id": job["combo_id"],
            "seed": job["seed"],
            "toxin_pairs": job["toxin_pairs"],
            "module_copies": job["module_copies"],
            "cin_modules": job["cin_modules"],
            "mutation_rate": job["mutation"],
            "duplication_rate": job["duplication"],
            "deletion_rate": job["deletion"],
            "recombination_rate": job["recombination"],
            "ci_loss_rate": job["ci_loss"],
            "antitoxin_loss_rate": job["antitoxin_loss"],
            "metabolic_cost": job["cost"],
            "intact_modules_registered": repertoire_summary.get("intact", 0),
            "rescue_only_modules_registered": repertoire_summary.get(
                "rescueOnly", 0
            ),
            "orphan_toxin_modules_registered": repertoire_summary.get(
                "orphanToxin", 0
            ),
            "pseudogene_modules_registered": repertoire_summary.get(
                "pseudogene", 0
            ),
            "mean_module_activity": repertoire_summary.get(
                "meanModuleActivity", 0.0
            ),
            "mean_modules_per_strain_final": (
                repertoire.get("meanModulesPerStrain", [0.0])[-1]
                if repertoire.get("meanModulesPerStrain")
                else 0.0
            ),
            "distinct_toxin_variants_final": (
                repertoire.get("distinctToxinVariants", [0.0])[-1]
                if repertoire.get("distinctToxinVariants")
                else 0.0
            ),
            "duplication_events": experiment.repertoire_events.get(
                "duplication", 0
            ),
            "recombination_events": experiment.repertoire_events.get(
                "recombination", 0
            ),
            "deletion_events": experiment.repertoire_events.get(
                "deletion", 0
            ),
            "antitoxin_loss_events": experiment.repertoire_events.get(
                "antitoxin_loss", 0
            ),
            "excision_events": experiment.repertoire_events.get(
                "excision", 0
            ),
        }
    )
    return metrics


def build_jobs(args) -> list[dict]:
    jobs = []
    combo_id = 0
    pairs = common.parse_float_list(args.toxin_pairs, (1.0, 2.0, 3.0))
    copies = common.parse_float_list(args.module_copies, (1.0, 2.0))
    mutations = common.parse_float_list(
        args.mutation_rates, (0.0, 0.001)
    )
    duplications = common.parse_float_list(
        args.duplication_rates, (0.0, 0.001)
    )
    recombinations = common.parse_float_list(
        args.recombination_rates, (0.0, 0.001)
    )
    losses = common.parse_float_list(args.ci_loss_rates, (0.0,))
    anti_losses = common.parse_float_list(
        args.antitoxin_loss_rates, (0.0,)
    )
    deletions = common.parse_float_list(args.deletion_rates, (0.0,))
    costs = common.parse_float_list(args.costs, (0.0, 0.02))
    for pair_count in pairs:
        for copy_count in copies:
            for mutation in mutations:
                for duplication in duplications:
                    for recombination in recombinations:
                        for loss in losses:
                            for anti_loss in anti_losses:
                                for deletion in deletions:
                                    for cost in costs:
                                        for seed_index in range(args.seeds):
                                            overrides = {
                                                "toxin_pairs": int(pair_count),
                                                "module_copies": int(copy_count),
                                                "cin_modules": int(args.cin_modules),
                                                "lock_key_bits": 6,
                                                "ci_kill_rate": 0.9,
                                                "ci_rescue_rate": 1.0,
                                                "relative_fecundity": 0.98,
                                                "maternal_transmission_rate": 0.99,
                                                "relative_survival": 0.95,
                                                "max_clutches": 3,
                                                "metabolic_cost": cost,
                                                "mutation_rate": mutation,
                                                "module_duplication_rate": duplication,
                                                "module_deletion_rate": deletion,
                                                "cif_recombination_rate": recombination,
                                                "ci_loss_rate": loss,
                                                "antitoxin_loss_rate": anti_loss,
                                            }
                                            jobs.append(
                                                {
                                                    "combo_id": combo_id,
                                                    "seed": 8000
                                                    + combo_id * 10
                                                    + seed_index,
                                                    "toxin_pairs": int(pair_count),
                                                    "module_copies": int(copy_count),
                                                    "cin_modules": int(args.cin_modules),
                                                    "mutation": mutation,
                                                    "duplication": duplication,
                                                    "deletion": deletion,
                                                    "recombination": recombination,
                                                    "ci_loss": loss,
                                                    "antitoxin_loss": anti_loss,
                                                    "cost": cost,
                                                    "overrides": overrides,
                                                    "days": args.days,
                                                    "width": args.width,
                                                    "height": args.height,
                                                    "capacity": args.capacity,
                                                }
                                            )
                                        combo_id += 1
    return jobs


def _is_fixed(row: dict) -> bool:
    return int(row.get("fixed", 0) or 0) == 1


def _is_eradicated(row: dict) -> bool:
    return row.get("stop_reason") == "eradicated"


def _has_multi_system_host(row: dict) -> bool:
    return float(row.get("multi_system_host_fraction_final", 0.0) or 0.0) > 0.0


def write_summary(rows: list[dict], path: Path) -> None:
    """Write a Q2-focused summary of multi-system repertoire persistence."""
    lines = [
        "# Q2: How do multiple distinct TA systems arise and persist?",
        "",
        "Open question 2 asks how a single genome can carry 2–3 diverse TA "
        "systems if they are not selected for. This summary distinguishes "
        "module copies from distinct intact systems, reports whether individual "
        "hosts carry multiple systems, and breaks down repertoire retention and "
        "rearrangement by starting multiplicity, amplification, mutation, "
        "duplication, recombination, deletion, CI loss and antitoxin loss.",
    ]
    lines.extend(["", "## Headline outcomes"])
    common.append_metric_table(
        lines,
        rows,
        [
            ("Runs", lambda rs: len(rs)),
            ("Fixation rate (%)", common.percent_metric(_is_fixed)),
            ("Eradication rate (%)", common.percent_metric(_is_eradicated)),
            ("Mean final prevalence", common.mean_metric("final_prevalence")),
            ("Mean modules per strain (final)", common.mean_metric(
                "mean_modules_per_strain_final"
            )),
            ("Mean intact modules per host (final)", common.mean_metric(
                "mean_intact_modules_final"
            )),
            ("Mean distinct intact systems per host (final)", common.mean_metric(
                "mean_distinct_systems_final"
            )),
            ("Mean multi-system host fraction (final, %)", common.mean_percent_metric(
                "multi_system_host_fraction_final"
            )),
            ("Runs with any multi-system host (%)", common.percent_metric(
                _has_multi_system_host
            )),
            ("Mean distinct toxin variants (final)", common.mean_metric(
                "distinct_toxin_variants_final"
            )),
            ("Mean registered intact modules", common.mean_metric(
                "intact_modules_registered"
            )),
            ("Mean registered rescue-only modules", common.mean_metric(
                "rescue_only_modules_registered"
            )),
            ("Mean registered orphan-toxin modules", common.mean_metric(
                "orphan_toxin_modules_registered"
            )),
            ("Mean registered pseudogene modules", common.mean_metric(
                "pseudogene_modules_registered"
            )),
            ("Mean module activity", common.mean_metric("mean_module_activity")),
            ("Mean duplication events", common.mean_metric("duplication_events")),
            ("Mean recombination events", common.mean_metric("recombination_events")),
            ("Mean deletion events", common.mean_metric("deletion_events")),
            ("Mean antitoxin-loss events", common.mean_metric("antitoxin_loss_events")),
            ("Mean CI-loss events", common.mean_metric("ci_loss_events")),
        ],
    )
    group_columns = [
        ("n", lambda rs: len(rs)),
        ("Fixed %", common.percent_metric(_is_fixed)),
        ("Final prevalence", common.mean_metric("final_prevalence")),
        ("Modules/strain final", common.mean_metric("mean_modules_per_strain_final")),
        ("Intact modules/host", common.mean_metric("mean_intact_modules_final")),
        ("Distinct systems/host", common.mean_metric("mean_distinct_systems_final")),
        ("Multi-system hosts %", common.mean_percent_metric(
            "multi_system_host_fraction_final"
        )),
        ("Distinct toxin variants", common.mean_metric("distinct_toxin_variants_final")),
        ("Duplication events", common.mean_metric("duplication_events")),
        ("Recombination events", common.mean_metric("recombination_events")),
        ("Deletion events", common.mean_metric("deletion_events")),
        ("Antitoxin-loss events", common.mean_metric("antitoxin_loss_events")),
    ]
    for key, heading, include_single in (
        ("toxin_pairs", "By starting toxin-antitoxin pairs", True),
        ("module_copies", "By starting module copy number", True),
        ("mutation_rate", "By mutation rate", False),
        ("duplication_rate", "By duplication rate", False),
        ("recombination_rate", "By recombination rate", False),
        ("deletion_rate", "By deletion rate", False),
        ("ci_loss_rate", "By CI loss rate", False),
        ("antitoxin_loss_rate", "By antitoxin loss rate", False),
        ("metabolic_cost", "By metabolic cost", False),
        ("cin_modules", "By cin-like module count", False),
    ):
        common.append_group_table(
            lines,
            rows,
            key,
            group_columns,
            heading=heading,
            include_single=include_single,
        )
    common.append_full_numeric_means(lines, rows)
    common.write_markdown_lines(path, lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_common_arguments(parser)
    parser.set_defaults(workers=min(16, os.cpu_count() or 1))
    parser.add_argument("--toxin-pairs", default="1,2,3")
    parser.add_argument("--module-copies", default="1,2")
    parser.add_argument("--mutation-rates", default="0,0.001")
    parser.add_argument("--duplication-rates", default="0,0.001")
    parser.add_argument("--recombination-rates", default="0,0.001")
    parser.add_argument("--ci-loss-rates", default="0")
    parser.add_argument("--antitoxin-loss-rates", default="0")
    parser.add_argument("--deletion-rates", default="0")
    parser.add_argument("--costs", default="0,0.02")
    parser.add_argument(
        "--cin-modules", type=int, default=0,
        help="Number of monomorphic cin-like modules per strain.",
    )
    parser.add_argument("--width", type=int, default=12)
    parser.add_argument("--height", type=int, default=12)
    parser.add_argument("--capacity", type=int, default=16)
    args = parser.parse_args(argv)
    if args.days < 0 or args.seeds < 1:
        parser.error("--days must be non-negative and --seeds positive")
    jobs = build_jobs(args)
    if args.limit:
        jobs = jobs[: args.limit]
    csv_path, md_path = common.default_paths(
        "[2] multi_system_repertoire", args.output, args.summary
    )
    print(
        f"Q2 multi_system_repertoire: {len(jobs)} job(s) queued; "
        f"days={args.days}, workers={args.workers}",
        flush=True,
    )
    rows = common.execute_jobs(
        run_job,
        jobs,
        args.workers,
        progress_label="Q2 multi_system_repertoire",
    )
    common.write_csv(rows, csv_path)
    write_summary(rows, md_path)
    print(f"Wrote {csv_path} ({len(rows)} runs)")
    print(f"Wrote {md_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
