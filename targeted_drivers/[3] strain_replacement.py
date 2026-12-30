"""Q3 driver: emergence and replacement of competing CI systems.

The driver seeds a resident CI strain and introduces a rare, distinct
specificity strain into uninfected hosts.  It can also be used to test
emergence-like treatments by varying mutation/recombination/LGT options in
the resident background.  The output classifies descendant lineages by their
introduction root and reports invasion frequency and takeover timing.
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


def _root_map(experiment) -> dict[int, int]:
    """Build parent-chain roots from registered strain metadata."""
    parent: dict[int, int | None] = {}
    for metadata in experiment.strain_metadata.values():
        sid = int(metadata.get("strainId", 0))
        parent_id = metadata.get("parentStrainId")
        parent[sid] = int(parent_id) if parent_id is not None else None

    def root(sid: int) -> int:
        seen = set()
        current = sid
        while parent.get(current) is not None and current not in seen:
            seen.add(current)
            current = int(parent[current])
        return current

    return {sid: root(sid) for sid in parent}


def _frequency_series(experiment, roots: set[int], root_map: dict[int, int]):
    series = []
    for frame in experiment.strain_frequency_over_time:
        total = 0.0
        for key, value in frame.items():
            try:
                strain_id = int(str(key).replace("strain-", ""))
            except ValueError:
                continue
            if root_map.get(strain_id, strain_id) in roots:
                total += float(value)
        series.append(min(1.0, max(0.0, total)))
    return series


def run_job(job: dict) -> dict:
    seed_spec = {
        "name": "invader",
        "day": job["intro_day"],
        "fraction": job["invader_fraction"],
        "sex": "both",
        "target": "uninfected",
        "overrides": {
            "ci_kill_rate": job["invader_kill"],
            "relative_fecundity": job["invader_fecundity"],
            "maternal_transmission_rate": job["invader_transmission"],
            "metabolic_cost": job["invader_cost"],
            "lock_key_bits": 8,
        },
    }
    experiment, metrics = common.run_simulation(
        seed=job["seed"],
        parameter_overrides=job["overrides"],
        days=job["days"],
        width=job["width"],
        height=job["height"],
        carrying_capacity=job["capacity"],
        infected_male_fraction=job["resident_prevalence"],
        infected_female_fraction=job["resident_prevalence"],
        strain_seeds=(seed_spec,),
        spatial_diagnostics=False,
    )
    root_map = _root_map(experiment)
    invader_roots = {
        int(event["strainId"])
        for event in experiment.introduction_events
        if event.get("name") == "invader"
    }
    resident_roots = {
        int(metadata.get("strainId", 0))
        for metadata in experiment.strain_metadata.values()
        if metadata.get("origin") == "founder"
    }
    invader_series = _frequency_series(
        experiment, invader_roots, root_map
    )
    final_counts = experiment.final_strain_counts
    total = experiment.final_population_size
    invader_final = sum(
        count
        for sid, count in final_counts.items()
        if root_map.get(sid, sid) in invader_roots
    )
    resident_final = sum(
        count
        for sid, count in final_counts.items()
        if root_map.get(sid, sid) in resident_roots
    )
    time_to_50 = next(
        (day for day, value in enumerate(invader_series) if value >= 0.50),
        None,
    )
    time_to_95 = next(
        (day for day, value in enumerate(invader_series) if value >= 0.95),
        None,
    )
    metrics.update(
        {
            "combo_id": job["combo_id"],
            "seed": job["seed"],
            "resident_kill": job["resident_kill"],
            "invader_kill": job["invader_kill"],
            "resident_prevalence": job["resident_prevalence"],
            "invader_fraction": job["invader_fraction"],
            "invader_cost": job["invader_cost"],
            "invader_fecundity": job["invader_fecundity"],
            "invader_transmission": job["invader_transmission"],
            "intro_day": job["intro_day"],
            "migration_rate": job["migration"],
            "invader_final_frequency": (
                invader_final / total if total else 0.0
            ),
            "resident_final_frequency": (
                resident_final / total if total else 0.0
            ),
            "invader_final_carriers": invader_final,
            "resident_final_carriers": resident_final,
            "invader_time_to_50": time_to_50,
            "invader_time_to_95": time_to_95,
            "invader_fixed": int(time_to_95 is not None),
            "resident_extinct": int(bool(total) and resident_final == 0),
            "coinfection_final": (
                experiment.coinfection_frequency_over_time[-1]
                if experiment.coinfection_frequency_over_time
                else 0.0
            ),
        }
    )
    return metrics


def build_jobs(args) -> list[dict]:
    jobs = []
    combo_id = 0
    resident_kills = common.parse_float_list(
        args.resident_kill_rates, (0.4, 0.9)
    )
    invader_kills = common.parse_float_list(
        args.invader_kill_rates, (0.4, 0.95)
    )
    invader_fractions = common.parse_float_list(
        args.invader_fractions, (0.02, 0.1)
    )
    intro_days = [int(part) for part in args.intro_days.split(",") if part]
    prevalences = common.parse_float_list(
        args.resident_prevalences, (0.05, 0.3)
    )
    migrations = common.parse_float_list(args.migrations, (0.2, 1.0))
    invader_costs = common.parse_float_list(args.invader_costs, (0.0, 0.05))
    invader_fecundities = common.parse_float_list(
        args.invader_fecundities, (0.95, 1.0)
    )
    invader_transmissions = common.parse_float_list(
        args.invader_transmissions, (0.95, 0.99)
    )
    for resident_kill in resident_kills:
        for invader_kill in invader_kills:
            for invader_fraction in invader_fractions:
                for intro_day in intro_days:
                    for prevalence in prevalences:
                        for migration in migrations:
                            for invader_cost in invader_costs:
                                for invader_fecundity in invader_fecundities:
                                    for invader_transmission in invader_transmissions:
                                        for seed_index in range(args.seeds):
                                            overrides = {
                                                "ci_kill_rate": resident_kill,
                                                "ci_rescue_rate": 1.0,
                                                "relative_fecundity": 0.98,
                                                "maternal_transmission_rate": 0.99,
                                                "relative_survival": 0.95,
                                                "max_clutches": 3,
                                                "lock_key_bits": 8,
                                                "migration_rate": migration,
                                                "post_fixation_days": args.days,
                                            }
                                            jobs.append(
                                                {
                                                    "combo_id": combo_id,
                                                    "seed": 9000
                                                    + combo_id * 10
                                                    + seed_index,
                                                    "resident_kill": resident_kill,
                                                    "invader_kill": invader_kill,
                                                    "resident_prevalence": prevalence,
                                                    "invader_fraction": invader_fraction,
                                                    "invader_fecundity": invader_fecundity,
                                                    "invader_transmission": invader_transmission,
                                                    "invader_cost": invader_cost,
                                                    "intro_day": intro_day,
                                                    "migration": migration,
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
    return int(row.get("invader_fixed", 0) or 0) == 1


def _resident_extinct(row: dict) -> bool:
    return int(row.get("resident_extinct", 0) or 0) == 1


def _invader_established(row: dict) -> bool:
    return int(row.get("invader_final_carriers", 0) or 0) > 0


def _invader_reached_50(row: dict) -> bool:
    return row.get("invader_time_to_50") not in (None, "")


def _invader_reached_95(row: dict) -> bool:
    return row.get("invader_time_to_95") not in (None, "")


def _full_replacement(row: dict) -> bool:
    return _is_fixed(row) and _resident_extinct(row)


def _coexists(row: dict) -> bool:
    return (
        _invader_established(row)
        and int(row.get("resident_final_carriers", 0) or 0) > 0
    )


def _outcome(row: dict) -> str:
    """Classify a run into mutually exclusive replacement outcomes."""
    invader = int(row.get("invader_final_carriers", 0) or 0)
    resident = int(row.get("resident_final_carriers", 0) or 0)
    fixed = _is_fixed(row)
    if fixed and _resident_extinct(row):
        return "Takeover: invader ≥95%, resident extinct"
    if fixed:
        return "Invader ≥95%, resident still present"
    if invader > 0 and resident > 0:
        return "Coexistence (both present, invader <95%)"
    if invader > 0:
        return "Invader present only (<95%)"
    if resident > 0:
        return "Resident only"
    return "No carriers / empty final population"


def write_summary(rows: list[dict], path: Path) -> None:
    """Write a Q3-focused summary of novel CI strain sweeps/replacement."""
    lines = [
        "# Q3: Can novel CI systems emerge and take over residents?",
        "",
        "Open question 3 asks whether we can model sweeps of new CI systems. "
        "This summary follows a rare, distinct-specificity invader introduced "
        "into uninfected hosts: whether it establishes, crosses 50% and 95%, "
        "drives the resident extinct, coexists, or disappears, and how those "
        "outcomes depend on introduction timing/fraction, CI strength, "
        "resident prevalence, cost, transmission and migration.",
    ]
    group_columns = [
        ("n", lambda rs: len(rs)),
        ("Established %", common.percent_metric(_invader_established)),
        ("Reached ≥50% %", common.percent_metric(_invader_reached_50)),
        ("Reached ≥95% %", common.percent_metric(_invader_reached_95)),
        ("Full replacement %", common.percent_metric(_full_replacement)),
        ("Resident extinct %", common.percent_metric(_resident_extinct)),
        ("Both strains present %", common.percent_metric(_coexists)),
        ("Invader final %", common.mean_percent_metric("invader_final_frequency")),
        ("Resident final %", common.mean_percent_metric("resident_final_frequency")),
        ("Time to 50% (days)", common.mean_metric("invader_time_to_50")),
        ("Time to 95% (days)", common.mean_metric("invader_time_to_95")),
        ("Coinfection final %", common.mean_percent_metric("coinfection_final")),
        ("Final prevalence", common.mean_metric("final_prevalence")),
    ]
    lines.extend(["", "## Headline outcomes"])
    common.append_metric_table(
        lines,
        rows,
        [
            ("Runs", lambda rs: len(rs)),
            ("Runs with successful introduction (%)", common.percent_metric(
                lambda row: int(row.get("introduction_count", 0) or 0) > 0
            )),
            ("Invader established at end (%)", common.percent_metric(
                _invader_established
            )),
            ("Invader crossed 50% (%)", common.percent_metric(_invader_reached_50)),
            ("Invader crossed 95% (%)", common.percent_metric(_invader_reached_95)),
            ("Full replacement (%)", common.percent_metric(_full_replacement)),
            ("Resident extinct (%)", common.percent_metric(_resident_extinct)),
            ("Both strains present at end (%)", common.percent_metric(_coexists)),
            ("Mean invader final frequency (%)", common.mean_percent_metric(
                "invader_final_frequency"
            )),
            ("Mean resident final frequency (%)", common.mean_percent_metric(
                "resident_final_frequency"
            )),
            ("Mean time to 50% (days, reached runs)", common.mean_metric(
                "invader_time_to_50"
            )),
            ("Mean time to 95% (days, reached runs)", common.mean_metric(
                "invader_time_to_95"
            )),
            ("Mean coinfection final (%)", common.mean_percent_metric(
                "coinfection_final"
            )),
            ("Mean final prevalence", common.mean_metric("final_prevalence")),
        ],
    )

    lines.extend(["", "## Final competition outcomes"])
    # Compute categories directly from the mutually exclusive classifier so
    # the table always sums to the number of runs, including debug limits.
    category_order = [
        "Takeover: invader ≥95%, resident extinct",
        "Invader ≥95%, resident still present",
        "Coexistence (both present, invader <95%)",
        "Invader present only (<95%)",
        "Resident only",
        "No carriers / empty final population",
    ]
    outcome_counts = {name: 0 for name in category_order}
    for row in rows:
        outcome_counts[_outcome(row)] += 1
    outcome_body = [
        [
            name,
            count,
            (100.0 * count / len(rows)) if rows else None,
        ]
        for name, count in outcome_counts.items()
    ]
    common.append_table(
        lines,
        ["Outcome", "Runs", "% of runs"],
        outcome_body,
    )

    for key, heading, include_single in (
        ("invader_kill", "By invader CI kill rate", True),
        ("resident_kill", "By resident CI kill rate", False),
        ("invader_fraction", "By invader introduction fraction", False),
        ("intro_day", "By invader introduction day", False),
        ("resident_prevalence", "By resident initial prevalence", False),
        ("invader_cost", "By invader metabolic cost", False),
        ("invader_fecundity", "By invader relative fecundity", False),
        ("invader_transmission", "By invader maternal transmission", False),
        ("migration_rate", "By migration rate", False),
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
    parser.add_argument("--resident-kill-rates", default="0.4,0.9")
    parser.add_argument("--invader-kill-rates", default="0.4,0.95")
    parser.add_argument("--invader-fractions", default="0.02,0.1")
    parser.add_argument("--intro-days", default="0,100")
    parser.add_argument("--resident-prevalences", default="0.05,0.3")
    parser.add_argument("--migrations", default="0.2,1.0")
    parser.add_argument("--invader-costs", default="0,0.05")
    parser.add_argument("--invader-fecundities", default="0.95,1.0")
    parser.add_argument("--invader-transmissions", default="0.95,0.99")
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
        "[3] strain_replacement", args.output, args.summary
    )
    print(
        f"Q3 strain_replacement: {len(jobs)} job(s) queued; "
        f"days={args.days}, workers={args.workers}",
        flush=True,
    )
    rows = common.execute_jobs(
        run_job,
        jobs,
        args.workers,
        progress_label="Q3 strain_replacement",
    )
    common.write_csv(rows, csv_path)
    write_summary(rows, md_path)
    print(f"Wrote {csv_path} ({len(rows)} runs)")
    print(f"Wrote {md_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
