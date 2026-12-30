"""Q6 driver: horizontal TA transfer and host-genome antidote capture.

Starts every infected host with two co-infecting strains so the engine's
co-infection-dependent LGT pathway is active.  It separates host chromosomal
antidote capture from strain-to-strain intact-module transfer, tracks the
spread of host-encoded antidotes, and records spatial/population effects.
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
        infected_male_fraction=job["p0"],
        infected_female_fraction=job["p0"],
        spatial_diagnostics=True,
    )
    history = experiment.spatial_history
    if history:
        metrics.update(
            {
                "mean_census": sum(row["census"] for row in history)
                / len(history),
                "mean_occupied_cells": sum(
                    row["occupiedCells"] for row in history
                )
                / len(history),
                "min_occupied_cells": min(
                    row["occupiedCells"] for row in history
                ),
                "population_fraction_of_capacity": (
                    history[-1]["census"] / history[-1]["carryingCapacity"]
                    if history[-1]["carryingCapacity"]
                    else 0.0
                ),
                "final_occupied_cell_fraction": (
                    history[-1]["occupiedCells"] / history[-1]["totalCells"]
                    if history[-1]["totalCells"]
                    else 0.0
                ),
                "final_infected_cell_fraction": (
                    history[-1]["infectedCells"] / history[-1]["totalCells"]
                    if history[-1]["totalCells"]
                    else 0.0
                ),
                "mean_infected_cell_fraction": (
                    sum(
                        row["infectedCells"] / row["totalCells"]
                        for row in history
                        if row["totalCells"]
                    )
                    / len(history)
                ),
                "mean_cell_prevalence": sum(
                    row["meanCellPrevalence"] for row in history
                )
                / len(history),
                "total_eggs_laid": sum(row["eggsLaid"] for row in history),
                "total_births": sum(row["births"] for row in history),
                "total_natural_deaths": sum(
                    row["naturalDeaths"] for row in history
                ),
                "total_culled": sum(row["culled"] for row in history),
                "total_bottleneck_losses": sum(
                    row["bottleneckLosses"] for row in history
                ),
            }
        )
    else:
        metrics.update(
            {
                "mean_census": 0.0,
                "mean_occupied_cells": 0.0,
                "min_occupied_cells": 0,
                "population_fraction_of_capacity": 0.0,
                "final_occupied_cell_fraction": 0.0,
                "final_infected_cell_fraction": 0.0,
                "mean_infected_cell_fraction": 0.0,
                "mean_cell_prevalence": 0.0,
                "total_eggs_laid": 0,
                "total_births": 0,
                "total_natural_deaths": 0,
                "total_culled": 0,
                "total_bottleneck_losses": 0,
            }
        )
    metrics.update(
        {
            "combo_id": job["combo_id"],
            "seed": job["seed"],
            "lgt_rate": job["lgt_rate"],
            "host_antidote_capture_rate": job["capture_rate"],
            "strain_module_transfer_rate": job["transfer_rate"],
            "horizontal_transmission_rate": job["horizontal_rate"],
            "host_antidote_rate": job["antidote_rate"],
            "migration_rate": job["migration"],
            "initial_prevalence": job["p0"],
            "host_antidote_carrier_fraction": (
                experiment.host_antidote_frequency_over_time[-1]
                if experiment.host_antidote_frequency_over_time
                else 0.0
            ),
            "coinfection_fraction_final": (
                experiment.coinfection_frequency_over_time[-1]
                if experiment.coinfection_frequency_over_time
                else 0.0
            ),
            "local_relatedness_final": (
                experiment.local_relatedness_over_time[-1]
                if experiment.local_relatedness_over_time
                else 0.0
            ),
            "capture_event_fraction": (
                experiment.host_antidote_capture_events
                / experiment.lgt_events
                if experiment.lgt_events
                else 0.0
            ),
        }
    )
    return metrics


def build_jobs(args) -> list[dict]:
    jobs = []
    combo_id = 0
    lgt_rates = common.parse_float_list(args.lgt_rates, (0.0, 0.001, 0.01))
    capture_rates = common.parse_float_list(args.capture_rates, (-1.0,))
    transfer_rates = common.parse_float_list(args.transfer_rates, (-1.0,))
    horizontal_rates = common.parse_float_list(
        args.horizontal_transfer_rates, (0.0,)
    )
    antidote_rates = common.parse_float_list(args.host_antidote_rates, (0.0, 0.1))
    migrations = common.parse_float_list(args.migrations, (0.5, 1.0))
    prevalences = common.parse_float_list(args.prevalences, (0.25,))
    for lgt_rate in lgt_rates:
        for capture_rate in capture_rates:
            for transfer_rate in transfer_rates:
                for horizontal_rate in horizontal_rates:
                    for antidote_rate in antidote_rates:
                        for migration in migrations:
                            for p0 in prevalences:
                                for seed_index in range(args.seeds):
                                    overrides = {
                                        "ci_kill_rate": 0.9,
                                        "ci_rescue_rate": 1.0,
                                        "relative_fecundity": 1.0,
                                        "maternal_transmission_rate": 0.99,
                                        "relative_survival": 0.95,
                                        "max_clutches": 3,
                                        "founder_strain_count": 2,
                                        "secondary_strain_config": {
                                            "ci_kill_rate": 0.75,
                                            "relative_fecundity": 0.98,
                                        },
                                        "lock_key_bits": 8,
                                        "lgt_rate": lgt_rate,
                                        "host_antidote_capture_rate": capture_rate,
                                        "strain_module_transfer_rate": transfer_rate,
                                        "horizontal_transmission_rate": horizontal_rate,
                                        "host_antidote_rate": antidote_rate,
                                        "host_antidote_cost": 0.0,
                                        "migration_rate": migration,
                                    }
                                    jobs.append(
                                        {
                                            "combo_id": combo_id,
                                            "seed": 11000
                                            + combo_id * 10
                                            + seed_index,
                                            "lgt_rate": lgt_rate,
                                            "capture_rate": capture_rate,
                                            "transfer_rate": transfer_rate,
                                            "horizontal_rate": horizontal_rate,
                                            "antidote_rate": antidote_rate,
                                            "migration": migration,
                                            "p0": p0,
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


def _capture_positive(row: dict) -> bool:
    return int(row.get("host_antidote_capture_events", 0) or 0) > 0


def _transfer_positive(row: dict) -> bool:
    return int(row.get("strain_module_transfer_events", 0) or 0) > 0


def _horizontal_positive(row: dict) -> bool:
    return int(row.get("horizontal_transfer_events", 0) or 0) > 0


def _antidote_carrier_positive(row: dict) -> bool:
    return float(row.get("host_antidote_carrier_fraction", 0.0) or 0.0) > 0.0


def write_summary(rows: list[dict], path: Path) -> None:
    """Write a Q6-focused summary of horizontal TA transfer and CI/space."""
    lines = [
        "# Q6: How does horizontal toxin-antitoxin transfer affect CI and populations?",
        "",
        "Open question 6 asks whether we can model horizontal transfer of "
        "toxin-antitoxin genes into host genomes and how it affects CI and "
        "population structure. This summary reports host chromosomal antidote "
        "capture and intact strain-module transfer separately, tracks the "
        "spread of host-encoded antidotes and co-infection, and compares final "
        "CI strength, prevalence/fixation, population size/carrying capacity, "
        "cell occupancy/prevalence and local relatedness. A rate of -1 for "
        "capture or module transfer means the driver used --lgt-rate for that "
        "process; non-negative values isolate the two mechanisms.",
    ]
    activity_columns = [
        ("n", lambda rs: len(rs)),
        ("Capture runs %", common.percent_metric(_capture_positive)),
        ("Transfer runs %", common.percent_metric(_transfer_positive)),
        ("Capture events", common.mean_metric("host_antidote_capture_events")),
        ("Transfer events", common.mean_metric("strain_module_transfer_events")),
        ("Horizontal events", common.mean_metric("horizontal_transfer_events")),
        ("Antidote carriers %", common.mean_percent_metric(
            "host_antidote_carrier_fraction"
        )),
        ("Multi-antidote hosts %", common.mean_percent_metric(
            "multi_antidote_host_fraction_final"
        )),
        ("Antidote alleles", common.mean_metric(
            "mean_host_antidote_alleles_final"
        )),
        ("Capture share of LGT %", common.mean_percent_metric(
            "capture_event_fraction"
        )),
        ("Coinfection final %", common.mean_percent_metric(
            "coinfection_fraction_final"
        )),
    ]
    impact_columns = [
        ("n", lambda rs: len(rs)),
        ("Fixed %", common.percent_metric(_is_fixed)),
        ("Final prevalence", common.mean_metric("final_prevalence")),
        ("Final CI kill P50", common.mean_metric("final_ci_kill_p50")),
        ("Final effective CI P50", common.mean_metric("final_effective_ci_p50")),
        ("Final pop/cap %", common.mean_percent_metric(
            "population_fraction_of_capacity"
        )),
        ("Final occupied %", common.mean_percent_metric(
            "final_occupied_cell_fraction"
        )),
        ("Final infected cells %", common.mean_percent_metric(
            "final_infected_cell_fraction"
        )),
        ("Mean cell prevalence", common.mean_metric("mean_cell_prevalence")),
        ("Mean births", common.mean_metric("total_births")),
        ("Relatedness", common.mean_metric("local_relatedness_final")),
    ]
    lines.extend(["", "## Headline outcomes"])
    common.append_metric_table(
        lines,
        rows,
        [
            ("Runs", lambda rs: len(rs)),
            ("Runs with host-antidote capture (%)", common.percent_metric(
                _capture_positive
            )),
            ("Runs with strain-module transfer (%)", common.percent_metric(
                _transfer_positive
            )),
            ("Runs with horizontal transmission (%)", common.percent_metric(
                _horizontal_positive
            )),
            ("Runs with host-antidote carriers (%)", common.percent_metric(
                _antidote_carrier_positive
            )),
            ("Mean host-antidote capture events", common.mean_metric(
                "host_antidote_capture_events"
            )),
            ("Mean strain-module transfer events", common.mean_metric(
                "strain_module_transfer_events"
            )),
            ("Mean total LGT events", common.mean_metric("lgt_events")),
            ("Mean horizontal transmission events", common.mean_metric(
                "horizontal_transfer_events"
            )),
            ("Mean host-antidote carrier fraction (%)", common.mean_percent_metric(
                "host_antidote_carrier_fraction"
            )),
            ("Mean hosts with ≥2 antidotes (%)", common.mean_percent_metric(
                "multi_antidote_host_fraction_final"
            )),
            ("Mean host-antidote alleles per host", common.mean_metric(
                "mean_host_antidote_alleles_final"
            )),
            ("Mean capture share of LGT events (%)", common.mean_percent_metric(
                "capture_event_fraction"
            )),
            ("Mean co-infection final (%)", common.mean_percent_metric(
                "coinfection_fraction_final"
            )),
            ("Mean final prevalence", common.mean_metric("final_prevalence")),
            ("Fixation rate (%)", common.percent_metric(_is_fixed)),
            ("Eradication rate (%)", common.percent_metric(_is_eradicated)),
            ("Mean final CI kill P50", common.mean_metric("final_ci_kill_p50")),
            ("Mean final effective CI P50", common.mean_metric(
                "final_effective_ci_p50"
            )),
            ("Mean final population size", common.mean_metric(
                "final_population_size"
            )),
            ("Mean final pop/cap (%)", common.mean_percent_metric(
                "population_fraction_of_capacity"
            )),
            ("Mean final occupied cells (%)", common.mean_percent_metric(
                "final_occupied_cell_fraction"
            )),
            ("Mean final infected cells (%)", common.mean_percent_metric(
                "final_infected_cell_fraction"
            )),
            ("Mean infected cells over run (%)", common.mean_percent_metric(
                "mean_infected_cell_fraction"
            )),
            ("Mean cell prevalence", common.mean_metric("mean_cell_prevalence")),
            ("Mean total births", common.mean_metric("total_births")),
            ("Mean total natural deaths", common.mean_metric(
                "total_natural_deaths"
            )),
            ("Mean total culled", common.mean_metric("total_culled")),
            ("Mean final local relatedness", common.mean_metric(
                "local_relatedness_final"
            )),
            ("Mean migration distance", common.mean_metric(
                "mean_migration_distance"
            )),
        ],
    )
    for key, label, include_single in (
        ("lgt_rate", "LGT rate", True),
        ("host_antidote_capture_rate", "host-antidote capture rate", False),
        ("strain_module_transfer_rate", "strain-module transfer rate", False),
        ("horizontal_transmission_rate", "horizontal transmission rate", False),
        ("host_antidote_rate", "host antidote seeding rate", True),
        ("migration_rate", "migration rate", True),
        ("initial_prevalence", "initial prevalence", False),
    ):
        common.append_group_table(
            lines,
            rows,
            key,
            activity_columns,
            heading=f"By {label}: transfer and capture activity",
            include_single=include_single,
        )
        common.append_group_table(
            lines,
            rows,
            key,
            impact_columns,
            heading=f"By {label}: CI and population consequences",
            include_single=include_single,
        )
    common.append_full_numeric_means(lines, rows)
    common.write_markdown_lines(path, lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_common_arguments(parser)
    parser.set_defaults(workers=min(16, os.cpu_count() or 1))
    parser.add_argument("--lgt-rates", default="0,0.001,0.01")
    parser.add_argument(
        "--capture-rates", default="-1",
        help="Host-antidote capture rate; -1 uses --lgt-rate.",
    )
    parser.add_argument(
        "--transfer-rates", default="-1",
        help="Strain-module transfer rate; -1 uses --lgt-rate.",
    )
    parser.add_argument("--horizontal-transfer-rates", default="0")
    parser.add_argument("--host-antidote-rates", default="0,0.1")
    parser.add_argument("--migrations", default="0.5,1.0")
    parser.add_argument("--prevalences", default="0.25")
    parser.add_argument("--width", type=int, default=10)
    parser.add_argument("--height", type=int, default=10)
    parser.add_argument("--capacity", type=int, default=12)
    args = parser.parse_args(argv)
    if args.days < 0 or args.seeds < 1:
        parser.error("--days must be non-negative and --seeds positive")
    jobs = build_jobs(args)
    if args.limit:
        jobs = jobs[: args.limit]
    csv_path, md_path = common.default_paths(
        "[6] horizontal_transfer", args.output, args.summary
    )
    print(
        f"Q6 horizontal_transfer: {len(jobs)} job(s) queued; "
        f"days={args.days}, workers={args.workers}",
        flush=True,
    )
    rows = common.execute_jobs(
        run_job,
        jobs,
        args.workers,
        progress_label="Q6 horizontal_transfer",
    )
    common.write_csv(rows, csv_path)
    write_summary(rows, md_path)
    print(f"Wrote {csv_path} ({len(rows)} runs)")
    print(f"Wrote {md_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
