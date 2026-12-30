"""Q5 driver: CI perturbations and spatial/population structure.

Runs a focused set of CI-strength/CI-model/host-antidote/cost/migration
treatments with opt-in spatial diagnostics and reports abundance relative to
carrying capacity, per-cell occupancy and prevalence, local extinction and
daily reproduction/death counters.
"""

from __future__ import annotations

import argparse
import itertools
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
                "min_census": min(row["census"] for row in history),
                "mean_occupied_cells": sum(
                    row["occupiedCells"] for row in history
                )
                / len(history),
                "min_occupied_cells": min(
                    row["occupiedCells"] for row in history
                ),
                "mean_infected_cells": sum(
                    row["infectedCells"] for row in history
                )
                / len(history),
                "max_infected_cells": max(
                    row["infectedCells"] for row in history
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
                "population_fraction_of_capacity": (
                    history[-1]["census"] / history[-1]["carryingCapacity"]
                    if history[-1]["carryingCapacity"]
                    else 0.0
                ),
                "mean_census_fraction_of_capacity": (
                    sum(
                        row["census"] / row["carryingCapacity"]
                        for row in history
                        if row["carryingCapacity"]
                    )
                    / len(history)
                ),
                "final_occupied_cell_fraction": (
                    history[-1]["occupiedCells"] / history[-1]["totalCells"]
                    if history[-1]["totalCells"]
                    else 0.0
                ),
                "final_empty_cell_fraction": (
                    history[-1]["emptyCells"] / history[-1]["totalCells"]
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
            }
        )
    else:
        metrics.update(
            {
                "mean_census": 0.0,
                "min_census": 0,
                "mean_occupied_cells": 0.0,
                "min_occupied_cells": 0,
                "mean_infected_cells": 0.0,
                "max_infected_cells": 0,
                "mean_cell_prevalence": 0.0,
                "total_eggs_laid": 0,
                "total_births": 0,
                "total_natural_deaths": 0,
                "total_culled": 0,
                "total_bottleneck_losses": 0,
                "population_fraction_of_capacity": 0.0,
                "mean_census_fraction_of_capacity": 0.0,
                "final_occupied_cell_fraction": 0.0,
                "final_empty_cell_fraction": 0.0,
                "final_infected_cell_fraction": 0.0,
                "mean_infected_cell_fraction": 0.0,
            }
        )
    metrics.update(
        {
            "combo_id": job["combo_id"],
            "seed": job["seed"],
            "ci_kill_rate": job["kill"],
            "ci_model": job["ci_model"],
            "ci_rescue_rate": job["rescue"],
            "ci_loss_rate": job["ci_loss"],
            "metabolic_cost": job["cost"],
            "ci_strength_cost": job["strength_cost"],
            "relative_fecundity": job["fecundity"],
            "relative_survival": job["survival"],
            "migration_rate": job["migration"],
            "elevation_traversal_probability": job["elevation"],
            "bottleneck_survival": job["bottleneck"],
            "initial_prevalence": job["p0"],
            "host_antidote_rate": job["antidote_rate"],
            "host_antidote_carrier_fraction": (
                experiment.host_antidote_frequency_over_time[-1]
                if experiment.host_antidote_frequency_over_time
                else 0.0
            ),
            "local_relatedness_final": (
                experiment.local_relatedness_over_time[-1]
                if experiment.local_relatedness_over_time
                else 0.0
            ),
            "effective_female_population_size": (
                experiment.effective_female_population_size()
            ),
        }
    )
    return metrics


def build_jobs(args) -> list[dict]:
    jobs = []
    combo_id = 0
    kills = common.parse_float_list(args.ci_kill_rates, (0.3, 0.7, 0.95))
    models = tuple(part.strip() for part in args.ci_models.split(",") if part)
    rescues = common.parse_float_list(args.ci_rescue_rates, (1.0,))
    ci_losses = common.parse_float_list(args.ci_loss_rates, (0.0,))
    costs = common.parse_float_list(args.metabolic_costs, (0.0, 0.05))
    strength_costs = common.parse_float_list(args.ci_strength_costs, (0.0,))
    fecundities = common.parse_float_list(args.fecundities, (1.0,))
    survivals = common.parse_float_list(args.survivals, (1.0,))
    migrations = common.parse_float_list(args.migrations, (0.15, 1.0))
    elevations = common.parse_float_list(
        args.elevation_probabilities, (0.25,)
    )
    bottlenecks = common.parse_float_list(
        args.bottleneck_survivals, (1.0,)
    )
    prevalences = common.parse_float_list(args.prevalences, (0.25,))
    antidote_rates = common.parse_float_list(args.host_antidote_rates, (0.0, 0.2))
    axis_product = itertools.product(
        kills,
        models,
        rescues,
        ci_losses,
        costs,
        strength_costs,
        fecundities,
        survivals,
        migrations,
        elevations,
        bottlenecks,
        prevalences,
        antidote_rates,
    )
    for (
        kill,
        model,
        rescue,
        ci_loss,
        cost,
        strength_cost,
        fecundity,
        survival,
        migration,
        elevation,
        bottleneck,
        p0,
        antidote_rate,
    ) in axis_product:
        for seed_index in range(args.seeds):
            overrides = {
                "ci_kill_rate": kill,
                "ci_rescue_rate": rescue,
                "ci_loss_rate": ci_loss,
                "ci_model": model,
                "relative_fecundity": fecundity,
                "maternal_transmission_rate": 0.999,
                "relative_survival": survival,
                "max_clutches": 3,
                "metabolic_cost": cost,
                "ci_strength_cost": strength_cost,
                "migration_rate": migration,
                "elevation_min_traversal_probability": elevation,
                "bottleneck_survival": bottleneck,
                "bottleneck_period": (
                    0 if bottleneck >= 1.0 else 10
                ),
                "host_antidote_rate": antidote_rate,
                "host_antidote_cost": 0.0,
            }
            jobs.append(
                {
                    "combo_id": combo_id,
                    "seed": 10000 + combo_id * 10 + seed_index,
                    "kill": kill,
                    "ci_model": model,
                    "rescue": rescue,
                    "ci_loss": ci_loss,
                    "cost": cost,
                    "strength_cost": strength_cost,
                    "fecundity": fecundity,
                    "survival": survival,
                    "migration": migration,
                    "elevation": elevation,
                    "bottleneck": bottleneck,
                    "p0": p0,
                    "antidote_rate": antidote_rate,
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


def _is_day_limit(row: dict) -> bool:
    return row.get("stop_reason") == "day_limit"


def write_summary(rows: list[dict], path: Path) -> None:
    """Write a Q5-focused summary of CI effects on population structure."""
    lines = [
        "# Q5: How do CI parameters alter population and spatial structure?",
        "",
        "Open question 5 asks how CI perturbations change insect population "
        "structure, whether infected populations are replaced, whether regions "
        "are wiped out, and how infections affect fecundity, reproduction and "
        "carrying capacity. This summary highlights extinction/eradication, "
        "final census relative to carrying capacity, occupied and infected cell "
        "fractions, minimum occupancy, reproduction and culling totals, and "
        "local relatedness. This driver uses one strain; strain replacement is "
        "addressed by the Q3 driver.",
    ]
    lines.extend(["", "## Headline population outcomes"])
    common.append_metric_table(
        lines,
        rows,
        [
            ("Runs", lambda rs: len(rs)),
            ("Fixation rate (%)", common.percent_metric(_is_fixed)),
            ("Eradication rate (%)", common.percent_metric(_is_eradicated)),
            ("Day-limit rate (%)", common.percent_metric(_is_day_limit)),
            ("Mean final prevalence", common.mean_metric("final_prevalence")),
            ("Mean final population size", common.mean_metric("final_population_size")),
            ("Mean final census / carrying capacity (%)", common.mean_percent_metric(
                "population_fraction_of_capacity"
            )),
            ("Mean census / carrying capacity over run (%)", common.mean_percent_metric(
                "mean_census_fraction_of_capacity"
            )),
            ("Mean final occupied cells (%)", common.mean_percent_metric(
                "final_occupied_cell_fraction"
            )),
            ("Mean final empty cells (%)", common.mean_percent_metric(
                "final_empty_cell_fraction"
            )),
            ("Mean minimum occupied cells", common.mean_metric(
                "min_occupied_cells"
            )),
            ("Mean minimum census", common.mean_metric("min_census")),
            ("Mean final infected cells (%)", common.mean_percent_metric(
                "final_infected_cell_fraction"
            )),
            ("Mean infected cells over run (%)", common.mean_percent_metric(
                "mean_infected_cell_fraction"
            )),
            ("Mean cell prevalence", common.mean_metric(
                "mean_cell_prevalence"
            )),
            ("Mean total eggs laid", common.mean_metric("total_eggs_laid")),
            ("Mean total births", common.mean_metric("total_births")),
            ("Mean total natural deaths", common.mean_metric(
                "total_natural_deaths"
            )),
            ("Mean total culled", common.mean_metric("total_culled")),
            ("Mean total bottleneck losses", common.mean_metric(
                "total_bottleneck_losses"
            )),
            ("Mean effective female population size", common.mean_metric(
                "effective_female_population_size"
            )),
            ("Mean final local relatedness", common.mean_metric(
                "local_relatedness_final"
            )),
            ("Mean migration distance", common.mean_metric(
                "mean_migration_distance"
            )),
        ],
    )
    group_columns = [
        ("n", lambda rs: len(rs)),
        ("Fixed %", common.percent_metric(_is_fixed)),
        ("Eradicated %", common.percent_metric(_is_eradicated)),
        ("Final prevalence", common.mean_metric("final_prevalence")),
        ("Final pop/cap %", common.mean_percent_metric(
            "population_fraction_of_capacity"
        )),
        ("Mean pop/cap %", common.mean_percent_metric(
            "mean_census_fraction_of_capacity"
        )),
        ("Final occupied %", common.mean_percent_metric(
            "final_occupied_cell_fraction"
        )),
        ("Min occupied cells", common.mean_metric("min_occupied_cells")),
        ("Final infected cells %", common.mean_percent_metric(
            "final_infected_cell_fraction"
        )),
        ("Mean infected cells %", common.mean_percent_metric(
            "mean_infected_cell_fraction"
        )),
        ("Cell prevalence", common.mean_metric("mean_cell_prevalence")),
        ("Births", common.mean_metric("total_births")),
        ("Culled", common.mean_metric("total_culled")),
        ("Relatedness", common.mean_metric("local_relatedness_final")),
    ]
    for key, heading, include_single in (
        ("ci_kill_rate", "By CI kill rate", True),
        ("ci_model", "By CI model", True),
        ("ci_rescue_rate", "By CI rescue rate", False),
        ("ci_loss_rate", "By CI loss rate", False),
        ("metabolic_cost", "By metabolic cost", False),
        ("ci_strength_cost", "By CI-strength cost", False),
        ("relative_fecundity", "By relative fecundity", False),
        ("relative_survival", "By relative survival", False),
        ("migration_rate", "By migration rate", True),
        ("elevation_traversal_probability", "By elevation traversal probability", False),
        ("bottleneck_survival", "By bottleneck survival", False),
        ("initial_prevalence", "By initial prevalence", False),
        ("host_antidote_rate", "By host antidote rate", True),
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
    parser.add_argument("--ci-kill-rates", default="0.3,0.7,0.95")
    parser.add_argument("--ci-models", default="ta,2x1")
    parser.add_argument("--ci-rescue-rates", default="1.0")
    parser.add_argument("--ci-loss-rates", default="0")
    parser.add_argument("--metabolic-costs", default="0,0.05")
    parser.add_argument("--ci-strength-costs", default="0")
    parser.add_argument("--fecundities", default="1.0")
    parser.add_argument("--survivals", default="1.0")
    parser.add_argument("--migrations", default="0.15,1.0")
    parser.add_argument("--elevation-probabilities", default="0.25")
    parser.add_argument("--bottleneck-survivals", default="1.0")
    parser.add_argument("--prevalences", default="0.25")
    parser.add_argument("--host-antidote-rates", default="0,0.2")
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
        "[5] population_structure", args.output, args.summary
    )
    print(
        f"Q5 population_structure: {len(jobs)} job(s) queued; "
        f"days={args.days}, workers={args.workers}",
        flush=True,
    )
    rows = common.execute_jobs(
        run_job,
        jobs,
        args.workers,
        progress_label="Q5 population_structure",
    )
    common.write_csv(rows, csv_path)
    write_summary(rows, md_path)
    print(f"Wrote {csv_path} ({len(rows)} runs)")
    print(f"Wrote {md_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
