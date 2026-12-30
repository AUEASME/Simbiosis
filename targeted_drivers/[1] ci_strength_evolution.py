"""Q1 driver: can CI strength arise and evolve by indirect selection?

This driver varies starting CI kill rate, mutation, uninfected-host
availability, spatial mixing and an optional direct CI-strength cost.  It
records whether carrier-weighted CI strength rises during spread, falls after
fixation, or stays flat in mutation-off controls.  The default grid is tuned
for the post-fixation special case: high initial prevalence, full migration,
no clutch cap, stronger direct CI-strength costs, a long maximum horizon and a
600-day post-fixation observation window.  Use the CLI axes to return to
low-prevalence or short-horizon establishment experiments when needed.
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


def _mean_quarter(values: list[float], which: str) -> float:
    if not values:
        return 0.0
    n = max(1, len(values) // 4)
    part = values[:n] if which == "early" else values[-n:]
    return sum(part) / len(part)


def _post_fixation_change(values: list[float], fixation_day: int | None):
    """Return (at-fixation value, final value, change, slope/100d) or Nones."""
    if (
        fixation_day is None
        or fixation_day < 0
        or fixation_day >= len(values)
    ):
        return None, None, None, None
    post_values = values[fixation_day:]
    if not post_values:
        return None, None, None, None
    at_fixation = post_values[0]
    final = post_values[-1]
    change = final - at_fixation
    intervals = max(1, len(post_values) - 1)
    slope = change / intervals * 100.0
    return at_fixation, final, change, slope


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
        spatial_diagnostics=False,
    )
    evolution = experiment.evolutionary_series
    p50_series = evolution.get("ciKillRateP50", [])
    mean_series = evolution.get("ciKillRateMean", [])
    effective_mean_series = evolution.get("effectiveCiKillRateMean", [])
    early = _mean_quarter(p50_series, "early")
    late = _mean_quarter(p50_series, "late")
    fixation_day = experiment.fixation_reached_day
    post_observations = (
        max(0, len(p50_series) - fixation_day)
        if fixation_day is not None
        else 0
    )
    p50_fix, _, p50_post_change, p50_slope = _post_fixation_change(
        p50_series, fixation_day
    )
    mean_fix, mean_final, mean_post_change, mean_slope = (
        _post_fixation_change(mean_series, fixation_day)
    )
    effective_fix, effective_final, effective_post_change, _ = (
        _post_fixation_change(effective_mean_series, fixation_day)
    )
    metrics.update(
        {
            "combo_id": job["combo_id"],
            "seed": job["seed"],
            "initial_kill_rate": job["kill"],
            "mutation_rate": job["mutation"],
            "initial_prevalence": job["p0"],
            "ci_strength_cost": job["cost"],
            "migration_rate": job["migration"],
            "max_clutches": job["max_clutches"],
            "post_fixation_target_days": job["post_fixation_days"],
            "ci_kill_p50_early": early,
            "ci_kill_p50_late": late,
            "ci_kill_p50_delta": late - early,
            "ci_kill_p50_net_change": metrics["final_ci_kill_p50"]
            - job["kill"],
            "ci_kill_mean_initial": mean_series[0] if mean_series else None,
            "ci_kill_mean_final": mean_series[-1] if mean_series else None,
            "ci_kill_mean_net_change": (
                mean_series[-1] - mean_series[0] if mean_series else None
            ),
            "post_fixation_observations": post_observations,
            "ci_kill_p50_at_fixation": p50_fix,
            "ci_kill_p50_post_change": p50_post_change,
            "ci_kill_p50_post_slope_per_100d": p50_slope,
            "ci_kill_mean_at_fixation": mean_fix,
            "ci_kill_mean_post_final": mean_final,
            "ci_kill_mean_post_change": mean_post_change,
            "ci_kill_mean_post_slope_per_100d": mean_slope,
            "effective_ci_mean_at_fixation": effective_fix,
            "effective_ci_mean_post_final": effective_final,
            "effective_ci_mean_post_change": effective_post_change,
        }
    )
    return metrics


def build_jobs(args) -> list[dict]:
    jobs = []
    combo_id = 0
    kills = common.parse_float_list(
        args.initial_kill_rates, (0.3, 0.6)
    )
    mutations = common.parse_float_list(
        args.mutation_rates, (0.0, 0.001, 0.01)
    )
    prevalences = common.parse_float_list(args.prevalences, (0.75,))
    costs = common.parse_float_list(args.costs, (0.0, 0.2, 0.5))
    migrations = common.parse_float_list(args.migrations, (1.0,))
    for kill in kills:
        for mutation in mutations:
            for p0 in prevalences:
                for cost in costs:
                    for migration in migrations:
                        for seed_index in range(args.seeds):
                            overrides = {
                                "ci_kill_rate": kill,
                                "mutation_rate": mutation,
                                "ci_strength_cost": cost,
                                "migration_rate": migration,
                                "post_fixation_days": int(args.post_fixation_days),
                                "max_clutches": int(args.max_clutches),
                            }
                            jobs.append(
                                {
                                    "combo_id": combo_id,
                                    "seed": 7000 + combo_id * 10 + seed_index,
                                    "kill": kill,
                                    "mutation": mutation,
                                    "p0": p0,
                                    "cost": cost,
                                    "migration": migration,
                                    "max_clutches": int(args.max_clutches),
                                    "post_fixation_days": int(
                                        args.post_fixation_days
                                    ),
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


def _delta(row: dict) -> float:
    value = row.get("ci_kill_p50_delta")
    return float(value) if value not in (None, "") else 0.0


def _ci_increased(row: dict) -> bool:
    return _delta(row) > 1e-6


def _ci_decreased(row: dict) -> bool:
    return _delta(row) < -1e-6


def _fixed_rows(rows: list[dict]) -> list[dict]:
    return [row for row in rows if _is_fixed(row)]


def _post_value_changed(row: dict, key: str, threshold: float = 1e-6) -> bool:
    value = row.get(key)
    return value not in (None, "") and abs(float(value)) > threshold


def _post_mean_increased(row: dict) -> bool:
    value = row.get("ci_kill_mean_post_change")
    return value not in (None, "") and float(value) > 1e-6


def _post_mean_decreased(row: dict) -> bool:
    value = row.get("ci_kill_mean_post_change")
    return value not in (None, "") and float(value) < -1e-6


def _post_p50_increased(row: dict) -> bool:
    value = row.get("ci_kill_p50_post_change")
    return value not in (None, "") and float(value) > 1e-6


def _post_p50_decreased(row: dict) -> bool:
    value = row.get("ci_kill_p50_post_change")
    return value not in (None, "") and float(value) < -1e-6


def write_summary(rows: list[dict], path: Path) -> None:
    """Write a Q1-focused summary of CI-strength origins and evolution."""
    lines = [
        "# Q1: Can CI strength arise and evolve without direct selection?",
        "",
        "Open question 1 asks how CI strength originates and evolves if it is "
        "not directly selected. This summary highlights early-to-late and "
        "initial-to-final changes in carrier-weighted CI kill rates, separates "
        "mutation-off controls from mutation-enabled runs, and shows how "
        "prevalence, migration, and a direct CI-strength cost affect change.",
    ]
    fixed_rows = _fixed_rows(rows)
    group_columns = [
        ("n", lambda rs: len(rs)),
        ("Fixed %", common.percent_metric(_is_fixed)),
        ("Eradicated %", common.percent_metric(_is_eradicated)),
        ("Mean fixation day", common.mean_metric("fixation_reached_day")),
        ("Post obs days", common.mean_metric("post_fixation_observations")),
        ("Early CI kill P50", common.mean_metric("ci_kill_p50_early")),
        ("Late CI kill P50", common.mean_metric("ci_kill_p50_late")),
        ("Late − early", common.mean_metric("ci_kill_p50_delta")),
        ("Final − initial", common.mean_metric("ci_kill_p50_net_change")),
        ("CI increased %", common.percent_metric(_ci_increased)),
        ("CI decreased %", common.percent_metric(_ci_decreased)),
        ("CI mean Δ", common.mean_metric("ci_kill_mean_net_change")),
        ("Final effective CI P50", common.mean_metric("final_effective_ci_p50")),
        ("Final prevalence", common.mean_metric("final_prevalence")),
    ]
    post_group_columns = [
        ("n fixed", lambda rs: len(rs)),
        ("Fixation day", common.mean_metric("fixation_reached_day")),
        ("Post obs days", common.mean_metric("post_fixation_observations")),
        ("CI mean at fix", common.mean_metric("ci_kill_mean_at_fixation")),
        ("Final CI mean", common.mean_metric("ci_kill_mean_post_final")),
        ("Post CI mean Δ", common.mean_metric("ci_kill_mean_post_change")),
        ("CI mean increased %", common.percent_metric(_post_mean_increased)),
        ("CI mean decreased %", common.percent_metric(_post_mean_decreased)),
        ("Post CI P50 Δ", common.mean_metric("ci_kill_p50_post_change")),
        ("P50 increased %", common.percent_metric(_post_p50_increased)),
        ("P50 decreased %", common.percent_metric(_post_p50_decreased)),
        ("Effective CI mean Δ", common.mean_metric(
            "effective_ci_mean_post_change"
        )),
        ("CI mean slope/100d", common.mean_metric(
            "ci_kill_mean_post_slope_per_100d"
        )),
        ("Final prevalence", common.mean_metric("final_prevalence")),
    ]

    lines.extend(["", "## Headline outcomes"])
    common.append_metric_table(
        lines,
        rows,
        [
            ("Runs", lambda rs: len(rs)),
            ("Fixation rate (%)", common.percent_metric(_is_fixed)),
            ("Eradication rate (%)", common.percent_metric(_is_eradicated)),
            ("Mean fixation day", common.mean_metric("fixation_reached_day")),
            ("Mean post-fixation observation days (fixed runs)", common.mean_metric(
                "post_fixation_observations"
            )),
            ("Mean early CI kill P50", common.mean_metric("ci_kill_p50_early")),
            ("Mean late CI kill P50", common.mean_metric("ci_kill_p50_late")),
            ("Mean late − early change", common.mean_metric("ci_kill_p50_delta")),
            ("Mean final − initial change", common.mean_metric("ci_kill_p50_net_change")),
            ("Runs with CI increase (%)", common.percent_metric(_ci_increased)),
            ("Runs with CI decrease (%)", common.percent_metric(_ci_decreased)),
            ("Mean final CI kill mean", common.mean_metric("ci_kill_mean_final")),
            ("Mean CI kill mean change", common.mean_metric(
                "ci_kill_mean_net_change"
            )),
            ("Mean final effective CI P50", common.mean_metric("final_effective_ci_p50")),
            ("Mean final prevalence", common.mean_metric("final_prevalence")),
            ("Mean migration distance", common.mean_metric("mean_migration_distance")),
            ("Mean CI-loss events", common.mean_metric("ci_loss_events")),
        ],
    )

    lines.extend(["", "## CI-strength change by fixation outcome"])
    outcome_body = []
    for label, subset in (
        ("Fixed", fixed_rows),
        ("Not fixed", [row for row in rows if not _is_fixed(row)]),
    ):
        outcome_body.append(
            [label]
            + [
                len(subset),
                common.mean_value(subset, "ci_kill_p50_early"),
                common.mean_value(subset, "ci_kill_p50_late"),
                common.mean_value(subset, "ci_kill_p50_delta"),
                common.mean_value(subset, "ci_kill_p50_net_change"),
                common.mean_value(subset, "ci_kill_mean_at_fixation"),
                common.mean_value(subset, "ci_kill_mean_post_change"),
                common.mean_value(subset, "final_effective_ci_p50"),
            ]
        )
    common.append_table(
        lines,
        [
            "Outcome", "n", "Early CI kill P50", "Late CI kill P50",
            "Late − early", "Final − initial", "CI mean at fix",
            "Post-fix CI mean Δ", "Final effective CI P50",
        ],
        outcome_body,
    )

    lines.extend(["", "## Post-fixation evolution (fixed runs only)"])
    common.append_metric_table(
        lines,
        fixed_rows,
        [
            ("Fixed runs", lambda rs: len(rs)),
            ("Mean fixation day", common.mean_metric("fixation_reached_day")),
            ("Mean post-fixation observations (days)", common.mean_metric(
                "post_fixation_observations"
            )),
            ("Mean CI kill mean at fixation", common.mean_metric(
                "ci_kill_mean_at_fixation"
            )),
            ("Mean final CI kill mean", common.mean_metric(
                "ci_kill_mean_post_final"
            )),
            ("Mean post-fixation CI mean change", common.mean_metric(
                "ci_kill_mean_post_change"
            )),
            ("Fixed runs with CI mean increase (%)", common.percent_metric(
                _post_mean_increased
            )),
            ("Fixed runs with CI mean decrease (%)", common.percent_metric(
                _post_mean_decreased
            )),
            ("Mean CI kill P50 at fixation", common.mean_metric(
                "ci_kill_p50_at_fixation"
            )),
            ("Mean post-fixation CI P50 change", common.mean_metric(
                "ci_kill_p50_post_change"
            )),
            ("Fixed runs with CI P50 increase (%)", common.percent_metric(
                _post_p50_increased
            )),
            ("Fixed runs with CI P50 decrease (%)", common.percent_metric(
                _post_p50_decreased
            )),
            ("Mean post-fixation effective CI mean change", common.mean_metric(
                "effective_ci_mean_post_change"
            )),
            ("Mean CI mean slope per 100 days", common.mean_metric(
                "ci_kill_mean_post_slope_per_100d"
            )),
            ("Mean final prevalence", common.mean_metric("final_prevalence")),
        ],
    )

    for key, heading in (
        ("initial_kill_rate", "By initial CI kill rate"),
        ("mutation_rate", "By mutation rate"),
        ("ci_strength_cost", "By direct CI-strength cost"),
        ("initial_prevalence", "By initial prevalence"),
        ("migration_rate", "By migration rate"),
    ):
        common.append_group_table(
            lines,
            rows,
            key,
            group_columns,
            heading=heading,
            include_single=False,
        )
    for key, heading in (
        ("mutation_rate", "Post-fixation evolution by mutation rate"),
        ("ci_strength_cost", "Post-fixation evolution by direct CI-strength cost"),
        ("initial_kill_rate", "Post-fixation evolution by initial CI kill rate"),
        ("migration_rate", "Post-fixation evolution by migration rate"),
    ):
        common.append_group_table(
            lines,
            fixed_rows,
            key,
            post_group_columns,
            heading=heading,
            include_single=False,
        )
    common.append_full_numeric_means(lines, rows)
    common.write_markdown_lines(path, lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_common_arguments(parser)
    parser.set_defaults(
        days=1800,
        workers=min(16, os.cpu_count() or 1),
    )
    parser.add_argument(
        "--initial-kill-rates", default="0.6,0.9",
        help=(
            "Comma-separated initial ci_kill_rate values. Defaults focus on "
            "conditions that reach fixation; pass lower values to study "
            "establishment or rare CI strength."
        ),
    )
    parser.add_argument(
        "--mutation-rates", default="0,0.001,0.01",
        help="Comma-separated per-birth mutation rates.",
    )
    parser.add_argument(
        "--prevalences", default="0.75",
        help=(
            "Comma-separated initial infected fractions. The default is "
            "high enough to reach fixation and observe post-fixation "
            "evolution; pass lower values to study establishment."
        ),
    )
    parser.add_argument(
        "--costs", default="0,0.2,0.5",
        help=(
            "Comma-separated ci_strength_cost values. Stronger costs give "
            "selection on CI strength more opportunity after fixation."
        ),
    )
    parser.add_argument(
        "--migrations", default="1.0",
        help="Comma-separated migration rates.",
    )
    parser.add_argument(
        "--max-clutches", type=int, default=0,
        help=(
            "Maximum broods per female; 0 (default) disables the cap so "
            "fecundity differences can generate selection after fixation."
        ),
    )
    parser.add_argument(
        "--post-fixation-days", type=int, default=600,
        help="Keep observing after fixation for this many days.",
    )
    parser.add_argument("--width", type=int, default=12)
    parser.add_argument("--height", type=int, default=12)
    parser.add_argument("--capacity", type=int, default=16)
    args = parser.parse_args(argv)
    if (
        args.days < 0
        or args.seeds < 1
        or args.post_fixation_days < 0
        or args.max_clutches < 0
    ):
        parser.error(
            "--days, --post-fixation-days and --max-clutches must be "
            "non-negative and --seeds positive"
        )
    jobs = build_jobs(args)
    if args.limit:
        jobs = jobs[: args.limit]
    csv_path, md_path = common.default_paths(
        "ci_strength_evolution", args.output, args.summary
    )
    print(
        f"Q1 ci_strength_evolution: {len(jobs)} job(s) queued; "
        f"days={args.days}, post_fixation_days={args.post_fixation_days}, "
        f"prevalences={args.prevalences}, workers={args.workers}",
        flush=True,
    )
    rows = common.execute_jobs(
        run_job,
        jobs,
        args.workers,
        progress_label="Q1 ci_strength_evolution",
    )
    common.write_csv(rows, csv_path)
    write_summary(rows, md_path)
    print(f"Wrote {csv_path} ({len(rows)} runs)")
    print(f"Wrote {md_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
