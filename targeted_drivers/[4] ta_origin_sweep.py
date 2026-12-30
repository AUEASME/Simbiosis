"""Parallel paired sweep for the Simbiosis toxin-first/antitoxin-first study.

The driver runs ``simbiosis.py`` once per hypothesis and parameter combination,
repeating every combination over multiple paired seeds (paired trials) with the
same seed for both origins in each trial, and passing ``REPEATS_PER_JOB``
repeats to each simbiosis job.  Its CSV output has one row per sweep job,
matching the format used for the broad sweep reported in README.md; a separate
Markdown summary reports overall, per-parameter and per-combination results.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import contextlib
import csv
import io
import itertools
import math
import os
import re
import sys
import time
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = "[4] ta_origin_sweep_results.csv"
REPEATS_PER_JOB = 1
DEFAULT_MAX_TASKS_PER_CHILD = 1
SWEEP_DESIGNS = ("auto", "full", "one-at-a-time")
DEFAULT_SWEEP_DESIGN = "auto"
AUTO_FULL_FACTORIAL_LIMIT = 20000
sys.path.insert(0, str(ROOT))

import simbiosis  # noqa: E402

# Default core sweep: 3 benefits x 3 costs x 3 mutation rates x
# 3 recruitment rates x 3 migration rates x 2 elevation probabilities x
# 2 initial prevalences = 972 combinations.
BENEFITS = (0.05, 0.15, 0.45)
COSTS = (0.0, 0.05, 0.10)
MUTATION_RATES = (0.0, 0.001, 0.01)
RECRUIT_RATES = (0.005, 0.02, 0.05)
MIGRATION_RATES = (0.15, 0.5, 1.0)
# Probability of entering maximum-elevation land.  Two levels keep the core
# grid manageable: the historical 0.25 barrier and a moderately weaker 0.5
# barrier (0 would make maximum-elevation cells impassable and 1 removes the
# elevation effect entirely).
ELEVATION_TRAVERSAL_PROBABILITIES = (0.25, 0.5)
# Initial prevalences for the sweep.
PREVALENCES = (0.05, 0.25)
# CI-gene turnover axes (Martinez et al. 2020; Driscoll et al. 2020).
# Presets use ci_loss 1e-4..5e-4 per birth, antitoxin loss 1e-3 per birth
# (only after toxin inactivation or with redundant rescue), recombination
# 1e-3..2e-3 per birth and LGT 1e-3 per day.  Sweep neutral, literature-
# calibrated and stronger stress values so threshold behaviour is visible.
CI_LOSS_RATES = (0.0, 0.0001, 0.001)
ANTITOXIN_LOSS_RATES = (0.0, 0.0005, 0.001)
LGT_RATES = (0.0, 0.0005, 0.001)
RECOMBINATION_RATES = (0.0, 0.001, 0.002)
CI_MODELS = ("ta", "2x1")
# CI-strength axes (Beckmann et al. 2021, PNAS 118:e2113271118): wild-type
# activity 1.0, the V875L-like hypomorph (~1/2.4 DUB efficiency, rounded to
# 0.4167), and a catalytically inactive toxin that still retains antitoxin
# rescue.  Hypomorph mutation rates bracket the 5e-4 documented example and
# the 1e-3 rate used in mutation-enabled presets.
TOXIN_ENZYMATIC_ACTIVITIES = (
    1.0,
    round(simbiosis.HYPOMORPH_ACTIVITY_FACTOR, 4),
    0.0,
)
HYPOMORPH_RATES = (0.0, 0.0005, 0.001)
HYPOTHESES = ("toxin-first", "antitoxin-first")
CSV_FIELDS = (
    "combo_id",
    "hypothesis",
    "seed",
    "seed_index",
    "benefit",
    "cost",
    "recruit_rate",
    "migration",
    "elevation_traversal_probability",
    "p0",
    "rc",
    "stop_reason",
    "sim_day",
    "final_prevalence",
    "fixed",
    "exact_fixation",
    "near_fixation",
    "recruited",
    "mean_fixation_day",
    "mean_final_prevalence",
    "complete_final_frequency",
    "ci_loss_rate",
    "antitoxin_loss_rate",
    "lgt_rate",
    "recombination_rate",
    "ci_model",
    "toxin_enzymatic_activity",
    "hypomorph_rate",
    "mutation_rate",
    "sweep_design",
    "sweep_axis",
    "functional_ci_final_frequency",
    "mean_migration_distance",
    "migration_distance_observations",
    "seconds",
    "error",
    "traceback",
)
PARAMETER_DIMENSIONS = (
    ("benefit", "Benefit"),
    ("cost", "Cost"),
    ("recruit_rate", "Recruitment rate"),
    ("migration", "Migration rate"),
    ("elevation_traversal_probability", "Elevation traversal probability"),
    ("p0", "Initial prevalence"),
    ("ci_loss_rate", "CI loss rate"),
    ("antitoxin_loss_rate", "Antitoxin loss rate"),
    ("lgt_rate", "LGT rate"),
    ("recombination_rate", "Recombination rate"),
    ("ci_model", "CI model"),
    ("toxin_enzymatic_activity", "Toxin enzymatic activity"),
    ("hypomorph_rate", "Hypomorph rate"),
    ("mutation_rate", "Mutation rate"),
)
_OPTIONAL_PARAMETER_KEYS = (
    "ci_loss_rate",
    "antitoxin_loss_rate",
    "lgt_rate",
    "recombination_rate",
    "ci_model",
    "toxin_enzymatic_activity",
    "hypomorph_rate",
)


def _optional_axis_values(
    ci_loss_rates: tuple[float, ...],
    antitoxin_loss_rates: tuple[float, ...],
    lgt_rates: tuple[float, ...],
    recombination_rates: tuple[float, ...],
    ci_models: tuple[str, ...],
    toxin_enzymatic_activities: tuple[float, ...],
    hypomorph_rates: tuple[float, ...],
) -> tuple[tuple[str, tuple], ...]:
    return (
        ("ci_loss_rate", ci_loss_rates),
        ("antitoxin_loss_rate", antitoxin_loss_rates),
        ("lgt_rate", lgt_rates),
        ("recombination_rate", recombination_rates),
        ("ci_model", ci_models),
        ("toxin_enzymatic_activity", toxin_enzymatic_activities),
        ("hypomorph_rate", hypomorph_rates),
    )


def _full_factorial_combinations(
    benefits: tuple[float, ...],
    costs: tuple[float, ...],
    recruits: tuple[float, ...],
    migrations: tuple[float, ...],
    elevations: tuple[float, ...],
    prevalences: tuple[float, ...],
    ci_loss_rates: tuple[float, ...],
    antitoxin_loss_rates: tuple[float, ...],
    lgt_rates: tuple[float, ...],
    recombination_rates: tuple[float, ...],
    ci_models: tuple[str, ...],
    toxin_enzymatic_activities: tuple[float, ...],
    hypomorph_rates: tuple[float, ...],
    mutation_rates: tuple[float, ...],
) -> int:
    dimensions = (
        benefits,
        costs,
        recruits,
        migrations,
        elevations,
        prevalences,
        ci_loss_rates,
        antitoxin_loss_rates,
        lgt_rates,
        recombination_rates,
        ci_models,
        toxin_enzymatic_activities,
        hypomorph_rates,
        mutation_rates,
    )
    return math.prod(len(values) for values in dimensions)


def _resolve_sweep_design(
    requested: str,
    full_combinations: int,
    limit: int = AUTO_FULL_FACTORIAL_LIMIT,
) -> str:
    if requested not in SWEEP_DESIGNS:
        raise ValueError(f"Unknown sweep design: {requested!r}")
    if requested == "auto":
        return "full" if full_combinations <= limit else "one-at-a-time"
    return requested


def _one_at_a_time_profiles(
    ci_loss_rates: tuple[float, ...],
    antitoxin_loss_rates: tuple[float, ...],
    lgt_rates: tuple[float, ...],
    recombination_rates: tuple[float, ...],
    ci_models: tuple[str, ...],
    toxin_enzymatic_activities: tuple[float, ...],
    hypomorph_rates: tuple[float, ...],
) -> list[tuple[tuple, str]]:
    axes = _optional_axis_values(
        ci_loss_rates,
        antitoxin_loss_rates,
        lgt_rates,
        recombination_rates,
        ci_models,
        toxin_enzymatic_activities,
        hypomorph_rates,
    )
    if any(not values for _, values in axes):
        return []
    baseline = tuple(values[0] for _, values in axes)
    profiles = [(baseline, "")]
    seen = {baseline}
    for axis_index, (axis_key, values) in enumerate(axes):
        for value in values[1:]:
            profile = list(baseline)
            profile[axis_index] = value
            profile_tuple = tuple(profile)
            if profile_tuple in seen:
                continue
            seen.add(profile_tuple)
            profiles.append((profile_tuple, axis_key))
    return profiles


def _iter_parameter_combinations(
    benefits: tuple[float, ...],
    costs: tuple[float, ...],
    recruits: tuple[float, ...],
    migrations: tuple[float, ...],
    elevations: tuple[float, ...],
    prevalences: tuple[float, ...],
    ci_loss_rates: tuple[float, ...],
    antitoxin_loss_rates: tuple[float, ...],
    lgt_rates: tuple[float, ...],
    recombination_rates: tuple[float, ...],
    ci_models: tuple[str, ...],
    toxin_enzymatic_activities: tuple[float, ...],
    hypomorph_rates: tuple[float, ...],
    mutation_rates: tuple[float, ...],
    sweep_design: str,
):
    if sweep_design == "full":
        for combination in itertools.product(
            benefits,
            costs,
            recruits,
            migrations,
            elevations,
            prevalences,
            ci_loss_rates,
            antitoxin_loss_rates,
            lgt_rates,
            recombination_rates,
            ci_models,
            toxin_enzymatic_activities,
            hypomorph_rates,
            mutation_rates,
        ):
            yield combination, ""
        return

    profiles = _one_at_a_time_profiles(
        ci_loss_rates,
        antitoxin_loss_rates,
        lgt_rates,
        recombination_rates,
        ci_models,
        toxin_enzymatic_activities,
        hypomorph_rates,
    )
    for (
        z,
        cost,
        recruit,
        migration,
        elevation,
        p0,
        (profile, sweep_axis),
        mutation_rate,
    ) in itertools.product(
        benefits,
        costs,
        recruits,
        migrations,
        elevations,
        prevalences,
        profiles,
        mutation_rates,
    ):
        yield (
            z,
            cost,
            recruit,
            migration,
            elevation,
            p0,
            profile[0],
            profile[1],
            profile[2],
            profile[3],
            profile[4],
            profile[5],
            profile[6],
            mutation_rate,
        ), sweep_axis


def build_jobs(
    seed_count: int,
    days: int,
    benefits: tuple[float, ...] = BENEFITS,
    costs: tuple[float, ...] = COSTS,
    recruits: tuple[float, ...] = RECRUIT_RATES,
    migrations: tuple[float, ...] = MIGRATION_RATES,
    elevations: tuple[float, ...] = ELEVATION_TRAVERSAL_PROBABILITIES,
    prevalences: tuple[float, ...] = PREVALENCES,
    ci_loss_rates: tuple[float, ...] = CI_LOSS_RATES,
    antitoxin_loss_rates: tuple[float, ...] = ANTITOXIN_LOSS_RATES,
    lgt_rates: tuple[float, ...] = LGT_RATES,
    recombination_rates: tuple[float, ...] = RECOMBINATION_RATES,
    ci_models: tuple[str, ...] = CI_MODELS,
    toxin_enzymatic_activities: tuple[float, ...] = TOXIN_ENZYMATIC_ACTIVITIES,
    hypomorph_rates: tuple[float, ...] = HYPOMORPH_RATES,
    mutation_rates: tuple[float, ...] = MUTATION_RATES,
    sweep_design: str = DEFAULT_SWEEP_DESIGN,
) -> list[tuple]:
    """Create paired single-hypothesis jobs in deterministic order.

    Both hypotheses in a pair receive the same seed and all other parameter
    values; only ``--ta-origin`` differs.  Seeds vary by parameter combination
    and replicate index so terrain/population noise is sampled across the grid.
    ``sweep_design='auto'`` uses a full factorial when it fits within
    ``AUTO_FULL_FACTORIAL_LIMIT`` and otherwise varies each optional axis one
    at a time around the optional baseline.  Pass ``'full'`` to force every
    joint interaction or ``'one-at-a-time'`` to reduce the grid explicitly.
    """
    full_combinations = _full_factorial_combinations(
        benefits,
        costs,
        recruits,
        migrations,
        elevations,
        prevalences,
        ci_loss_rates,
        antitoxin_loss_rates,
        lgt_rates,
        recombination_rates,
        ci_models,
        toxin_enzymatic_activities,
        hypomorph_rates,
        mutation_rates,
    )
    resolved_design = _resolve_sweep_design(sweep_design, full_combinations)
    jobs = []
    combo_id = 0
    combinations = _iter_parameter_combinations(
        benefits,
        costs,
        recruits,
        migrations,
        elevations,
        prevalences,
        ci_loss_rates,
        antitoxin_loss_rates,
        lgt_rates,
        recombination_rates,
        ci_models,
        toxin_enzymatic_activities,
        hypomorph_rates,
        mutation_rates,
        resolved_design,
    )
    for parameter_values, sweep_axis in combinations:
        (
            z,
            cost,
            recruit,
            migration,
            elevation,
            p0,
            ci_loss_rate,
            antitoxin_loss_rate,
            lgt_rate,
            recombination_rate,
            ci_model,
            toxin_enzymatic_activity,
            hypomorph_rate,
            mutation_rate,
        ) = parameter_values
        for seed_index in range(seed_count):
            seed = 1000 + combo_id * 10 + seed_index
            for hypothesis in HYPOTHESES:
                jobs.append(
                    (
                        combo_id,
                        hypothesis,
                        seed,
                        z,
                        cost,
                        recruit,
                        migration,
                        p0,
                        seed_index,
                        days,
                        ci_loss_rate,
                        antitoxin_loss_rate,
                        lgt_rate,
                        recombination_rate,
                        ci_model,
                        toxin_enzymatic_activity,
                        hypomorph_rate,
                        mutation_rate,
                        elevation,
                        resolved_design,
                        sweep_axis,
                    )
                )
        combo_id += 1
    return jobs


def run_job(job: tuple) -> dict:
    """Run one simulation through the optimized public CLI and parse its summary."""
    (
        combo_id,
        hypothesis,
        seed,
        z,
        cost,
        recruit,
        migration,
        p0,
        seed_index,
        days,
        ci_loss_rate,
        antitoxin_loss_rate,
        lgt_rate,
        recombination_rate,
        ci_model,
        toxin_enzymatic_activity,
        hypomorph_rate,
        mutation_rate,
        elevation_traversal_probability,
        sweep_design,
        sweep_axis,
    ) = job
    if hasattr(simbiosis, "_TERRAIN_CACHE"):
        simbiosis._TERRAIN_CACHE.clear()
    args = [
        "--preset", "ta-origin",
        "--ta-origin", hypothesis,
        "--ta-origin-effect", str(z),
        "--metabolic-cost", str(cost),
        "--mutation-rate", str(mutation_rate),
        "--ta-recruit-rate", str(recruit),
        "--migration-rate", str(migration),
        "--elevation-min-traversal-probability", str(
            elevation_traversal_probability
        ),
        "--infected-males", str(p0),
        "--infected-females", str(p0),
        "--ci-loss-rate", str(ci_loss_rate),
        "--antitoxin-loss-rate", str(antitoxin_loss_rate),
        "--lgt-rate", str(lgt_rate),
        "--cif-recombination-rate", str(recombination_rate),
        "--ci-model", str(ci_model),
        "--toxin-enzymatic-activity", str(toxin_enzymatic_activity),
        "--hypomorph-rate", str(hypomorph_rate),
        "--days", str(days),
        "--repeats", str(REPEATS_PER_JOB),
        "--seed", str(seed),
        "--display", "never",
        "--no-save",
        "--no-migration-log",
    ]
    base = {
        "combo_id": combo_id, "hypothesis": hypothesis, "seed": seed,
        "seed_index": seed_index, "benefit": z, "cost": cost,
        "recruit_rate": recruit, "migration": migration,
        "elevation_traversal_probability": elevation_traversal_probability,
        "p0": p0,
        "ci_loss_rate": ci_loss_rate,
        "antitoxin_loss_rate": antitoxin_loss_rate,
        "lgt_rate": lgt_rate,
        "recombination_rate": recombination_rate,
        "ci_model": ci_model,
        "toxin_enzymatic_activity": toxin_enzymatic_activity,
        "hypomorph_rate": hypomorph_rate,
        "mutation_rate": mutation_rate,
        "sweep_design": sweep_design,
        "sweep_axis": sweep_axis,
    }
    buf = io.StringIO()
    started = time.perf_counter()
    try:
        with contextlib.redirect_stdout(buf):
            rc = simbiosis.main(args)
    except Exception as exc:  # pragma: no cover - surfaced as a CSV error row
        try:
            error_traceback = traceback.format_exc()
        except Exception:
            error_traceback = f"{type(exc).__name__}: {exc}"
        return {
            **base,
            "rc": 1, "error": repr(exc), "traceback": error_traceback,
            "seconds": time.perf_counter() - started,
        }
    elapsed = time.perf_counter() - started
    text = buf.getvalue()
    finished = re.search(
        r"Finished \(([^)]+)\) on day (\d+); final infection ratio: "
        r"([0-9.]+|n/a)",
        text,
    )
    display_name = (
        "Toxin-first" if hypothesis == "toxin-first" else "Antitoxin-first"
    )
    summary = re.search(
        rf"^{display_name}\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+"
        r"(\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\d+)\s*$",
        text,
        re.MULTILINE,
    )
    if not finished or not summary:
        return {
            **base,
            "rc": rc, "error": "parse failure", "traceback": "",
            "seconds": elapsed,
        }
    final_ratio = finished.group(3)
    mean_day = summary.group(6)
    mean_prev = summary.group(7)
    complete_freq = summary.group(8)
    functional_ci_freq = summary.group(9)
    mean_migration_distance = summary.group(10)
    migration_distance_observations = int(summary.group(11))
    return {
        **base,
        "rc": rc,
        "stop_reason": finished.group(1),
        "sim_day": int(finished.group(2)),
        "final_prevalence": (
            None if final_ratio == "n/a" else float(final_ratio)
        ),
        "fixed": int(summary.group(2)),
        "exact_fixation": int(summary.group(3)),
        "near_fixation": int(summary.group(4)),
        "recruited": int(summary.group(5)),
        "mean_fixation_day": None if mean_day == "n/a" else float(mean_day),
        "mean_final_prevalence": (
            None if mean_prev == "n/a" else float(mean_prev)
        ),
        "complete_final_frequency": (
            None if complete_freq == "n/a" else float(complete_freq)
        ),
        "functional_ci_final_frequency": (
            None
            if functional_ci_freq == "n/a"
            else float(functional_ci_freq)
        ),
        "mean_migration_distance": (
            None
            if mean_migration_distance == "n/a"
            else float(mean_migration_distance)
        ),
        "migration_distance_observations": migration_distance_observations,
        "seconds": elapsed,
        "error": "",
        "traceback": "",
    }


def _as_flag(value: object) -> bool:
    if isinstance(value, str):
        return value.strip().lower() in {"1", "true", "yes", "y"}
    return bool(value)


def _as_float(value: object, default: float | None = None) -> float | None:
    if value is None or value == "":
        return default
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def _as_int(value: object, default: int | None = None) -> int | None:
    if value is None or value == "":
        return default
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return default


def _row_to_origin_record(row: dict) -> dict:
    """Convert one sweep CSV/dictionary row to an origin-summary record."""
    combo_id = _as_int(row.get("combo_id"))
    seed = row.get("seed")
    fixed = _as_flag(row.get("fixed"))
    fixation_day = _as_float(row.get("mean_fixation_day"))
    if fixation_day is None and fixed:
        fixation_day = _as_float(row.get("sim_day"))
    final_prevalence = _as_float(row.get("final_prevalence"))
    complete_frequency = _as_float(row.get("complete_final_frequency"))
    functional_ci_frequency = _as_float(
        row.get("functional_ci_final_frequency")
    )
    mean_migration_distance = _as_float(
        row.get("mean_migration_distance")
    )
    migration_distance_observations = _as_int(
        row.get("migration_distance_observations"), 0
    )
    return {
        "hypothesis": row.get("hypothesis"),
        "effect": _as_float(row.get("benefit"), 0.0),
        "seed": seed,
        "pairId": f"{combo_id}:{seed}",
        "fixed": fixed,
        "exactFixation": _as_flag(row.get("exact_fixation")),
        "nearFixation": _as_flag(row.get("near_fixation")),
        "stopReason": row.get("stop_reason") or "",
        "fixationDay": fixation_day,
        "finalPrevalence": 0.0 if final_prevalence is None else final_prevalence,
        "recruited": _as_flag(row.get("recruited")),
        "recruitmentDay": None,
        "completeFinalFrequency": (
            0.0 if complete_frequency is None else complete_frequency
        ),
        "functionalCiFinalFrequency": (
            0.0
            if functional_ci_frequency is None
            else functional_ci_frequency
        ),
        "meanMigrationDistance": mean_migration_distance,
        "migrationDistanceObservations": migration_distance_observations,
    }


def _summarize_rows(rows: list[dict]) -> dict:
    return simbiosis._summarize_origin_records(
        [_row_to_origin_record(row) for row in rows]
    )


def _unique_parameter_values(rows: list[dict], key: str) -> list:
    values: set = set()
    for row in rows:
        if key == "ci_model":
            value = row.get(key)
            if value not in (None, ""):
                values.add(str(value))
        else:
            value = _as_float(row.get(key))
            if value is not None:
                values.add(value)
    return sorted(values)


def summarize_sweep_rows(rows: list[dict]) -> dict:
    """Aggregate sweep rows into overall, per-parameter and per-combo results."""
    valid = [row for row in rows if not row.get("error")]
    errors = len(rows) - len(valid)
    overall = _summarize_rows(valid)
    designs = {
        str(row.get("sweep_design") or "full")
        for row in valid
    }
    if not designs:
        sweep_design = "full"
    elif len(designs) == 1:
        sweep_design = next(iter(designs))
    else:
        sweep_design = "mixed"

    by_parameter: dict[str, list[dict]] = {}
    for key, _ in PARAMETER_DIMENSIONS:
        entries = []
        parameter_rows = valid
        if (
            sweep_design == "one-at-a-time"
            and key in _OPTIONAL_PARAMETER_KEYS
        ):
            # In the one-at-a-time design, compare each optional level only
            # with the matched baseline profile and rows for this same axis.
            parameter_rows = [
                row
                for row in valid
                if str(row.get("sweep_axis") or "") in ("", key)
            ]
        for value in _unique_parameter_values(parameter_rows, key):
            if key == "ci_model":
                subset = [
                    row
                    for row in parameter_rows
                    if str(row.get(key, "")) == value
                ]
            else:
                subset = [
                    row
                    for row in parameter_rows
                    if _as_float(row.get(key)) == value
                ]
            entries.append({"value": value, "summary": _summarize_rows(subset)})
        by_parameter[key] = entries

    # Group rows by combo id in one pass.  Scanning the full results table
    # once per combination is O(combinations * rows) and becomes minutes-long
    # for the default auto grid (tens of thousands of combinations/rows).
    combo_rows: dict[int, list[dict]] = {}
    for row in valid:
        combo_id = _as_int(row.get("combo_id"))
        if combo_id is not None:
            combo_rows.setdefault(combo_id, []).append(row)
    combination_summaries: list[dict] = []
    for combo_id in sorted(combo_rows):
        subset = combo_rows[combo_id]
        first = subset[0]
        combination_summaries.append(
            {
                "comboId": combo_id,
                "benefit": _as_float(first.get("benefit")),
                "cost": _as_float(first.get("cost")),
                "recruit_rate": _as_float(first.get("recruit_rate")),
                "migration": _as_float(first.get("migration")),
                "elevation_traversal_probability": _as_float(
                    first.get("elevation_traversal_probability")
                ),
                "p0": _as_float(first.get("p0")),
                "ci_loss_rate": _as_float(first.get("ci_loss_rate"), 0.0),
                "antitoxin_loss_rate": _as_float(
                    first.get("antitoxin_loss_rate"), 0.0
                ),
                "lgt_rate": _as_float(first.get("lgt_rate"), 0.0),
                "recombination_rate": _as_float(
                    first.get("recombination_rate"), 0.0
                ),
                "ci_model": first.get("ci_model") or "ta",
                "toxin_enzymatic_activity": _as_float(
                    first.get("toxin_enzymatic_activity"), 1.0
                ),
                "hypomorph_rate": _as_float(
                    first.get("hypomorph_rate"), 0.0
                ),
                "mutation_rate": _as_float(
                    first.get("mutation_rate"), 0.0
                ),
                "sweep_design": first.get("sweep_design") or "full",
                "sweep_axis": first.get("sweep_axis") or "",
                "summary": _summarize_rows(subset),
            }
        )

    return {
        "simulations": len(rows),
        "validSimulations": len(valid),
        "errors": errors,
        "combinationCount": len(combination_summaries),
        "sweepDesign": sweep_design,
        "pairedTrials": overall["pairedTrials"],
        "overall": overall,
        "byParameter": by_parameter,
        "combinationSummaries": combination_summaries,
        "combinationsWithToxinFixation": sum(
            1
            for entry in combination_summaries
            if entry["summary"]["hypotheses"]["toxin-first"]["fixed"] > 0
        ),
        "combinationsWithAntitoxinFixation": sum(
            1
            for entry in combination_summaries
            if entry["summary"]["hypotheses"]["antitoxin-first"]["fixed"] > 0
        ),
        "combinationsWithBothFixation": sum(
            1
            for entry in combination_summaries
            if entry["summary"]["hypotheses"]["toxin-first"]["fixed"] > 0
            and entry["summary"]["hypotheses"]["antitoxin-first"]["fixed"] > 0
        ),
    }


def _fmt_value(value: float | None, digits: int = 3) -> str:
    return "n/a" if value is None else f"{value:.{digits}f}"


def _fmt_param(value) -> str:
    if value is None:
        return "n/a"
    if isinstance(value, str):
        return value
    return f"{value:g}"


def _fmt_rate(stats: dict) -> str:
    rate = stats.get("fixationRate")
    if rate is None:
        return "n/a"
    interval = stats.get("fixationRateCI95")
    if interval and interval[0] is not None and interval[1] is not None:
        return (
            f"{100.0 * rate:.1f}% "
            f"({100.0 * interval[0]:.1f}-{100.0 * interval[1]:.1f}%)"
        )
    return f"{100.0 * rate:.1f}%"


def _fmt_p(value: float | None) -> str:
    return "n/a" if value is None else f"{value:.4g}"


def _fmt_fixed_fraction(stats: dict) -> str:
    return f"{stats['fixed']}/{stats['runs']}"


def format_sweep_summary(summary: dict) -> str:
    """Render a sweep summary dictionary as an easy-to-read Markdown report."""
    overall = summary["overall"]
    lines = [
        "# Simbiosis toxin-first vs antitoxin-first sweep summary",
        "",
        f"- Simulations: {summary['validSimulations']}/{summary['simulations']} valid "
        f"({summary['errors']} errors)",
        f"- Parameter combinations: {summary['combinationCount']}",
        f"- Sweep design: {summary.get('sweepDesign', 'full')}",
        f"- Paired trials: {summary['pairedTrials']}",
        f"- Overall winner: {overall['winner']}",
        f"- Exact McNemar p-value: {_fmt_p(overall.get('mcnemarExactP'))}",
        f"- Combinations with toxin-first fixation: "
        f"{summary['combinationsWithToxinFixation']}",
        f"- Combinations with antitoxin-first fixation: "
        f"{summary['combinationsWithAntitoxinFixation']}",
        f"- Combinations with both origins fixing: "
        f"{summary['combinationsWithBothFixation']}",
        "",
        "## Overall results",
        "",
        "| Origin | Runs | Fixed | Fixation rate (95% Wilson CI) | Exact | Near | "
        "Eradicated | Day limit | Recruited | Mean fixation day | "
        "Mean final prevalence | Mean complete frequency | "
        "Mean functional CI frequency | Mean migration distance |",
        "| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for key, name in (
        ("toxin-first", "Toxin-first"),
        ("antitoxin-first", "Antitoxin-first"),
    ):
        stats = overall["hypotheses"][key]
        lines.append(
            f"| {name} | {stats['runs']} | {stats['fixed']} | "
            f"{_fmt_rate(stats)} | {stats['exactFixation']} | "
            f"{stats['nearFixation']} | {stats['eradicated']} | "
            f"{stats['dayLimit']} | {stats['recruited']} | "
            f"{_fmt_value(stats['meanFixationDay'], 1)} | "
            f"{_fmt_value(stats['meanFinalPrevalence'])} | "
            f"{_fmt_value(stats['meanCompleteFinalFrequency'])} | "
            f"{_fmt_value(stats.get('meanFunctionalCiFinalFrequency'))} | "
            f"{_fmt_value(stats.get('meanMigrationDistance'))} |"
        )

    paired = overall["paired"]
    lines.extend(
        [
            "",
            "## Paired outcomes",
            "",
            "| Outcome | Pairs |",
            "| --- | ---: |",
            f"| Toxin-first only | {paired['toxinFirstOnly']} |",
            f"| Antitoxin-first only | {paired['antitoxinFirstOnly']} |",
            f"| Both fixed | {paired['bothFixed']} |",
            f"| Neither fixed | {paired['neitherFixed']} |",
        ]
    )

    for key, label in PARAMETER_DIMENSIONS:
        entries = summary["byParameter"].get(key, [])
        if not entries:
            continue
        lines.extend(
            [
                "",
                f"## By {label.lower()}",
                "",
                "| Value | Toxin fixed/runs | Toxin rate | "
                "Antitoxin fixed/runs | Antitoxin rate | Toxin-only | "
                "Antitoxin-only | Both | Neither | McNemar p |",
                "| ---: | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |",
            ]
        )
        for entry in entries:
            sub = entry["summary"]
            toxin = sub["hypotheses"]["toxin-first"]
            antitoxin = sub["hypotheses"]["antitoxin-first"]
            sub_paired = sub["paired"]
            lines.append(
                f"| {_fmt_param(entry['value'])} | "
                f"{_fmt_fixed_fraction(toxin)} | {_fmt_rate(toxin)} | "
                f"{_fmt_fixed_fraction(antitoxin)} | {_fmt_rate(antitoxin)} | "
                f"{sub_paired['toxinFirstOnly']} | "
                f"{sub_paired['antitoxinFirstOnly']} | "
                f"{sub_paired['bothFixed']} | "
                f"{sub_paired['neitherFixed']} | "
                f"{_fmt_p(sub.get('mcnemarExactP'))} |"
            )

    combinations = summary.get("combinationSummaries", [])
    if combinations:
        lines.extend(
            [
                "",
                "## Per-combination results",
                "",
                "| Combo | Benefit | Cost | Recruit | Migration | "
                "Elevation prob | p0 | "
                "CI loss | Antitoxin loss | LGT | Recomb | CI model | "
                "Enzyme | Hypomorph | Mutation | "
                "Toxin fixed/runs | Antitoxin fixed/runs | Toxin-only | "
                "Antitoxin-only | Both | Neither | Winner |",
                "| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | "
                "---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | "
                "---: | ---: | ---: | ---: | ---: | --- |",
            ]
        )
        for entry in combinations:
            sub = entry["summary"]
            toxin = sub["hypotheses"]["toxin-first"]
            antitoxin = sub["hypotheses"]["antitoxin-first"]
            sub_paired = sub["paired"]
            lines.append(
                f"| {entry['comboId']} | {_fmt_param(entry['benefit'])} | "
                f"{_fmt_param(entry['cost'])} | "
                f"{_fmt_param(entry['recruit_rate'])} | "
                f"{_fmt_param(entry['migration'])} | "
                f"{_fmt_param(entry.get('elevation_traversal_probability'))} | "
                f"{_fmt_param(entry['p0'])} | "
                f"{_fmt_param(entry.get('ci_loss_rate'))} | "
                f"{_fmt_param(entry.get('antitoxin_loss_rate'))} | "
                f"{_fmt_param(entry.get('lgt_rate'))} | "
                f"{_fmt_param(entry.get('recombination_rate'))} | "
                f"{_fmt_param(entry.get('ci_model'))} | "
                f"{_fmt_param(entry.get('toxin_enzymatic_activity'))} | "
                f"{_fmt_param(entry.get('hypomorph_rate'))} | "
                f"{_fmt_param(entry.get('mutation_rate'))} | "
                f"{_fmt_fixed_fraction(toxin)} | "
                f"{_fmt_fixed_fraction(antitoxin)} | "
                f"{sub_paired['toxinFirstOnly']} | "
                f"{sub_paired['antitoxinFirstOnly']} | "
                f"{sub_paired['bothFixed']} | "
                f"{sub_paired['neitherFixed']} | {sub['winner']} |"
            )
    return "\n".join(lines) + "\n"


def write_sweep_summary(summary: dict, path: str | Path) -> Path:
    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(format_sweep_summary(summary), encoding="utf-8")
    return out_path


def _default_summary_path(output_path: Path) -> Path:
    return output_path.with_name(f"{output_path.stem}_summary.md")


def format_run_plan(
    job_count: int,
    combinations: int,
    paired_trials: int,
    repeats_per_job: int,
    workers: int,
    sweep_design: str | None = None,
) -> str:
    total_simulations = job_count * repeats_per_job
    combo_word = "combination" if combinations == 1 else "combinations"
    trial_word = "trial" if paired_trials == 1 else "trials"
    origin_word = "origin" if len(HYPOTHESES) == 1 else "origins"
    repeat_word = "repeat" if repeats_per_job == 1 else "repeats"
    job_word = "job" if job_count == 1 else "jobs"
    worker_word = "worker" if workers == 1 else "workers"
    plan = (
        f"Running {total_simulations} simulations "
        f"({combinations} parameter {combo_word} x {paired_trials} paired "
        f"{trial_word} per combination x {len(HYPOTHESES)} {origin_word} x "
        f"{repeats_per_job} {repeat_word} per job = {job_count} {job_word}) "
        f"on {workers} {worker_word}."
    )
    if sweep_design is not None:
        plan += f" Sweep design: {sweep_design}."
    return plan


def build_argument_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Run a paired toxin-first/antitoxin-first parameter sweep in "
            "parallel, write one CSV row per sweep job, and write a separate "
            "Markdown summary. Each parameter combination is run for "
            "multiple paired seeds/trials, and each job is passed to "
            f"simbiosis.py with --repeats {REPEATS_PER_JOB}. The default "
            "auto design uses one-at-a-time optional-axis profiles (13608 "
            "combinations x 2 paired trials x 2 origins x 1 repeat per job "
            "= 54432 simulations / 54432 jobs); pass --sweep-design full "
            "for the exhaustive 1417176-combination joint factorial."
        )
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=min(16, os.cpu_count() or 1),
        help="Parallel worker processes (default: min(16, CPU count)).",
    )
    parser.add_argument(
        "--max-tasks-per-child",
        type=int,
        default=DEFAULT_MAX_TASKS_PER_CHILD,
        help=(
            "Recycle each worker process after this many jobs "
            f"(default: {DEFAULT_MAX_TASKS_PER_CHILD}; use a larger value "
            "to reduce process-start overhead)."
        ),
    )
    parser.add_argument(
        "--seeds",
        "--repeats",
        dest="seeds",
        type=int,
        default=2,
        help=(
            "Number of paired trials (different seeds) per parameter "
            "combination; --repeats is an alias (default: 2)."
        ),
    )
    parser.add_argument(
        "--days",
        type=int,
        default=1600,
        help="Maximum days per simulation (default: 1600).",
    )
    parser.add_argument(
        "--sweep-design",
        choices=SWEEP_DESIGNS,
        default=DEFAULT_SWEEP_DESIGN,
        help=(
            "Grid construction: 'auto' uses the full joint factorial when it "
            f"has at most {AUTO_FULL_FACTORIAL_LIMIT} combinations, otherwise "
            "varies each optional CI axis one at a time around the baseline; "
            "'full' forces every joint combination; 'one-at-a-time' forces "
            "the reduced design."
        ),
    )
    parser.add_argument("--limit", type=int, default=0, help=argparse.SUPPRESS)
    parser.add_argument("--benefits", default=None)
    parser.add_argument("--costs", default=None)
    parser.add_argument(
        "--mutation-rates",
        default=None,
        help=(
            "Comma-separated --mutation-rate values (default "
            "0,0.001,0.01; per-trait per-birth mutation probability)."
        ),
    )
    parser.add_argument("--recruits", default=None)
    parser.add_argument("--migrations", default=None)
    parser.add_argument(
        "--elevation-probabilities",
        default=None,
        help=(
            "Comma-separated --elevation-min-traversal-probability values "
            "(default 0.25,0.5: historical barrier and moderately weaker "
            "barrier)."
        ),
    )
    parser.add_argument("--prevalences", default=None)
    parser.add_argument(
        "--ci-loss-rates",
        default=None,
        help=(
            "Optional comma-separated --ci-loss-rate values "
            "(default 0,0.0001,0.001; Martinez et al. 2020 cifB "
            "pseudogenization)."
        ),
    )
    parser.add_argument(
        "--antitoxin-loss-rates",
        default=None,
        help=(
            "Optional comma-separated --antitoxin-loss-rate values "
            "(default 0,0.0005,0.001; conditional cifA loss after cifB)."
        ),
    )
    parser.add_argument(
        "--lgt-rates",
        default=None,
        help=(
            "Optional comma-separated --lgt-rate values for intact-tandem "
            "horizontal transfer (default 0,0.0005,0.001)."
        ),
    )
    parser.add_argument(
        "--recombination-rates",
        default=None,
        help=(
            "Optional comma-separated --cif-recombination-rate values "
            "(default 0,0.001,0.002)."
        ),
    )
    parser.add_argument(
        "--ci-models",
        default=None,
        help=(
            "Optional comma-separated --ci-model values "
            "(default ta,2x1)."
        ),
    )
    parser.add_argument(
        "--toxin-enzymatic-activities",
        default=None,
        help=(
            "Optional comma-separated --toxin-enzymatic-activity values "
            "(default 1.0,0.4167,0.0: wild type, V875L-like hypomorph and "
            "catalytically inactive toxin; Beckmann et al. 2021)."
        ),
    )
    parser.add_argument(
        "--hypomorph-rates",
        default=None,
        help=(
            "Optional comma-separated --hypomorph-rate values "
            "(default 0,0.0005,0.001; single-mutation catalytic weakening, "
            "Beckmann et al. 2021)."
        ),
    )
    parser.add_argument(
        "--output",
        default=DEFAULT_OUTPUT,
        help=f"CSV output path (default: {DEFAULT_OUTPUT}).",
    )
    parser.add_argument(
        "--summary",
        default=None,
        help=(
            "Markdown summary output path (default: "
            "<output stem>_summary.md beside the CSV)."
        ),
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_argument_parser()
    args = parser.parse_args(argv)
    if args.seeds < 1:
        parser.error("--seeds/--repeats must be at least 1.")
    if args.days < 0:
        parser.error("--days must not be negative.")
    if args.workers < 1:
        parser.error("--workers must be at least 1.")
    if args.max_tasks_per_child < 1:
        parser.error("--max-tasks-per-child must be at least 1.")

    def floats(text, default):
        if text is None:
            return default
        return tuple(
            float(part.strip()) for part in text.split(",") if part.strip()
        )

    def strings(text, default):
        if text is None:
            return default
        return tuple(
            part.strip() for part in text.split(",") if part.strip()
        )

    benefit_values = floats(args.benefits, BENEFITS)
    cost_values = floats(args.costs, COSTS)
    mutation_values = floats(args.mutation_rates, MUTATION_RATES)
    recruit_values = floats(args.recruits, RECRUIT_RATES)
    migration_values = floats(args.migrations, MIGRATION_RATES)
    elevation_values = floats(
        args.elevation_probabilities, ELEVATION_TRAVERSAL_PROBABILITIES
    )
    prevalence_values = floats(args.prevalences, PREVALENCES)
    ci_loss_values = floats(args.ci_loss_rates, CI_LOSS_RATES)
    antitoxin_loss_values = floats(
        args.antitoxin_loss_rates, ANTITOXIN_LOSS_RATES
    )
    lgt_values = floats(args.lgt_rates, LGT_RATES)
    recombination_values = floats(
        args.recombination_rates, RECOMBINATION_RATES
    )
    ci_model_values = strings(args.ci_models, CI_MODELS)
    toxin_activity_values = floats(
        args.toxin_enzymatic_activities, TOXIN_ENZYMATIC_ACTIVITIES
    )
    hypomorph_values = floats(args.hypomorph_rates, HYPOMORPH_RATES)
    full_combinations = _full_factorial_combinations(
        benefit_values,
        cost_values,
        recruit_values,
        migration_values,
        elevation_values,
        prevalence_values,
        ci_loss_values,
        antitoxin_loss_values,
        lgt_values,
        recombination_values,
        ci_model_values,
        toxin_activity_values,
        hypomorph_values,
        mutation_values,
    )
    resolved_design = _resolve_sweep_design(
        args.sweep_design, full_combinations
    )
    jobs = build_jobs(
        args.seeds,
        args.days,
        benefits=benefit_values,
        costs=cost_values,
        mutation_rates=mutation_values,
        recruits=recruit_values,
        migrations=migration_values,
        elevations=elevation_values,
        prevalences=prevalence_values,
        ci_loss_rates=ci_loss_values,
        antitoxin_loss_rates=antitoxin_loss_values,
        lgt_rates=lgt_values,
        recombination_rates=recombination_values,
        ci_models=ci_model_values,
        toxin_enzymatic_activities=toxin_activity_values,
        hypomorph_rates=hypomorph_values,
        sweep_design=resolved_design,
    )
    if args.limit:
        jobs = jobs[: args.limit]
    combinations = len({job[0] for job in jobs})
    total_jobs = len(jobs)
    total_simulations = total_jobs * REPEATS_PER_JOB
    print(
        format_run_plan(
            total_jobs,
            combinations,
            args.seeds,
            REPEATS_PER_JOB,
            args.workers,
            resolved_design,
        ),
        flush=True,
    )
    rows = []
    started = time.perf_counter()
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=args.workers,
        max_tasks_per_child=args.max_tasks_per_child,
    ) as pool:
        futures = [pool.submit(run_job, job) for job in jobs]
        for future in concurrent.futures.as_completed(futures):
            row = future.result()
            rows.append(row)
            if row.get("error"):
                print(
                    f"ERROR: combo {row.get('combo_id')} "
                    f"{row.get('hypothesis')} seed={row.get('seed')}: "
                    f"{row['error']}",
                    file=sys.stderr,
                    flush=True,
                )
                if row.get("traceback"):
                    print(
                        row["traceback"].rstrip(),
                        file=sys.stderr,
                        flush=True,
                    )
            if len(rows) % 40 == 0 or len(rows) == len(jobs):
                elapsed = time.perf_counter() - started
                rate = len(rows) / elapsed if elapsed else 0
                eta = (total_jobs - len(rows)) / rate if rate else 0
                completed_simulations = len(rows) * REPEATS_PER_JOB
                print(
                    f"{len(rows)}/{total_jobs} jobs "
                    f"({completed_simulations}/{total_simulations} "
                    f"simulations) done, {elapsed:.1f}s elapsed, "
                    f"ETA {eta:.0f}s",
                    flush=True,
                )
    rows.sort(
        key=lambda row: (
            row["combo_id"], row["hypothesis"], row["seed_index"]
        )
    )
    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=CSV_FIELDS, extrasaction="ignore"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    errors = sum(1 for row in rows if row.get("error"))
    print(
        f"Wrote {out_path} ({len(rows)} rows, "
        f"{len(rows) * REPEATS_PER_JOB} simulations, {errors} errors)",
        flush=True,
    )
    summary = summarize_sweep_rows(rows)
    summary_path = (
        Path(args.summary)
        if args.summary
        else _default_summary_path(out_path)
    )
    write_sweep_summary(summary, summary_path)
    print(
        f"Wrote {summary_path} (winner: {summary['overall']['winner']}, "
        f"McNemar p={_fmt_p(summary['overall'].get('mcnemarExactP'))})",
        flush=True,
    )
    return 0 if errors == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
