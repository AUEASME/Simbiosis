"""Shared helpers for focused Simbiosis research-question drivers.

The broad ``targeted_drivers/ta_origin_sweep.py`` driver deliberately uses the public CLI and
parses concise summaries.  Targeted drivers also run modest parameter grids,
but need access to engine-level diagnostics (spatial histories, trait
distributions, multi-strain introductions) that are not all printed by the
CLI.  This module therefore runs the same public model classes directly and
returns normalized Python dictionaries suitable for CSV/Markdown output.
"""

from __future__ import annotations

import concurrent.futures
import csv
import random
import statistics
import time
from dataclasses import asdict, is_dataclass
from pathlib import Path
from typing import Any, Iterable

import simbiosis
from simbiosis_core.presets import PRESETS

# ExperimentParams.__slots__ includes all explicit and option-generated fields.
_PARAM_FIELDS = frozenset(simbiosis.ExperimentParams.__slots__)
_BASE_PRESET = {
    key: value
    for key, value in PRESETS["caspari-watson"].items()
    if key in _PARAM_FIELDS
}


def _coerce_strain_seed(spec: Any) -> simbiosis.StrainSeed:
    if isinstance(spec, simbiosis.StrainSeed):
        return spec
    if is_dataclass(spec):
        spec = asdict(spec)
    if not isinstance(spec, dict):
        raise TypeError("strain seed must be a StrainSeed or dictionary")
    return simbiosis.StrainSeed(**spec)


def make_params(
    overrides: dict[str, Any] | None = None,
) -> simbiosis.ExperimentParams:
    """Build ExperimentParams from a neutral baseline plus explicit overrides.

    ``caspari-watson`` supplies the Fine/Turelli neutral core.  Any key not
    accepted by ExperimentParams raises a clear error instead of silently
    being ignored.
    """
    values = dict(_BASE_PRESET)
    for key, value in (overrides or {}).items():
        if key not in _PARAM_FIELDS:
            raise ValueError(f"Unknown ExperimentParams field: {key!r}")
        values[key] = value
    return simbiosis.ExperimentParams(**values)


def run_simulation(
    *,
    seed: int,
    parameter_overrides: dict[str, Any] | None = None,
    days: int = 600,
    width: int = 18,
    height: int = 18,
    carrying_capacity: int = 32,
    infected_male_fraction: float = 0.25,
    infected_female_fraction: float = 0.25,
    strain_seeds: Iterable[Any] = (),
    spatial_diagnostics: bool = False,
    mating_mode: str = "random",
    population_control: str = "random",
    fixation_threshold: float = simbiosis.DEFAULT_FIXATION_THRESHOLD,
    fixation_window: int = simbiosis.DEFAULT_FIXATION_WINDOW,
    terrain=None,
):
    """Run one deterministic experiment and return ``(experiment, metrics)``.

    The RNG is seeded once before terrain generation/population setup, matching
    the simulator's CLI convention.  If a shared ``terrain`` object is given
    (for paired strain treatments) it is reused without regenerating noise.
    """
    overrides = dict(parameter_overrides or {})
    random.seed(int(seed))
    if terrain is None:
        terrain = simbiosis.generate_terrain(width, height)
    params = make_params(overrides)
    experiment = simbiosis.Experiment(
        float(infected_male_fraction),
        float(infected_female_fraction),
        float(params.ci_kill_rate),
        float(params.ci_rescue_rate),
        float(params.relative_fecundity),
        float(params.maternal_transmission_rate),
        float(params.relative_survival),
    )
    experiment.preset = "targeted-driver"
    experiment.scenario_parameters = dict(overrides)
    experiment.ta_origin_hypothesis = str(
        getattr(params, "ta_origin_hypothesis", "none")
    )
    experiment.spatial_diagnostics = bool(spatial_diagnostics)
    engine = simbiosis.SimulationEngine(
        terrain.terrain,
        int(carrying_capacity),
        experiment,
        params,
        mating_mode=mating_mode,
        population_control=population_control,
        fixation_threshold=float(fixation_threshold),
        fixation_window=int(fixation_window),
    )
    engine.days = int(days)
    for raw_seed in strain_seeds:
        engine.add_strain_seed(_coerce_strain_seed(raw_seed))
    world = simbiosis.World(
        int(width),
        int(height),
        terrain,
        elevation_min_traversal_probability=float(
            params.elevation_min_traversal_probability
        ),
    )
    engine.run(world, display=None, delay=0.0)
    return experiment, summarize_experiment(experiment, world)


def summarize_experiment(experiment, world=None) -> dict[str, Any]:
    """Extract compact, driver-friendly metrics from a finished Experiment."""
    evolution = experiment.evolutionary_series
    spatial = experiment.spatial_history
    last = spatial[-1] if spatial else {}
    final_prevalence = (
        experiment.infection_ratio[-1] if experiment.infection_ratio else 0.0
    )
    metrics: dict[str, Any] = {
        "stop_reason": experiment.stop_reason,
        "sim_day": experiment.simulation_length,
        "final_prevalence": final_prevalence,
        "fixed": int(experiment.fixation_reached_day is not None),
        "fixation_reached_day": experiment.fixation_reached_day,
        "final_population_size": experiment.final_population_size,
        "mean_migration_distance": experiment.mean_migration_distance(),
        "final_ci_kill_p50": (
            evolution["ciKillRateP50"][-1]
            if evolution.get("ciKillRateP50")
            else 0.0
        ),
        "final_effective_ci_p50": (
            evolution["effectiveCiKillRateP50"][-1]
            if evolution.get("effectiveCiKillRateP50")
            else 0.0
        ),
        "initial_ci_kill_p50": (
            evolution["ciKillRateP50"][0]
            if evolution.get("ciKillRateP50")
            else 0.0
        ),
        "mean_intact_modules_final": (
            evolution["meanIntactModulesPerHost"][-1]
            if evolution.get("meanIntactModulesPerHost")
            else 0.0
        ),
        "mean_distinct_systems_final": (
            evolution["meanDistinctSystemsPerHost"][-1]
            if evolution.get("meanDistinctSystemsPerHost")
            else 0.0
        ),
        "multi_system_host_fraction_final": (
            evolution["multiSystemHostFraction"][-1]
            if evolution.get("multiSystemHostFraction")
            else 0.0
        ),
        "mean_host_antidote_alleles_final": (
            evolution["meanHostAntidoteAlleles"][-1]
            if evolution.get("meanHostAntidoteAlleles")
            else 0.0
        ),
        "multi_antidote_host_fraction_final": (
            evolution["multiAntidoteHostFraction"][-1]
            if evolution.get("multiAntidoteHostFraction")
            else 0.0
        ),
        "host_antidote_capture_events": experiment.host_antidote_capture_events,
        "strain_module_transfer_events": experiment.strain_module_transfer_events,
        "lgt_events": experiment.lgt_events,
        "horizontal_transfer_events": experiment.horizontal_transfer_events,
        "ci_loss_events": experiment.ci_loss_events,
        "recruitment_events": experiment.recruitment_events,
        "introduction_count": sum(
            event.get("infected", 0) for event in experiment.introduction_events
        ),
        "occupied_cells_final": last.get("occupiedCells", 0),
        "infected_cells_final": last.get("infectedCells", 0),
        "empty_cells_final": last.get("emptyCells", 0),
        "mean_cell_prevalence_final": last.get("meanCellPrevalence", 0.0),
        "census_final_spatial": last.get("census", 0),
    }
    # Final strain frequencies by stable strain id; useful for replacement
    # drivers without carrying the entire per-day strain table in every row.
    final_counts = experiment.final_strain_counts
    total = experiment.final_population_size
    for strain_id, count in sorted(final_counts.items()):
        metrics[f"strain_{strain_id}_frequency"] = (
            count / total if total else 0.0
        )
        metrics[f"strain_{strain_id}_carriers"] = count
    return metrics


def as_bool(value: Any) -> bool:
    if isinstance(value, str):
        return value.strip().lower() in {"1", "true", "yes", "y"}
    return bool(value)


def write_csv(rows: list[dict[str, Any]], path: str | Path) -> None:
    """Write driver rows to CSV, preserving a stable column order."""
    if not rows:
        return
    fieldnames: list[str] = []
    seen: set[str] = set()
    for row in rows:
        for key in row:
            if key not in seen:
                seen.add(key)
                fieldnames.append(key)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _numeric_columns(rows: list[dict[str, Any]]) -> list[str]:
    columns = []
    for key in rows[0] if rows else []:
        values = [row.get(key) for row in rows if row.get(key) is not None]
        if values and all(isinstance(value, (int, float)) for value in values):
            columns.append(key)
    return columns


def write_markdown_summary(
    rows: list[dict[str, Any]],
    path: str | Path,
    *,
    title: str,
    group_by: str | None = None,
) -> None:
    """Write a compact Markdown report with overall/grouped numeric means."""
    lines = [f"# {title}", "", f"- Runs: {len(rows)}", ""]
    numeric = _numeric_columns(rows)
    if numeric:
        lines.extend(
            [
                "## Overall means",
                "",
                "| Metric | Mean | Std | Min | Max |",
                "| --- | ---: | ---: | ---: | ---: |",
            ]
        )
        for key in numeric:
            values = [
                float(row[key])
                for row in rows
                if isinstance(row.get(key), (int, float))
            ]
            if not values:
                continue
            mean = statistics.fmean(values)
            std = statistics.pstdev(values) if len(values) > 1 else 0.0
            lines.append(
                f"| {key} | {mean:.4g} | {std:.4g} | "
                f"{min(values):.4g} | {max(values):.4g} |"
            )
    if group_by:
        groups: dict[str, list[dict[str, Any]]] = {}
        for row in rows:
            groups.setdefault(str(row.get(group_by)), []).append(row)
        for value in sorted(groups):
            group_rows = groups[value]
            lines.extend(
                [
                    "",
                    f"## {group_by} = {value} (n={len(group_rows)})",
                    "",
                    "| Metric | Mean |",
                    "| --- | ---: |",
                ]
            )
            for key in numeric:
                vals = [
                    float(row[key])
                    for row in group_rows
                    if isinstance(row.get(key), (int, float))
                ]
                if vals:
                    lines.append(f"| {key} | {statistics.fmean(vals):.4g} |")
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


def mean_value(
    rows: list[dict[str, Any]],
    key: str,
    *,
    default: float | None = None,
) -> float | None:
    """Mean of a numeric CSV column, ignoring blank/None entries."""
    values = [
        float(row[key])
        for row in rows
        if row.get(key) is not None and row.get(key) != ""
    ]
    if not values:
        return default
    return statistics.fmean(values)


def rate_value(
    rows: list[dict[str, Any]],
    predicate,
) -> float | None:
    """Fraction of rows satisfying ``predicate`` (0..1), or None if empty."""
    if not rows:
        return None
    return sum(1 for row in rows if predicate(row)) / len(rows)


def mean_metric(key: str, *, default: float | None = None):
    """Return a metric callable computing the mean of one row column."""
    return lambda rows: mean_value(rows, key, default=default)


def mean_percent_metric(key: str):
    """Return a metric callable for a 0..1 column expressed as a percentage."""
    def metric(rows):
        mean = mean_value(rows, key)
        return None if mean is None else mean * 100.0
    return metric


def percent_metric(predicate):
    """Return a metric callable computing a 0..100 percentage of rows."""
    def metric(rows):
        rate = rate_value(rows, predicate)
        return None if rate is None else rate * 100.0
    return metric


def count_metric(predicate):
    """Return a metric callable counting rows satisfying ``predicate``."""
    return lambda rows: sum(1 for row in rows if predicate(row))


def format_value(value: Any) -> str:
    """Format a summary value compactly for Markdown tables."""
    if value is None:
        return "—"
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, (int, float)):
        return f"{float(value):.4g}"
    return str(value).replace("|", "\\|").replace("\n", " ")


def append_table(
    lines: list[str],
    headers: list[str],
    body: list[list[Any]],
) -> None:
    """Append a simple Markdown table."""
    lines.append("| " + " | ".join(str(header) for header in headers) + " |")
    lines.append("| " + " | ".join("---" for _ in headers) + " |")
    for row in body:
        lines.append(
            "| " + " | ".join(format_value(cell) for cell in row) + " |"
        )


def append_metric_table(
    lines: list[str],
    rows: list[dict[str, Any]],
    metrics: list[tuple[str, Any]],
) -> None:
    """Append a vertical table of named metrics over ``rows``."""
    body = [
        [label, fn(rows)]
        for label, fn in metrics
    ]
    append_table(lines, ["Metric", "Value"], body)


def _group_sort_key(value: Any):
    try:
        return (0, float(value))
    except (TypeError, ValueError):
        return (1, str(value))


def group_rows(
    rows: list[dict[str, Any]],
    key: str,
) -> dict[Any, list[dict[str, Any]]]:
    """Group rows by one column while preserving values as dictionary keys."""
    groups: dict[Any, list[dict[str, Any]]] = {}
    for row in rows:
        groups.setdefault(row.get(key), []).append(row)
    return groups


def append_group_table(
    lines: list[str],
    rows: list[dict[str, Any]],
    key: str,
    columns: list[tuple[str, Any]],
    *,
    heading: str | None = None,
    include_single: bool = True,
) -> None:
    """Append one grouped comparison table for a driver axis.

    ``columns`` is a list of ``(heading, callable)`` pairs.  Each callable
    receives the subset of rows for one axis value and returns a summary
    value.  When ``include_single`` is false, axes with only one observed
    value are omitted so default smoke runs remain concise.
    """
    groups = group_rows(rows, key)
    if not groups or (not include_single and len(groups) <= 1):
        return
    if heading:
        lines.extend(["", f"### {heading}"])
    headers = [key] + [label for label, _ in columns]
    body = []
    for value in sorted(groups, key=_group_sort_key):
        group = groups[value]
        body.append(
            [value]
            + [fn(group) for _, fn in columns]
        )
    append_table(lines, headers, body)


def append_full_numeric_means(
    lines: list[str],
    rows: list[dict[str, Any]],
    *,
    heading: str = "Complete numeric metric means",
) -> None:
    """Append the generic numeric summary as a detailed appendix."""
    numeric = _numeric_columns(rows)
    if not numeric:
        return
    lines.extend(
        [
            "",
            f"## {heading}",
            "",
            "| Metric | Mean | Std | Min | Max |",
            "| --- | ---: | ---: | ---: | ---: |",
        ]
    )
    for key in numeric:
        values = [
            float(row[key])
            for row in rows
            if isinstance(row.get(key), (int, float))
        ]
        if not values:
            continue
        mean = statistics.fmean(values)
        std = statistics.pstdev(values) if len(values) > 1 else 0.0
        lines.append(
            f"| {key} | {mean:.4g} | {std:.4g} | "
            f"{min(values):.4g} | {max(values):.4g} |"
        )


def write_markdown_lines(path: str | Path, lines: list[str]) -> None:
    """Write preformatted Markdown lines to ``path``."""
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_float_list(
    text: str | None,
    default: tuple[float, ...],
) -> tuple[float, ...]:
    if text is None:
        return default
    values = tuple(
        float(part.strip()) for part in text.split(",") if part.strip()
    )
    if not values:
        raise ValueError("axis list must not be empty")
    return values


def execute_jobs(
    run_fn,
    jobs: list[Any],
    workers: int = 1,
    *,
    progress_label: str | None = None,
) -> list[dict]:
    """Run driver jobs serially or in worker processes.

    When ``progress_label`` is supplied, print an immediate start line and a
    flushed completion line after every job.  The long-running Q1 driver needs
    this because its default runs can take many seconds each; without progress
    output a serial run can look hung even though it is still simulating.
    """
    total = len(jobs)
    if progress_label is not None:
        print(
            f"{progress_label}: starting {total} job(s) on "
            f"{max(1, int(workers))} worker(s)...",
            flush=True,
        )
    if total == 0:
        return []
    started = time.perf_counter()
    if workers <= 1 or total <= 1:
        results: list[dict] = []
        for index, job in enumerate(jobs, start=1):
            results.append(run_fn(job))
            if progress_label is not None:
                elapsed = time.perf_counter() - started
                print(
                    f"{progress_label}: {index}/{total} done "
                    f"({elapsed:.1f}s elapsed)",
                    flush=True,
                )
        return results
    results = [None] * total
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=int(workers)
    ) as pool:
        futures = {
            pool.submit(run_fn, job): index
            for index, job in enumerate(jobs)
        }
        completed = 0
        for future in concurrent.futures.as_completed(futures):
            index = futures[future]
            results[index] = future.result()
            completed += 1
            if progress_label is not None:
                elapsed = time.perf_counter() - started
                print(
                    f"{progress_label}: {completed}/{total} done "
                    f"({elapsed:.1f}s elapsed)",
                    flush=True,
                )
    return results


def default_paths(stem: str, output: str | None, summary: str | None):
    """Return explicit or convention-based CSV/Markdown output paths."""
    csv_path = Path(output) if output else Path(f"{stem}_results.csv")
    summary_path = (
        Path(summary)
        if summary
        else csv_path.with_name(f"{csv_path.stem}_summary.md")
    )
    return csv_path, summary_path


def add_common_arguments(parser) -> None:
    """Add flags shared by all targeted drivers."""
    parser.add_argument(
        "--seeds", type=int, default=2, help="Seeds per condition."
    )
    parser.add_argument(
        "--days", type=int, default=600, help="Maximum simulation days."
    )
    parser.add_argument(
        "--workers", type=int, default=1, help="Worker processes."
    )
    parser.add_argument(
        "--limit", type=int, default=0, help="Debug limit on scheduled runs."
    )
    parser.add_argument("--output", default=None, help="Raw results CSV path.")
    parser.add_argument(
        "--summary", default=None, help="Markdown summary path."
    )
