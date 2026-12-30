"""Experiment JSON, trend CSV/SVG writers and output-path helpers."""

from __future__ import annotations

import json
import math
import os
from array import array
from datetime import datetime, timezone

from .experiment import Experiment


def _iter_migration_json(patterns: array, distances=None):
    length = len(patterns)
    count = length // 4
    use_distances = distances is not None and len(distances) == count
    for i in range(0, length, 4):
        if use_distances:
            distance = distances[i // 4]
        else:
            distance = math.hypot(
                patterns[i + 2] - patterns[i],
                patterns[i + 3] - patterns[i + 1],
            )
        yield (
            '{"initialLocation":{"x":%d,"y":%d},'
            '"finalLocation":{"x":%d,"y":%d},'
            '"migrationDistance":%s}'
            % (
                patterns[i],
                patterns[i + 1],
                patterns[i + 2],
                patterns[i + 3],
                format(float(distance), ".10g"),
            )
        )


def write_experiment_json(experiment: Experiment, path: str) -> None:
    """Write an experiment record, streaming the (potentially huge) migration log."""
    header = experiment.to_json_dict()
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("{")
        for key, value in header.items():
            handle.write(json.dumps(key))
            handle.write(":")
            handle.write(json.dumps(value, allow_nan=False))
            handle.write(",")
        handle.write('"migrationPatterns":[')
        patterns = experiment.migration_patterns
        distances = experiment.migration_distances
        chunk: list[str] = []
        total = len(patterns) // 4
        for index, item in enumerate(
            _iter_migration_json(patterns, distances)
        ):
            chunk.append(item)
            if len(chunk) >= 8192:
                if index - len(chunk) + 1 > 0:
                    handle.write(",")
                handle.write(",".join(chunk))
                chunk = []
        if chunk:
            if total > len(chunk):
                handle.write(",")
            handle.write(",".join(chunk))
        handle.write("]}")


def write_trend_csv(experiment: Experiment, path: str) -> None:
    """Write the fixation/CI trend series as a small dependency-free CSV.

    Requested by the handwritten 2026-08-04 short-term task ("can we replicate
    fixation in population?" / fixation curve) and background/notes/
    2024-08-08.md (periodicity after fixation).  Values are the same raw 0-1
    ratios stored in the experiment JSON; the CLI prints percentages.
    """
    series: list[tuple[str, list[float]]] = [
        ("infection_ratio", experiment.infection_ratio),
        ("average_ci_kill_rate", experiment.average_ci_kill_rate_over_time),
        (
            "average_effective_ci_kill_rate",
            experiment.average_effective_ci_kill_rate_over_time,
        ),
        ("average_ci_rescue_rate", experiment.average_ci_rescue_rate_over_time),
        ("average_relative_fecundity", experiment.average_relative_fecundity_over_time),
        ("average_maternal_transmission", experiment.average_maternal_transmission_over_time),
        ("average_relative_survival", experiment.average_relative_survival_over_time),
        ("coinfection_frequency", experiment.coinfection_frequency_over_time),
        ("host_antidote_frequency", experiment.host_antidote_frequency_over_time),
        ("local_relatedness", experiment.local_relatedness_over_time),
    ]
    row_count = min((len(values) for _, values in series), default=0)
    parent = os.path.dirname(os.path.abspath(path))
    if parent:
        os.makedirs(parent, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as handle:
        handle.write("day," + ",".join(name for name, _ in series) + "\n")
        for day in range(row_count):
            row = [str(day)] + [
                f"{values[day]:.10g}" for _, values in series
            ]
            handle.write(",".join(row) + "\n")


def write_trend_svg(experiment: Experiment, path: str) -> None:
    """Write a simple standard-library SVG line graph of the main trends.

    The project intentionally has no plotting dependency; this minimal SVG
    answers the fixation-curve graph request in background/notes/2026-08-04.md
    and the 2024-08-08 meeting notes without adding matplotlib.
    """
    series: list[tuple[str, str, list[float]]] = [
        ("infection", "#1f77b4", experiment.infection_ratio),
        ("CI kill", "#d62728", experiment.average_ci_kill_rate_over_time),
        (
            "effective CI",
            "#8c564b",
            experiment.average_effective_ci_kill_rate_over_time,
        ),
        ("CI rescue", "#2ca02c", experiment.average_ci_rescue_rate_over_time),
        ("relative F", "#9467bd", experiment.average_relative_fecundity_over_time),
        ("co-infection", "#ff7f0e", experiment.coinfection_frequency_over_time),
    ]
    width, height = 900.0, 480.0
    left, right, top, bottom = 70.0, 20.0, 50.0, 55.0
    plot_width = width - left - right
    plot_height = height - top - bottom
    all_values = [value for _, _, values in series for value in values]
    y_max = max([1.0] + all_values) if all_values else 1.0
    if y_max <= 0.0:
        y_max = 1.0
    max_points = max((len(values) for _, _, values in series), default=0)

    def x_coord(index: int) -> float:
        if max_points <= 1:
            return left
        return left + plot_width * index / (max_points - 1)

    def y_coord(value: float) -> float:
        return top + plot_height * (1.0 - value / y_max)

    lines: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{int(width)}" '
        f'height="{int(height)}" viewBox="0 0 {int(width)} {int(height)}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        f'<text x="{left:.0f}" y="28" font-family="sans-serif" font-size="16" '
        f'fill="#222">Simbiosis trends — preset={experiment.preset or "default"}, '
        f'stop={experiment.stop_reason}, day={experiment.simulation_length}</text>',
    ]
    # Axes and horizontal grid lines with y-axis labels.
    for tick_index in range(5):
        value = y_max * tick_index / 4.0
        y = y_coord(value)
        lines.append(
            f'<line x1="{left:.1f}" y1="{y:.2f}" x2="{left + plot_width:.1f}" '
            f'y2="{y:.2f}" stroke="#dddddd" stroke-width="1"/>'
        )
        lines.append(
            f'<text x="{left - 8:.1f}" y="{y + 4:.2f}" text-anchor="end" '
            f'font-family="sans-serif" font-size="11" fill="#444">{value:.2f}</text>'
        )
    lines.append(
        f'<line x1="{left:.1f}" y1="{top:.1f}" x2="{left:.1f}" '
        f'y2="{top + plot_height:.1f}" stroke="#333" stroke-width="1.2"/>'
    )
    lines.append(
        f'<line x1="{left:.1f}" y1="{top + plot_height:.1f}" '
        f'x2="{left + plot_width:.1f}" y2="{top + plot_height:.1f}" '
        f'stroke="#333" stroke-width="1.2"/>'
    )
    if max_points > 0:
        lines.append(
            f'<text x="{left:.0f}" y="{height - 15:.0f}" font-family="sans-serif" '
            f'font-size="11" fill="#444">day 0</text>'
        )
        lines.append(
            f'<text x="{left + plot_width:.0f}" y="{height - 15:.0f}" '
            f'text-anchor="end" font-family="sans-serif" font-size="11" '
            f'fill="#444">day {max_points - 1}</text>'
        )
    # Data polylines.
    for label, color, values in series:
        if not values:
            continue
        points = " ".join(
            f"{x_coord(index):.2f},{y_coord(value):.2f}"
            for index, value in enumerate(values)
        )
        lines.append(
            f'<polyline fill="none" stroke="{color}" stroke-width="2" '
            f'points="{points}"/>'
        )
    # Legend.
    legend_x = left + 10.0
    for legend_index, (label, color, _) in enumerate(series):
        y = top + 14.0 + legend_index * 17.0
        lines.append(
            f'<line x1="{legend_x:.1f}" y1="{y:.1f}" '
            f'x2="{legend_x + 24:.1f}" y2="{y:.1f}" stroke="{color}" '
            f'stroke-width="3"/>'
        )
        lines.append(
            f'<text x="{legend_x + 30:.1f}" y="{y + 4:.1f}" '
            f'font-family="sans-serif" font-size="11" fill="#333">{label}</text>'
        )
    lines.append("</svg>")
    parent = os.path.dirname(os.path.abspath(path))
    if parent:
        os.makedirs(parent, exist_ok=True)
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("\n".join(lines))


def _trend_output_path(template: str, index: int, total: int) -> str:
    """Expand ``{index}`` or suffix multiple-experiment trend outputs."""
    if "{index}" in template:
        return template.format(index=index)
    if total == 1:
        return template
    root, extension = os.path.splitext(template)
    return f"{root}_{index:04d}{extension}"


def _utc_timestamp() -> str:
    return (
        datetime.now(timezone.utc)
        .isoformat(timespec="milliseconds")
        .replace("+00:00", "Z")
        .replace(":", "-")
    )


def _unique_output_path(
    output_dir: str, base_name: str, extension: str = ".json"
) -> str:
    path = os.path.join(output_dir, base_name + extension)
    counter = 1
    while os.path.exists(path):
        path = os.path.join(
            output_dir, f"{base_name}_{counter}{extension}"
        )
        counter += 1
    return path
