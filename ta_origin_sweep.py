"""Parallel paired sweep for the Simbiosis toxin-first/antitoxin-first study.

The driver runs ``simbiosis.py`` once per hypothesis and parameter combination,
using the same seed for both origins in each paired trial.  Its CSV output has
one row per simulation, matching the format used for the broad sweep reported
in README.md.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import contextlib
import csv
import io
import itertools
import os
import re
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DEFAULT_OUTPUT = "ta_origin_sweep_results.csv"
sys.path.insert(0, str(ROOT))

# Default broad sweep: 4 benefits x 3 costs x 3 recruitment rates x
# 3 migration rates x 2 initial prevalences = 216 combinations.
BENEFITS = (0.05, 0.15, 0.30, 0.45)
COSTS = (0.0, 0.05, 0.10)
RECRUIT_RATES = (0.005, 0.02, 0.05)
MIGRATION_RATES = (0.15, 0.5, 1.0)
PREVALENCES = (0.05, 0.25)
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
    "seconds",
    "error",
)


def build_jobs(
    seed_count: int,
    days: int,
    benefits: tuple[float, ...] = BENEFITS,
    costs: tuple[float, ...] = COSTS,
    recruits: tuple[float, ...] = RECRUIT_RATES,
    migrations: tuple[float, ...] = MIGRATION_RATES,
    prevalences: tuple[float, ...] = PREVALENCES,
) -> list[tuple]:
    """Create paired single-hypothesis jobs in deterministic order.

    Both hypotheses in a pair receive the same seed and all other parameter
    values; only ``--ta-origin`` differs.  Seeds vary by parameter combination
    and replicate index so terrain/population noise is sampled across the grid.
    """
    jobs = []
    combo_id = 0
    for z, cost, recruit, migration, p0 in itertools.product(
        benefits, costs, recruits, migrations, prevalences
    ):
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
                    )
                )
        combo_id += 1
    return jobs


def run_job(job: tuple) -> dict:
    """Run one simulation through the public CLI and parse its summary."""
    import simbiosis  # imported in each worker process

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
    ) = job
    if hasattr(simbiosis, "_TERRAIN_CACHE"):
        simbiosis._TERRAIN_CACHE.clear()
    args = [
        "--preset", "ta-origin",
        "--ta-origin", hypothesis,
        "--ta-origin-effect", str(z),
        "--metabolic-cost", str(cost),
        "--ta-recruit-rate", str(recruit),
        "--migration-rate", str(migration),
        "--infected-males", str(p0),
        "--infected-females", str(p0),
        "--days", str(days),
        "--repeats", "1",
        "--seed", str(seed),
        "--display", "never",
        "--no-save",
        "--no-migration-log",
    ]
    buf = io.StringIO()
    started = time.perf_counter()
    try:
        with contextlib.redirect_stdout(buf):
            rc = simbiosis.main(args)
    except Exception as exc:  # pragma: no cover - surfaced as a CSV error row
        return {
            "combo_id": combo_id, "hypothesis": hypothesis, "seed": seed,
            "seed_index": seed_index, "benefit": z, "cost": cost,
            "recruit_rate": recruit, "migration": migration, "p0": p0,
            "rc": 1, "error": repr(exc), "seconds": time.perf_counter() - started,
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
        r"(\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s*$",
        text,
        re.MULTILINE,
    )
    if not finished or not summary:
        return {
            "combo_id": combo_id, "hypothesis": hypothesis, "seed": seed,
            "seed_index": seed_index, "benefit": z, "cost": cost,
            "recruit_rate": recruit, "migration": migration, "p0": p0,
            "rc": rc, "error": "parse failure", "seconds": elapsed,
        }
    final_ratio = finished.group(3)
    mean_day = summary.group(6)
    mean_prev = summary.group(7)
    complete_freq = summary.group(8)
    return {
        "combo_id": combo_id,
        "hypothesis": hypothesis,
        "seed": seed,
        "seed_index": seed_index,
        "benefit": z,
        "cost": cost,
        "recruit_rate": recruit,
        "migration": migration,
        "p0": p0,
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
        "seconds": elapsed,
        "error": "",
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Run a paired toxin-first/antitoxin-first parameter sweep in "
            "parallel and write one CSV row per simulation. Default grid: "
            "216 combinations x 2 paired seeds x 2 origins = 864 runs at "
            "1600 days."
        )
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=min(16, os.cpu_count() or 1),
        help="Parallel worker processes (default: min(16, CPU count)).",
    )
    parser.add_argument(
        "--seeds",
        type=int,
        default=2,
        help="Paired seeds per parameter combination (default: 2).",
    )
    parser.add_argument(
        "--days",
        type=int,
        default=1600,
        help="Maximum days per simulation (default: 1600).",
    )
    parser.add_argument("--limit", type=int, default=0, help=argparse.SUPPRESS)
    parser.add_argument("--benefits", default=None)
    parser.add_argument("--costs", default=None)
    parser.add_argument("--recruits", default=None)
    parser.add_argument("--migrations", default=None)
    parser.add_argument("--prevalences", default=None)
    parser.add_argument(
        "--output",
        default=DEFAULT_OUTPUT,
        help=f"CSV output path (default: {DEFAULT_OUTPUT}).",
    )
    args = parser.parse_args(argv)

    def floats(text, default):
        if text is None:
            return default
        return tuple(
            float(part.strip()) for part in text.split(",") if part.strip()
        )

    jobs = build_jobs(
        args.seeds,
        args.days,
        benefits=floats(args.benefits, BENEFITS),
        costs=floats(args.costs, COSTS),
        recruits=floats(args.recruits, RECRUIT_RATES),
        migrations=floats(args.migrations, MIGRATION_RATES),
        prevalences=floats(args.prevalences, PREVALENCES),
    )
    if args.limit:
        jobs = jobs[: args.limit]
    print(
        f"Running {len(jobs)} simulations ({len(jobs) // 2} paired trials) "
        f"on {args.workers} workers.",
        flush=True,
    )
    rows = []
    started = time.perf_counter()
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=args.workers
    ) as pool:
        futures = [pool.submit(run_job, job) for job in jobs]
        for future in concurrent.futures.as_completed(futures):
            rows.append(future.result())
            if len(rows) % 40 == 0 or len(rows) == len(jobs):
                elapsed = time.perf_counter() - started
                rate = len(rows) / elapsed if elapsed else 0
                eta = (len(jobs) - len(rows)) / rate if rate else 0
                print(
                    f"{len(rows)}/{len(jobs)} done, {elapsed:.1f}s elapsed, "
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
        f"Wrote {out_path} ({len(rows)} rows, {errors} errors)",
        flush=True,
    )
    return 0 if errors == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
