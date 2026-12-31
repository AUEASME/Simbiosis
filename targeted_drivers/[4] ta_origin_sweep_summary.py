"""Regenerate the TA-origin sweep Markdown summary from an existing CSV."""

from __future__ import annotations

import argparse
import csv
import importlib.util
from pathlib import Path


def _load_sweep_module():
    path = Path(__file__).resolve().parent / "[4] ta_origin_sweep.py"
    spec = importlib.util.spec_from_file_location("ta_origin_sweep", path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


ta_origin_sweep = _load_sweep_module()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Read a ta_origin_sweep results CSV and write its Markdown "
            "summary, using the same aggregation as "
            "targeted_drivers/[4] ta_origin_sweep.py."
        )
    )
    parser.add_argument(
        "csv_path",
        nargs="?",
        default=ta_origin_sweep.DEFAULT_OUTPUT,
        help=(
            "Input results CSV "
            f"(default: {ta_origin_sweep.DEFAULT_OUTPUT})."
        ),
    )
    parser.add_argument(
        "--output",
        "-o",
        default=None,
        help=(
            "Markdown summary output path (default: "
            "<input stem>_summary.md beside the CSV)."
        ),
    )
    args = parser.parse_args(argv)

    csv_path = Path(args.csv_path)
    with csv_path.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    print(f"Read {len(rows)} rows from {csv_path}; summarizing...", flush=True)

    summary = ta_origin_sweep.summarize_sweep_rows(rows)
    output_path = (
        Path(args.output)
        if args.output
        else ta_origin_sweep._default_summary_path(csv_path)
    )
    ta_origin_sweep.write_sweep_summary(summary, output_path)

    print(
        f"Valid simulations: {summary['validSimulations']}/"
        f"{summary['simulations']}; "
        f"parameter combinations: {summary['combinationCount']}"
    )
    print(f"Wrote {output_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
