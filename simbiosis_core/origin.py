"""Toxin-first vs antitoxin-first origin-study records and summaries."""

from __future__ import annotations

import math
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .experiment import Experiment


def _origin_run_record(
    experiment: "Experiment",
    hypothesis: str,
    effect: float,
    seed: int | None,
    pair_id: int | None,
) -> dict[str, object]:
    """Summarise one toxin-first/antitoxin-first run for paired reporting.

    ``fixed`` uses the simulation's existing threshold/window criterion
    (``fixationReachedDay``), so exact fixation and near-fixation are both
    counted as fixed; the ``exactFixation`` flag keeps them distinguishable.
    ``completeFinalFrequency`` isolates how much of the final population
    carries a recruited complex (``taPhase == "complex"``) rather than a
    solo gene.  ``functionalCiFinalFrequency`` additionally requires that the
    complex still has functional toxin and antitoxin loci, so post-fixation
    cif pseudogenization (Martinez et al. 2020) is not counted as intact CI.
    """
    if experiment.lean_diagnostics:
        total = experiment.final_population_size
        complete_frequency = (
            experiment.final_complete_carriers / total if total else 0.0
        )
        functional_ci_frequency = (
            experiment.final_functional_ci_carriers / total if total else 0.0
        )
    else:
        complete_ids = {
            metadata.get("strainId")
            for metadata in experiment.strain_metadata.values()
            if metadata.get("taPhase") == "complex"
        }
        complete_carriers = sum(
            count
            for strain_id, count in experiment.final_strain_counts.items()
            if strain_id in complete_ids
        )
        complete_frequency = (
            complete_carriers / experiment.final_population_size
            if experiment.final_population_size
            else 0.0
        )
        functional_ci_frequency = (
            experiment.final_ci_functional_frequency()
        )
    return {
        "hypothesis": hypothesis,
        "effect": effect,
        "seed": seed,
        "pairId": pair_id,
        "fixed": experiment.fixation_reached_day is not None,
        "exactFixation": experiment.stop_reason == "fixation",
        "nearFixation": experiment.stop_reason == "near_fixation",
        "stopReason": experiment.stop_reason,
        "fixationDay": experiment.fixation_reached_day,
        "finalPrevalence": (
            experiment.infection_ratio[-1]
            if experiment.infection_ratio
            else 0.0
        ),
        "recruited": experiment.recruitment_events > 0,
        "recruitmentDay": experiment.recruitment_day,
        "completeFinalFrequency": complete_frequency,
        "functionalCiFinalFrequency": functional_ci_frequency,
        "meanMigrationDistance": experiment.mean_migration_distance(),
        "migrationDistanceObservations": (
            experiment.migration_distance_count
        ),
    }


def _wilson_interval(
    successes: int,
    trials: int,
    z: float = 1.959963984540054,
) -> tuple[float | None, float | None]:
    """Return the Wilson score interval for a binomial proportion.

    ``z`` defaults to the 97.5th normal quantile, giving a 95% interval.
    Returns ``(None, None)`` when ``trials`` is zero.
    """
    if trials <= 0:
        return (None, None)
    proportion = successes / trials
    denominator = 1.0 + z * z / trials
    center = (proportion + z * z / (2.0 * trials)) / denominator
    half_width = (
        z
        * math.sqrt(
            (proportion * (1.0 - proportion) + z * z / (4.0 * trials))
            / trials
        )
        / denominator
    )
    return (max(0.0, center - half_width), min(1.0, center + half_width))


def _mcnemar_exact_p(
    toxin_first_only: int,
    antitoxin_first_only: int,
) -> float:
    """Two-sided exact McNemar p-value for paired binary outcomes.

    Under the null hypothesis the discordant pairs split equally between the
    two directions, so ``b`` and ``c`` are Binomial(b + c, 0.5).  The exact
    two-sided p-value sums the probabilities of all outcomes at least as
    extreme as the observed split.
    """
    b = max(0, int(toxin_first_only))
    c = max(0, int(antitoxin_first_only))
    n = b + c
    if n == 0:
        return 1.0
    m = min(b, c)
    # The two-sided tail already exceeds one when m >= n/2; capping early
    # avoids summing a huge binomial tail for large sweeps.
    if 2 * m >= n:
        return 1.0

    # Compute the lower binomial tail in log space, scaled by its largest
    # term C(n, m).  Working with C(n, m) and backward ratios avoids creating
    # enormous integers and avoids converting 2**n to float (which overflows
    # once n is larger than about 1024).
    log_largest = (
        math.lgamma(n + 1)
        - math.lgamma(m + 1)
        - math.lgamma(n - m + 1)
    )
    scaled_tail = 1.0
    term = 1.0
    for k in range(m, 0, -1):
        term *= k / (n - k + 1)
        scaled_tail += term
    log_p = (
        math.log(2.0)
        + math.log(scaled_tail)
        + log_largest
        - n * math.log(2.0)
    )
    if log_p >= 0.0:
        return 1.0
    if log_p < -745.0:
        return 0.0
    return math.exp(log_p)


def _summarize_origin_records(records: list[dict[str, object]]) -> dict:
    """Aggregate paired origin runs, effect sizes and paired comparisons."""
    hypotheses = ("toxin-first", "antitoxin-first")
    by_hypothesis: dict[str, dict[str, object]] = {}
    for hypothesis in hypotheses:
        rows = [row for row in records if row["hypothesis"] == hypothesis]
        fixed_rows = [row for row in rows if row["fixed"]]
        rate = len(fixed_rows) / len(rows) if rows else None
        interval = _wilson_interval(len(fixed_rows), len(rows))
        distance_observations = 0
        distance_sum = 0.0
        for row in rows:
            value = row.get("meanMigrationDistance")
            observations = row.get("migrationDistanceObservations")
            if value is None:
                continue
            if observations is None:
                # Older/origin-summary records without a sample count: count
                # the record as one observation of its reported mean.
                observations = 1
            observations = int(observations)
            if observations <= 0:
                continue
            distance_observations += observations
            distance_sum += float(value) * observations
        by_hypothesis[hypothesis] = {
            "runs": len(rows),
            "fixed": len(fixed_rows),
            "fixationRate": rate,
            "fixationRateCI95": (
                [interval[0], interval[1]]
                if interval[0] is not None and interval[1] is not None
                else None
            ),
            "exactFixation": sum(1 for row in rows if row["exactFixation"]),
            "nearFixation": sum(1 for row in rows if row["nearFixation"]),
            "eradicated": sum(
                1 for row in rows if row["stopReason"] == "eradicated"
            ),
            "dayLimit": sum(
                1 for row in rows if row["stopReason"] == "day_limit"
            ),
            "recruited": sum(1 for row in rows if row["recruited"]),
            "meanFixationDay": (
                sum(row["fixationDay"] for row in fixed_rows) / len(fixed_rows)
                if fixed_rows
                else None
            ),
            "meanFinalPrevalence": (
                sum(row["finalPrevalence"] for row in rows) / len(rows)
                if rows
                else None
            ),
            "meanCompleteFinalFrequency": (
                sum(row["completeFinalFrequency"] for row in rows) / len(rows)
                if rows
                else None
            ),
            "meanFunctionalCiFinalFrequency": (
                sum(
                    row.get("functionalCiFinalFrequency", 0.0)
                    for row in rows
                )
                / len(rows)
                if rows
                else None
            ),
            "meanMigrationDistance": (
                distance_sum / distance_observations
                if distance_observations
                else None
            ),
            "migrationDistanceObservations": distance_observations,
        }

    # Pair rows by their matched-trial id when available, otherwise by the
    # common benefit level and seed.  A pair where only one hypothesis fixed
    # is stronger evidence than comparing marginal rates.
    pairs: dict[tuple[object, ...], dict[str, bool]] = {}
    for row in records:
        pair_id = row.get("pairId")
        key = (
            (pair_id, row["seed"])
            if pair_id is not None
            else (row["effect"], row["seed"])
        )
        pairs.setdefault(key, {})[str(row["hypothesis"])] = bool(row["fixed"])
    paired_wins = {
        "toxinFirstOnly": sum(
            1
            for pair in pairs.values()
            if pair.get("toxin-first") and not pair.get("antitoxin-first")
        ),
        "antitoxinFirstOnly": sum(
            1
            for pair in pairs.values()
            if pair.get("antitoxin-first") and not pair.get("toxin-first")
        ),
        "bothFixed": sum(
            1
            for pair in pairs.values()
            if pair.get("toxin-first") and pair.get("antitoxin-first")
        ),
        "neitherFixed": sum(
            1
            for pair in pairs.values()
            if not pair.get("toxin-first") and not pair.get("antitoxin-first")
        ),
    }

    toxin = by_hypothesis["toxin-first"]
    antitoxin = by_hypothesis["antitoxin-first"]
    if not toxin["runs"] or not antitoxin["runs"]:
        winner = "not-compared"
    elif toxin["fixed"] > antitoxin["fixed"]:
        winner = "toxin-first"
    elif antitoxin["fixed"] > toxin["fixed"]:
        winner = "antitoxin-first"
    else:
        winner = "tie"
    return {
        "hypotheses": by_hypothesis,
        "paired": paired_wins,
        "pairedTrials": len(pairs),
        "mcnemarExactP": _mcnemar_exact_p(
            paired_wins["toxinFirstOnly"],
            paired_wins["antitoxinFirstOnly"],
        ),
        "winner": winner,
    }


def _format_origin_summary(summary: dict) -> str:
    """Render the origin-study report printed at the end of a study run."""
    names = {
        "toxin-first": "Toxin-first",
        "antitoxin-first": "Antitoxin-first",
    }
    lines = [
        "Toxin-first vs antitoxin-first origin summary",
        "Origin            Runs  Fixed  Exact  Near  Recruited  Mean day  Mean final prev  Complete freq  Func CI  Mean migr dist  Distance n",
    ]
    for key, name in names.items():
        stats = summary["hypotheses"][key]
        mean_day = (
            "n/a"
            if stats["meanFixationDay"] is None
            else f"{stats['meanFixationDay']:.1f}"
        )
        mean_prev = (
            "n/a"
            if stats["meanFinalPrevalence"] is None
            else f"{stats['meanFinalPrevalence']:.3f}"
        )
        complete = (
            "n/a"
            if stats["meanCompleteFinalFrequency"] is None
            else f"{stats['meanCompleteFinalFrequency']:.3f}"
        )
        functional_ci_value = stats.get("meanFunctionalCiFinalFrequency")
        functional_ci = (
            "n/a"
            if functional_ci_value is None
            else f"{functional_ci_value:.3f}"
        )
        mean_distance = stats.get("meanMigrationDistance")
        distance_text = (
            "n/a"
            if mean_distance is None
            else f"{mean_distance:.3f}"
        )
        observations = int(stats.get("migrationDistanceObservations") or 0)
        lines.append(
            f"{name:<17} {stats['runs']:>4}  {stats['fixed']:>5}  "
            f"{stats['exactFixation']:>5}  {stats['nearFixation']:>4}  "
            f"{stats['recruited']:>9}  {mean_day:>8}  {mean_prev:>16}  "
            f"{complete:>13}  {functional_ci:>8}  {distance_text:>14}  "
            f"{observations:>10}"
        )
    paired = summary["paired"]
    lines.append(
        "Paired outcomes: "
        f"toxin-first only={paired['toxinFirstOnly']}, "
        f"antitoxin-first only={paired['antitoxinFirstOnly']}, "
        f"both={paired['bothFixed']}, neither={paired['neitherFixed']}"
    )
    winner = summary["winner"]
    if winner == "tie":
        lines.append("More frequent fixation: tie")
    elif winner == "not-compared":
        lines.append("More frequent fixation: not compared (single hypothesis run)")
    else:
        lines.append(f"More frequent fixation: {winner}")
    return "\n".join(lines)
