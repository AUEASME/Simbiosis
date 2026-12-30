"""Random, numerical, matching and summary helpers for the model."""

from __future__ import annotations

import math
import random


_rand = random.random


def _shuffle(items: list) -> None:
    """Fisher-Yates shuffle matching ``random.shuffle`` RNG consumption."""
    getrandbits = random.getrandbits
    for index in range(len(items) - 1, 0, -1):
        upper = index + 1
        bits = upper.bit_length()
        chosen = getrandbits(bits)
        while chosen >= upper:
            chosen = getrandbits(bits)
        items[index], items[chosen] = items[chosen], items[index]


# ---------------------------------------------------------------------------
# Random and numerical helpers
# ---------------------------------------------------------------------------


def _randbit() -> int:
    """Return one random bit (0 or 1) with equal probability."""
    return 1 if _rand() >= 0.5 else 0


def _clamp(value: float, low: float, high: float) -> float:
    """Clamp ``value`` to the closed interval [low, high]."""
    return max(low, min(high, value))


def _trait_mutation(value: float, step: float, low: float, high: float) -> float:
    """Return ``value`` shifted by a random +/- amount and clamped to bounds.

    Used only when the user opts into mutation with ``--mutation-rate``.
    Each call consumes two random numbers: one for the sign and one for the
    magnitude, matching the behaviour of the original evolutionary model.
    """
    direction = -1.0 if _rand() < 0.5 else 1.0
    return _clamp(value + direction * _rand() * step, low, high)


def _environment_temperature(cell: "MapCell", day: int, params: "ExperimentParams") -> float:
    """Return the cell temperature used for context-dependent CI.

    Turelli et al. (2022) note that CI intensity varies with temperature.
    The model is neutral at the default ``--ci-temperature-sensitivity 0``;
    when enabled, a seasonal sine wave plus a static cell microclimate
    (reusing MapCell's existing nitrogen field) modulates the kill rate.
    """
    base = params.temperature
    amplitude = params.temperature_amplitude
    if amplitude == 0.0:
        return base
    period = max(1.0, params.temperature_period)
    microclimate = (cell.nitrogen_in_environment - 0.5) * 2.0
    return base + amplitude * (
        math.sin(2.0 * math.pi * day / period) + 0.5 * microclimate
    )


def _host_antidote_match(host_antidote: list[int] | None, toxin: list[int]) -> float:
    """Fraction of a male strain's toxin bits matched by a host antidote.

    Driscoll et al. (2020) found two divergent CI-like antidote genes in the
    cat flea genome; a full bit match gives complete rescue, while partial
    matches model divergent or mutated host antidotes.
    """
    if not host_antidote or not toxin or len(host_antidote) != len(toxin):
        return 0.0
    matches = sum(a == b for a, b in zip(host_antidote, toxin))
    return matches / len(toxin)


def _bit_match_fraction(toxin: list[int], antitoxin: list[int]) -> float:
    """Fraction of matching lock-and-key bits between a toxin and antitoxin.

    Used for every toxin-antitoxin module of a strain.  Turelli's (1994)
    pairwise compatibility ``H_ij`` is a single module; the Beckmann et al.
    (2023) / background-notes multiple-operon extension applies this same
    score to each module and combines unmatched modules multiplicatively.
    """
    if not toxin or not antitoxin or len(toxin) != len(antitoxin):
        return 0.0
    matches = sum(a == b for a, b in zip(toxin, antitoxin))
    return matches / len(toxin)


def _series_stats(series: list[float]) -> dict[str, float | None]:
    """Return mean/std/min/max/final statistics for a numeric time series.

    Used by ``Experiment.strainSummary``, ``traitSummary`` and
    ``trendSummary``.  Population standard deviation is reported (divide by
    n); this is descriptive summary output for mutation trajectories, as
    requested in background/notes/2026_01_20.md.
    """
    if not series:
        return {"mean": None, "std": None, "min": None, "max": None, "final": None}
    count = len(series)
    mean = sum(series) / count
    variance = sum((value - mean) ** 2 for value in series) / count
    return {
        "mean": mean,
        "std": math.sqrt(variance),
        "min": min(series),
        "max": max(series),
        "final": series[-1],
    }


def _estimate_oscillation_period(
    series: list[float], max_lag: int = 100
) -> float | None:
    """Estimate a dominant period from a prevalence/trait time series.

    Uses the first positive local maximum of the autocorrelation function
    after an initial decline; this is deliberately simple, standard-library
    only and intended as a descriptive diagnostic for the post-fixation
    periodicity question in background/notes/2024-08-08.md.  Returns None
    for short, flat or monotonic series where no cycle is identifiable.
    """
    count = len(series)
    if count < 6:
        return None
    mean = sum(series) / count
    centered = [value - mean for value in series]
    denominator = sum(value * value for value in centered)
    if denominator <= 1e-12:
        return None
    limit = min(max_lag, count // 2)
    if limit < 2:
        return None
    acf: list[tuple[int, float]] = []
    for lag in range(1, limit + 1):
        numerator = sum(
            centered[index] * centered[index - lag]
            for index in range(lag, count)
        )
        acf.append((lag, numerator / denominator))
    for index in range(1, len(acf) - 1):
        lag, value = acf[index]
        previous_value = acf[index - 1][1]
        next_value = acf[index + 1][1]
        # A genuine cycle dips before rising to a local positive peak.
        dipped = any(earlier < value for _, earlier in acf[:index])
        if dipped and value > previous_value and value >= next_value and value > 0.05:
            return float(lag)
    return None


def _binomial(n: int, p: float) -> int:
    """Draw ``Binomial(n, p)`` using the standard library only.

    The agent-based model needs integer offspring counts, but using
    ``round(n * p)`` would erase rare events such as maternal leakage when
    ``p = 0.999`` and ``n = 100`` (99.9 rounds back to 100 every time).  That
    would make imperfect maternal transmission disappear and artificially
    turn Turelli's ``mu`` into zero.  Sampling the binomial distribution
    preserves the exact expected counts (``E[X] = n p``) while retaining the
    demographic stochasticity expected in a finite population.

    The implementation uses the geometric-skipping (first-waiting-time)
    method for ``p <= 0.5`` and complements for ``p > 0.5``.  It is O(n p)
    in expectation, which is efficient for both the small leakage probability
    (``1 - d``) and moderate CI hatch probabilities.
    """
    if n <= 0 or p <= 0.0:
        return 0
    if p >= 1.0:
        return n
    if p > 0.5:
        # Binomial(n, p) = n - Binomial(n, 1 - p); the complement is small
        # for near-perfect transmission, making the loop very cheap.
        return n - _binomial(n, 1.0 - p)

    # For p <= 0.5, skip directly to the next success using a geometric
    # waiting time.  ``log(1 - p)`` is negative; log(u)/log(1-p) yields the
    # number of failures before the next success for U ~ Uniform(0, 1].
    log_one_minus_p = math.log1p(-p)
    successes = 0
    trials_used = 0
    while True:
        u = _rand()
        failures = 0 if u <= 0.0 else int(math.log(u) / log_one_minus_p)
        trials_used += failures
        if trials_used >= n:
            break
        # This trial is a success (it is one of the n Bernoulli trials).
        successes += 1
        trials_used += 1
        if trials_used >= n:
            break
    return successes
