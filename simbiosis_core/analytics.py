"""Analytical Fine/Turelli and Rankin helper models.

These functions are independent of the agent-based engine.  They provide the
deterministic predictions used in JSON output and let tests check the
simulation against the published statistical models.
"""

from __future__ import annotations

import math

from .helpers import _clamp


# ---------------------------------------------------------------------------
# Analytical Fine/Turelli helpers
# ---------------------------------------------------------------------------
# These functions are intentionally independent of the agent-based engine.
# They provide the deterministic prediction used in JSON output and allow the
# tests to check the simulation against the published statistical models.


def fine_next_generation(
    prevalence: float,
    relative_fecundity: float,
    relative_survival: float,
    maternal_transmission: float,
    paternal_affection: float,
) -> float:
    """Return next-generation prevalence ``B_a'`` from Fine (1978) equation (1).

    Parameters follow Fine's notation:

    ``prevalence``
        Adult prevalence ``B_a`` (assumed equal in males and females).
    ``relative_fecundity``
        Fine's ``alpha``: relative fertility of infected individuals.
    ``relative_survival``
        Fine's ``beta``: relative survival of infected individuals.
    ``maternal_transmission``
        Fine's ``d``: proportion of infected ova from infected females.
    ``paternal_affection``
        Fine's ``w``: proportion of affected sperm from infected males;
        incompatibility hatch rate is ``H = 1 - w``.

    The recursion is

        B' = beta B alpha d (1 - B + B alpha)
             / [ beta B alpha d (1 - B + B alpha)
                 + (1 - B + B alpha - B alpha w)
                   * (1 - B + B alpha - B alpha d) ]

    It is used by the analytical tests to check Fine's published examples
    (the agent-based engine itself uses ``turelli_next_generation`` for
    single-strain predictions because Fine's ``alpha`` applies to both sexes,
    while Turelli's ``F`` applies only to female fecundity).
    """
    alpha = relative_fecundity
    beta = relative_survival
    d = maternal_transmission
    w = paternal_affection
    # Proportion of offspring whose mothers are infected, scaled by alpha.
    infected_mother_term = 1.0 - prevalence + prevalence * alpha
    infected_numerator = (
        beta * prevalence * alpha * d * infected_mother_term
    )
    # Uninfected offspring arise from:
    #   (i) uninfected ova x non-affected sperm,
    #  (ii) infected ova/non-infected offspring?  Fine's equation groups the
    #       compatible non-infected products in the two factors below.
    uninfected_ovum_term = (
        infected_mother_term - prevalence * alpha * w
    )
    uninfected_zygote_term = (
        infected_mother_term - prevalence * alpha * d
    )
    denominator = (
        infected_numerator
        + uninfected_ovum_term * uninfected_zygote_term
    )
    if denominator == 0.0:
        return 0.0
    return infected_numerator / denominator


def turelli_mean_fitness(
    prevalence: float,
    relative_fecundity: float,
    maternal_leakage: float,
    incompatible_hatch: float,
) -> float:
    """Return mean fitness W(p) from Turelli (1994) equations (2a)-(2b).

    Parameters
    ----------
    prevalence:
        Adult infection frequency ``p`` (0 <= p <= 1).
    relative_fecundity:
        Relative fecundity ``F`` of infected females.
    maternal_leakage:
        Fraction ``mu`` of uninfected eggs produced by infected females.
    incompatible_hatch:
        Relative hatch rate ``H`` of an incompatible cross
        (uninfected egg x infected sperm).  ``H = 1 - ci_kill_rate``.

    Derivation for one strain (q = 1 - p, Fbar = p F + q, Hbar = p H + q):

        W(p) = Fbar + (Hbar - 1) * (p F mu + q)
             = 1 - p (s_h + s_f) + p^2 s_h (1 - F mu)

    where s_f = 1 - F and s_h = 1 - H.
    """
    s_f = 1.0 - relative_fecundity
    s_h = 1.0 - incompatible_hatch
    return (
        1.0
        - prevalence * (s_h + s_f)
        + prevalence * prevalence * s_h * (1.0 - relative_fecundity * maternal_leakage)
    )


def turelli_next_generation(
    prevalence: float,
    relative_fecundity: float,
    maternal_leakage: float,
    incompatible_hatch: float,
) -> float:
    """Return ``p'`` from Turelli (1994) equation (1) for a single strain.

    ``p' = p F (1 - mu) / W(p)``.  This is the deterministic expectation of
    the agent-based reproduction rules when all strains share these traits.
    """
    if prevalence <= 0.0:
        return 0.0
    mean_fitness = turelli_mean_fitness(
        prevalence,
        relative_fecundity,
        maternal_leakage,
        incompatible_hatch,
    )
    return prevalence * relative_fecundity * (1.0 - maternal_leakage) / mean_fitness


def turelli_equilibria(
    relative_fecundity: float,
    maternal_leakage: float,
    incompatible_hatch: float,
) -> tuple[float | None, float | None]:
    """Return ``(p_unstable, p_stable)`` for Turelli's single-strain model.

    The polymorphic equilibria solve ``W(p) = F(1 - mu)``:

        s_h (1 - F mu) p^2 - (s_h + s_f) p + (1 - F(1 - mu)) = 0

    where ``s_f = 1 - F`` and ``s_h = 1 - H`` (Turelli 1994 Eq. 4; Turelli
    et al. 2022 Eqs. 2-5).  ``p_unstable`` is the invasion threshold and
    ``p_stable`` the stable equilibrium.

    Turelli et al. (2022) explicitly distinguish three cases, all handled
    here:

    * no CI (``s_h = 0``) with ``F(1 - mu) > 1``: the mutualist spreads from
      any positive frequency to ``p_s = (F(1 - mu) - 1) / (F - 1)`` (Eq. 3),
      so ``p_unstable = 0`` and ``p_stable = p_s``;
    * positive-``F``/CI regimes with a single positive stable root (Eq. 2);
    * standard bistable CI regimes with an unstable threshold and a high
      stable equilibrium (Eqs. 4-5).

    Returns ``(None, None)`` when there is no feasible positive equilibrium
    (for example deleterious no-CI strains with ``F(1 - mu) <= 1``).
    """
    s_f = 1.0 - relative_fecundity
    s_h = 1.0 - incompatible_hatch
    growth = relative_fecundity * (1.0 - maternal_leakage)

    # --- No CI: incompatible hatch is 1 (H = 1, s_h = 0) -----------------
    # Turelli et al. (2022) Eq. 3: a mutualist with F(1 - mu) > 1 increases
    # when rare even without CI and has a unique positive stable equilibrium.
    if abs(s_h) < 1e-12:
        if growth > 1.0 + 1e-12 and abs(relative_fecundity - 1.0) > 1e-12:
            p_s = (growth - 1.0) / (relative_fecundity - 1.0)
            if 0.0 < p_s <= 1.0 + 1e-12:
                return (0.0, _clamp(p_s, 0.0, 1.0))
        return (None, None)

    # Quadratic Q(p) = W(p) - F(1 - mu) = a p^2 + b p + c.
    a = s_h * (1.0 - relative_fecundity * maternal_leakage)
    b = -(s_h + s_f)
    c = 1.0 - growth

    roots: list[float] = []
    if abs(a) < 1e-12:
        # Degenerate quadratic (F*mu == 1): one finite root may exist.
        if abs(b) > 1e-12:
            roots = [-c / b]
    else:
        discriminant = b * b - 4.0 * a * c
        if discriminant >= -1e-12:
            sqrt_disc = math.sqrt(max(0.0, discriminant))
            roots = [
                (-b - sqrt_disc) / (2.0 * a),
                (-b + sqrt_disc) / (2.0 * a),
            ]

    # An interior root r is stable when Q'(r) = 2 a r + b > 0: the per-capita
    # change p' - p has the opposite sign to Q, so its derivative at the root
    # is -p Q'(r) / W(r).
    classified: list[tuple[float, int]] = []
    for root in roots:
        if root <= 1e-9 or root > 1.0 + 1e-9:
            continue
        if any(abs(root - existing) < 1e-8 for existing, _ in classified):
            continue
        slope = 2.0 * a * root + b
        state = 1 if slope > 1e-12 else (-1 if slope < -1e-12 else 0)
        classified.append((_clamp(root, 0.0, 1.0), state))
    classified.sort()

    # Near p = 0, p' / p tends to F(1 - mu).  If it is > 1, zero is
    # unstable; if < 1 it is stable (Turelli 1994; Turelli et al. 2022).
    # At exactly 1 with CI (the Caspari-Watson perfect-CI case), zero is
    # unstable because rare infected females gain the CI advantage.
    zero_unstable = growth > 1.0 + 1e-12 or (
        abs(growth - 1.0) <= 1e-12 and s_h > 1e-12
    )

    unstable_roots = [r for r, state in classified if state < 0]
    stable_roots = [r for r, state in classified if state > 0]

    p_unstable: float | None = None
    if unstable_roots:
        p_unstable = min(unstable_roots)
    elif zero_unstable:
        p_unstable = 0.0

    p_stable: float | None = max(stable_roots) if stable_roots else None

    # Preserve the old contract for neutral/no-polymorphism cases.
    if p_stable is None and p_unstable is None:
        return (None, None)
    return (p_unstable, p_stable)


def turelli_regime(
    relative_fecundity: float,
    maternal_leakage: float,
    incompatible_hatch: float,
) -> str:
    """Classify single-strain dynamics as Turelli et al. (2022) do.

    Returns one of ``"eradicated"`` (zero is the only stable state),
    ``"bistable"`` (an unstable threshold precedes a positive stable state),
    ``"mutualist_spread"`` (positive growth from rare without needing to cross
    a threshold) or ``"fixation"`` (the stable state is 1).
    """
    p_unstable, p_stable = turelli_equilibria(
        relative_fecundity, maternal_leakage, incompatible_hatch
    )
    if p_stable is None:
        return "eradicated"
    if p_stable >= 1.0 - 1e-9:
        return "fixation"
    if p_unstable is not None and p_unstable > 1e-9:
        return "bistable"
    return "mutualist_spread"


def _binomial_distribution(n: int, p: float) -> list[float]:
    """Return probabilities ``P(X = j), j = 0..n`` for ``X ~ Binomial(n, p)``."""
    p = _clamp(p, 0.0, 1.0)
    if p <= 0.0:
        return [1.0] + [0.0] * n
    if p >= 1.0:
        return [0.0] * n + [1.0]
    probs = [0.0] * (n + 1)
    # Use the same log-odds recurrence for all n; n is small in the exact
    # finite-N chain (N <= 120) and this avoids overflow from comb(n, j).
    log_p = math.log(p)
    log_q = math.log1p(-p)
    log_n_fact = math.lgamma(n + 1)
    for j in range(n + 1):
        log_prob = (
            log_n_fact
            - math.lgamma(j + 1)
            - math.lgamma(n - j + 1)
            + j * log_p
            + (n - j) * log_q
        )
        probs[j] = math.exp(log_prob)
    total = sum(probs)
    if total > 0.0:
        probs = [value / total for value in probs]
    return probs


def _solve_linear_system(matrix: list[list[float]], rhs: list[float]) -> list[float]:
    """Solve ``matrix @ x = rhs`` by Gaussian elimination with pivoting.

    Small dense system used by the finite-N Wright-Fisher establishment
    helper; kept standard-library-only to match the rest of the project.
    """
    n = len(rhs)
    aug = [row[:] + [rhs[i]] for i, row in enumerate(matrix)]
    for col in range(n):
        pivot = max(range(col, n), key=lambda r: abs(aug[r][col]))
        if abs(aug[pivot][col]) < 1e-15:
            continue
        if pivot != col:
            aug[col], aug[pivot] = aug[pivot], aug[col]
        pivot_value = aug[col][col]
        for j in range(col, n + 1):
            aug[col][j] /= pivot_value
        for row in range(n):
            if row == col:
                continue
            factor = aug[row][col]
            if factor == 0.0:
                continue
            for j in range(col, n + 1):
                aug[row][j] -= factor * aug[col][j]
    return [aug[i][n] for i in range(n)]


def turelli_establishment_probability(
    effective_female_count: int,
    initial_frequency: float,
    relative_fecundity: float,
    maternal_leakage: float,
    incompatible_hatch: float,
    exact_limit: int = 120,
) -> float:
    """Probability a new infection reaches fixation before loss.

    Implements the finite-N stochastic model of Turelli et al. (2022)
    Eqs. 6-7: the deterministic projection ``p*`` from Eq. 1 (our
    ``turelli_next_generation``) is followed by binomial sampling of ``N``
    adult females,

        q_ij = binom(N, j) (p*)^j (1 - p*)^(N - j).

    For ``N <= exact_limit`` the absorbing Markov chain with states 0..N is
    solved exactly (0 = loss, N = fixation).  For larger N a Wright-Fisher
    diffusion approximation with drift ``M(p) = p' - p`` and variance
    ``V(p) = p(1 - p) / N`` is integrated numerically.  ``initial_frequency``
    is the starting fraction of infected females.
    """
    if effective_female_count < 1:
        raise ValueError("effective_female_count must be at least 1.")
    if not (0.0 <= initial_frequency <= 1.0):
        raise ValueError("initial_frequency must be between 0 and 1.")
    if initial_frequency <= 0.0:
        return 0.0
    if initial_frequency >= 1.0:
        return 1.0
    if effective_female_count == 1:
        # The single female is either infected (fixation) or not.
        return 1.0 if initial_frequency >= 0.5 else 0.0

    n = effective_female_count
    if n <= exact_limit:
        size = n - 1
        matrix = [[0.0] * size for _ in range(size)]
        rhs = [0.0] * size
        for i in range(1, n):
            p_next = turelli_next_generation(
                i / n,
                relative_fecundity,
                maternal_leakage,
                incompatible_hatch,
            )
            p_next = _clamp(p_next, 0.0, 1.0)
            probs = _binomial_distribution(n, p_next)
            row = matrix[i - 1]
            row[i - 1] = 1.0
            for j in range(1, n):
                row[j - 1] -= probs[j]
            rhs[i - 1] = probs[n]
        solution = _solve_linear_system(matrix, rhs)
        start = int(round(initial_frequency * n))
        if start <= 0:
            return 0.0
        if start >= n:
            return 1.0
        return _clamp(solution[start - 1], 0.0, 1.0)

    # Diffusion approximation for large N: integrate the scale function
    # u(p) = int_0^p exp(-phi(q)) dq / int_0^1 exp(-phi(q)) dq with
    # phi'(p) = 2 M(p) / V(p) = 2 N (p' - p) / (p (1 - p)).
    grid_points = 400
    grid = [(k + 0.5) / grid_points for k in range(grid_points)]
    log_weights: list[float] = []
    phi = 0.0
    previous_p: float | None = None
    for p in grid:
        drift = turelli_next_generation(
            p, relative_fecundity, maternal_leakage, incompatible_hatch
        ) - p
        variance = p * (1.0 - p) / n
        derivative = (2.0 * drift / variance) if variance > 0.0 else 0.0
        if previous_p is not None:
            mid_p = 0.5 * (previous_p + p)
            mid_drift = turelli_next_generation(
                mid_p, relative_fecundity, maternal_leakage, incompatible_hatch
            ) - mid_p
            mid_var = mid_p * (1.0 - mid_p) / n
            mid_derivative = (2.0 * mid_drift / mid_var) if mid_var > 0.0 else 0.0
            phi += mid_derivative * (p - previous_p)
        log_weights.append(-phi)
        previous_p = p
    max_log = max(log_weights)
    weights = [math.exp(value - max_log) for value in log_weights]
    total = sum(weights)
    if total <= 0.0:
        return _clamp(initial_frequency, 0.0, 1.0)
    # Integrate up to initial_frequency using grid midpoints.
    below = sum(w for p, w in zip(grid, weights) if p <= initial_frequency)
    # Linearly interpolate if initial_frequency falls between grid midpoints.
    index = min(grid_points - 1, max(0, int(initial_frequency * grid_points)))
    fraction = initial_frequency * grid_points - index - 0.5
    if 0.0 < fraction < 1.0:
        below += weights[index] * fraction
    return _clamp(below / total, 0.0, 1.0)


def rankin_ta_invades(
    relatedness: float,
    cost: float,
    benefit: float,
    segregation_loss: float,
) -> bool:
    """Rankin et al. (2012) inequality (2.3): ``r > c / (a s)``.

    ``benefit`` is Rankin's intracellular growth/replication advantage ``a``,
    ``segregation_loss`` is ``s`` (raised to about 0.5 by co-infection),
    ``cost`` is the addiction-complex cost ``c`` and ``relatedness`` is the
    local replacement probability ``r``.  The same relatedness logic underlies
    CI: spatial structure lets toxin producers benefit from killing
    incompatible neighbours (Rankin et al. 2012, Discussion).
    """
    denominator = benefit * segregation_loss
    if denominator <= 0.0:
        return False
    return relatedness > cost / denominator


def rankin_host_resistance_invades(
    relatedness: float,
    benefit: float,
    segregation_loss: float,
    resistance_cost: float,
) -> bool:
    """Rankin et al. (2012) inequality (2.7): ``a s (1 - r) > y_c``."""
    return (
        benefit * segregation_loss * (1.0 - relatedness) > resistance_cost
    )


def rankin_antitoxin_first_invades(
    antitoxin_benefit: float,
    antitoxin_cost: float,
) -> bool:
    """Rankin et al. (2012): the antitoxin-first route needs ``z > y``."""
    return antitoxin_benefit > antitoxin_cost


def rankin_rock_paper_scissors_condition(
    relatedness: float,
    ta_cost: float,
    benefit: float,
    segregation_loss: float,
    resistance_cost: float,
) -> bool:
    """Rankin et al. (2012): ``a s - y_c > a s r > c`` enables cycling."""
    as_value = benefit * segregation_loss
    return (
        as_value - resistance_cost > as_value * relatedness
        and as_value * relatedness > ta_cost
    )
