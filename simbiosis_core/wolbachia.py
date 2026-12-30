"""Heritable *Wolbachia* strain model, effects and repertoire evolution."""

from __future__ import annotations

from . import helpers
from .cif import CifModule
from .constants import (
    DEFAULT_BINDING_AFFINITY,
    HYPOMORPH_ACTIVITY_FACTOR,
    MAX_DENSITY,
    MAX_MODULE_COPIES,
    MAX_MODULES,
)
from .helpers import (
    _bit_match_fraction,
    _clamp,
    _environment_temperature,
    _randbit,
    _trait_mutation,
)
from .lineage import _next_strain_id, _note_strain_id
from .options import (
    _CORE_MUTABLE_TRAITS,
    _SIMULATION_MUTABLE_TRAITS,
    _parse_cif_type_list,
    _parse_module_activities,
)


# ---------------------------------------------------------------------------
# Wolbachia
# ---------------------------------------------------------------------------


class Wolbachia:
    """One heritable *Wolbachia* strain carried by a mosquito.

    The quantitative traits map directly onto the parameters used by Fine
    (1978) and Turelli (1994):

    ``relative_fecundity`` (F / alpha)
        Multiplier on an infected female's egg count relative to an
        uninfected female with the same host quality.  Turelli assumes
        ``F <= 1`` (a fecundity cost), though beneficial values are allowed.

    ``maternal_transmission_rate`` (d)
        Probability that an egg produced by an infected female inherits the
        bacterium.  Turelli writes ``mu = 1 - d`` for the fraction of
        uninfected "leaked" eggs.

    ``relative_survival`` (beta)
        Relative cumulative adult survival of infected versus uninfected
        insects (Fine's beta).  A value of 1 means no survival difference.

    ``ci_kill_rate`` (w / s_h)
        CI induction strength: the fraction of hatch reduction when sperm
        from this strain fertilises an egg with no matching rescue.  The
        incompatible hatch rate used by Turelli is ``H = 1 - ci_kill_rate``.

    ``ci_rescue_rate`` (r)
        Probability that a compatible infected female rescues sperm from an
        infected male.  For a clonal pair with ``r = 1`` the hatch rate is
        exactly 1 (Turelli's ``H_ii = 1``).

    ``modules`` (``toxin`` / ``antitoxin`` / ``additional_pairs`` views)
        The strain's CI repertoire: a list of :class:`CifModule` tandems
        (``--toxin-pairs`` of them, up to seven: background/notes/
        2026_01_20.md; Martinez et al. 2020, "Life and Death of Selfish
        Genes", MBE 38:2-15 found up to seven syntenic cifA-cifB pairs;
        Beckmann et al. 2023).  ``toxin``, ``antitoxin``,
        ``toxin_state`` and ``antitoxin_state`` are properties that view the
        *primary* (first) module so single-pair code and tests keep working;
        ``additional_pairs`` views the remaining modules as ``(toxin,
        antitoxin)`` tuples.  Each antitoxin starts cognate with its own toxin
        so clonal strains are self-compatible; the fraction of matching bits
        gives Turelli's (1994) partial compatibility score.  Module length is
        ``--lock-key-bits`` (default 4).

    ``binding_affinity``
        Efficiency of toxin-antitoxin binding/rescue (default 1.0 preserves
        the previous linear bit-match behavior; background/notes/2024-08-08.md
        asks for binding quality to be a mutable parameter).  It multiplies
        ``ci_rescue_rate`` when a female rescues a male toxin and is mutated by
        ``--mutation-rate`` during simulation births.

    ``toxin_state`` / ``antitoxin_state``
        Explicit locus states: ``"functional"``, ``"degraded"`` or
        ``"absent"``.  Setting them on the strain applies them to every
        module (initial configuration); afterwards each module changes state
        independently through CI loss and conditional antitoxin loss.

    ``density`` / ``autophagy_sensitivity``
        Relative intracellular density and sensitivity to host autophagy
        (Turelli 1994: CI severity correlates with density and lower density
        can raise fecundity; "Intracellular Density of Wolbachia Is Mediated
        by Host Autophagy and ... cifB", 2021).

    ``toxin_localization`` / ``toxin_enzymatic_activity``
        Efficiency multipliers for the toxin's nuclear-localisation/secretion
        signals and enzymatic activity; localisation mutates fastest and
        enzymatic activity slowest (Beckmann et al. 2023).

    ``biotin_provisioning`` / ``metabolic_cost``
        Nutritional mutualism traits (Driscoll et al. 2020: wCfeT carries a
        BOOM biotin operon).  Provisioning raises effective fecundity most in
        resource-poor cells; metabolic cost lowers it.

    ``ovarian_tropism`` / ``somatic_tropism``
        Tissue tropism: ovarian tropism scales maternal transmission, while
        somatic tropism scales CI induction and horizontal transmission
        (Driscoll et al. 2020 contrast ovarian wCfeT with somatic wCfeJ).

    ``ta_phase`` / ``ta_origin_hypothesis``
        Origin-stage state for Rankin et al.'s (2012) two routes to a TA
        system.  ``ta_phase`` is ``"complex"`` for ordinary strains,
        ``"toxin-only"`` for a toxin-first founder before it recruits an
        antitoxin, or ``"antitoxin-only"`` for an antitoxin-first founder
        before it recruits a toxin.  A solo gene has its direct environmental
        effect and cost, but CI and orphan-toxin self-harm are inactive until
        the cognate partner is recruited.  ``ta_origin_hypothesis`` records
        which route the lineage belongs to for JSON diagnostics.

    ``strain_id`` / ``parent_strain_id``
        Stable lineage identifiers used by the per-strain JSON diagnostics.
    """

    __slots__ = (
        "modules",
        "_modules_owned",
        "binding_affinity",
        "relative_fecundity",
        "maternal_transmission_rate",
        "relative_survival",
        "ci_kill_rate",
        "ci_rescue_rate",
        "biotin_provisioning",
        "metabolic_cost",
        "ovarian_tropism",
        "somatic_tropism",
        "density",
        "autophagy_sensitivity",
        "toxin_localization",
        "toxin_enzymatic_activity",
        "ta_phase",
        "ta_origin_hypothesis",
        "strain_id",
        "parent_strain_id",
    )

    # Defaults for strains built through the internal ``__new__`` clone path
    # or by test helpers that predate the real-world trait extensions.
    _DEFAULTS = {
        "_modules_owned": True,
        "biotin_provisioning": 0.0,
        "metabolic_cost": 0.0,
        "ovarian_tropism": 1.0,
        "somatic_tropism": 1.0,
        "binding_affinity": DEFAULT_BINDING_AFFINITY,
        "density": 1.0,
        "autophagy_sensitivity": 1.0,
        "toxin_localization": 1.0,
        "toxin_enzymatic_activity": 1.0,
        "ta_phase": "complex",
        "ta_origin_hypothesis": "none",
        "strain_id": 0,
        "parent_strain_id": None,
    }

    def __getattr__(self, name: str):
        defaults = Wolbachia._DEFAULTS
        if name in defaults:
            return defaults[name]
        raise AttributeError(f"Wolbachia has no attribute {name!r}")

    # --- Primary-module views (single-pair compatibility) -----------------
    def _primary(self) -> CifModule:
        """Return the first module, creating an empty one for bare strains."""
        try:
            return self.modules[0]
        except AttributeError:
            self.modules = [CifModule()]
            self._modules_owned = True
            return self.modules[0]

    def _ensure_own_modules(self) -> None:
        """Copy shared modules before an in-place mutation (copy-on-write)."""
        if not getattr(self, "_modules_owned", True):
            self.modules = [module.copy() for module in self.modules]
            self._modules_owned = True

    @property
    def toxin(self) -> list[int]:
        return self._primary().toxin

    @toxin.setter
    def toxin(self, value: list[int]) -> None:
        self._ensure_own_modules()
        self._primary().toxin = value

    @property
    def antitoxin(self) -> list[int]:
        return self._primary().antitoxin

    @antitoxin.setter
    def antitoxin(self, value: list[int]) -> None:
        self._ensure_own_modules()
        self._primary().antitoxin = value

    @property
    def toxin_state(self) -> str:
        return self._primary().toxin_state

    @toxin_state.setter
    def toxin_state(self, value: str) -> None:
        self._ensure_own_modules()
        self._primary()
        for module in self.modules:
            module.toxin_state = value

    @property
    def antitoxin_state(self) -> str:
        return self._primary().antitoxin_state

    @antitoxin_state.setter
    def antitoxin_state(self, value: str) -> None:
        self._ensure_own_modules()
        self._primary()
        for module in self.modules:
            module.antitoxin_state = value

    @property
    def additional_pairs(self) -> list[tuple[list[int], list[int]]]:
        self._primary()
        return [(m.toxin, m.antitoxin) for m in self.modules[1:]]

    @additional_pairs.setter
    def additional_pairs(self, pairs) -> None:
        self._ensure_own_modules()
        primary = self._primary()
        self.modules = [primary] + [
            CifModule(list(toxin), list(antitoxin)) for toxin, antitoxin in pairs
        ]
        self._modules_owned = True

    def __init__(self, params: "ExperimentParams") -> None:
        # Stable lineage id; the counter is reset per experiment.
        self.strain_id = _next_strain_id()
        self.parent_strain_id = None

        # --- Lock-and-key repertoire --------------------------------------
        # Draw a random toxin specificity vector per module and make each
        # module's antitoxin a copy of its toxin.  This guarantees
        # self-compatibility (H_ii = 1); two different strains get a
        # fractional compatibility equal to the proportion of matching
        # specificity bits.  The default four-bit single module consumes
        # exactly the same RNG calls as the single-pair model.
        bits = max(1, int(params.lock_key_bits))
        pair_count = max(
            1, int(params.toxin_pairs)
        )
        # The last ``cin_modules`` tandems are monomorphic cin-like modules;
        # the rest are amplified, polymorphic cid-like modules (wPip, 2024).
        cin_count = min(pair_count, int(params.cin_modules))
        initial_copies = max(1, int(params.module_copies))
        toxin_state = params.toxin_state
        antitoxin_state = params.antitoxin_state
        # Optional per-module cif Types I-V; unspecified modules default to
        # Type I (cid) or Type IV (cin), matching the cid/cin Type I vs II-IV
        # split of Martinez et al. (2020).
        explicit_types = _parse_cif_type_list(params.module_types)
        explicit_activities = _parse_module_activities(
            params.module_activities
        )
        self.modules = []
        for index in range(pair_count):
            toxin = [_randbit() for _ in range(bits)]
            is_cin = index >= pair_count - cin_count
            cif_type = (
                explicit_types[index]
                if index < len(explicit_types)
                else ("IV" if is_cin else "I")
            )
            activity = (
                explicit_activities[index]
                if index < len(explicit_activities)
                else 1.0
            )
            self.modules.append(
                CifModule(
                    toxin,
                    toxin.copy(),
                    toxin_state,
                    antitoxin_state,
                    1 if is_cin else initial_copies,
                    "cin" if is_cin else "cid",
                    cif_type,
                    activity,
                )
            )
        self._modules_owned = True
        self.binding_affinity = float(
            params.binding_affinity
        )
        self.density = float(params.wolbachia_density)
        self.autophagy_sensitivity = float(params.autophagy_sensitivity)
        self.toxin_localization = float(params.toxin_localization)
        self.toxin_enzymatic_activity = float(params.toxin_enzymatic_activity)

        # --- Quantitative traits from the experiment preset/options ------
        # All strains created in one experiment start with the same parameter
        # values, which makes the initial condition a direct test of the
        # deterministic Fine/Turelli parameters.  Mutation can create
        # variation later when explicitly enabled.
        self.relative_fecundity = params.relative_fecundity
        self.maternal_transmission_rate = params.maternal_transmission_rate
        self.relative_survival = params.relative_survival
        self.ci_kill_rate = params.ci_kill_rate
        self.ci_rescue_rate = params.ci_rescue_rate
        self.biotin_provisioning = params.biotin_provisioning
        self.metabolic_cost = params.metabolic_cost
        self.ovarian_tropism = params.ovarian_tropism
        self.somatic_tropism = params.somatic_tropism

        # Origin-stage setup for the Rankin et al. (2012) comparison.  This
        # runs only when the caller explicitly selected a solo hypothesis;
        # ordinary presets ask for "none" and therefore keep a complete pair.
        hypothesis = params.ta_origin_hypothesis
        self.ta_origin_hypothesis = hypothesis
        self.ta_phase = "complex"
        if hypothesis == "toxin-first":
            self.toxin_state = "functional"
            self.antitoxin_state = "absent"
            self.ta_phase = "toxin-only"
        elif hypothesis == "antitoxin-first":
            self.toxin_state = "absent"
            self.antitoxin_state = "functional"
            self.ta_phase = "antitoxin-only"

    def ci_is_active(self) -> bool:
        """Whether this lineage has a complete TA system that can act as CI.

        Solo-origin strains deliberately have no CI yet: a toxin still awaiting
        its antitoxin is a pre-addiction environmental gene, not a sterilising
        CifB.  Once the partner is recruited the phase becomes ``"complex"``
        and all existing CI rules apply.
        """
        return getattr(self, "ta_phase", "complex") == "complex"

    def match_lock_and_key(self, other: "Wolbachia") -> float:
        """Fraction of this strain's primary toxin matching ``other``'s antitoxin.

        The caller invokes this on the *male* strain with the *female* strain
        as ``other``.  The result is 1.0 for a clonal pair, 0.0 for completely
        different specificities or non-functional loci, and intermediate for
        partially matching strains.  That value feeds Turelli's (1994)
        ``H_ij``.  Multi-module CI uses the same bit-matching helper below.
        """
        if getattr(self, "toxin_state", "functional") != "functional":
            return 0.0
        if getattr(other, "antitoxin_state", "functional") != "functional":
            return 0.0
        return _bit_match_fraction(self.toxin, other.antitoxin)

    def module_count(self) -> int:
        """Number of toxin-antitoxin tandems carried by this strain."""
        self._primary()
        return len(self.modules)

    def total_copies(self) -> int:
        """Total toxin-antitoxin copy number across the repertoire."""
        self._primary()
        return sum(module.copies for module in self.modules)

    def has_functional_toxin(self) -> bool:
        self._primary()
        return any(m.toxin_state == "functional" for m in self.modules)

    def has_functional_antitoxin(self) -> bool:
        self._primary()
        return any(m.antitoxin_state == "functional" for m in self.modules)

    def best_self_rescue(self, toxin: list[int]) -> float:
        """Best bit-match between ``toxin`` and this strain's own antitoxins."""
        return max(
            (
                _bit_match_fraction(toxin, m.antitoxin)
                for m in self.modules
                if m.antitoxin_state == "functional"
            ),
            default=0.0,
        )

    def orphan_toxin_load(self, ci_model: str = "ta") -> float:
        """Sum over active toxins of how poorly the strain rescues itself.

        "Losing cifA without losing cifB would lead to self-incompatibility ...
        cidB without a cidA can be toxic for the host" ("Intra-lineage
        microevolution of Wolbachia ...", 2024, Discussion).  Each active
        toxin contributes ``1 - best self-rescue`` (0 for a cognate pair, up to
        1 when no antitoxin matches), so recombinant toxins or lost antitoxins
        are penalised through ``--orphan-toxin-cost``.  In the 2x1 model a
        toxin is inert without its own cifA, so it can never be an orphan
        (Beckmann et al. 2023).
        """
        if ci_model == "2x1":
            return 0.0
        # A toxin-first gene predates the CI system and therefore cannot be
        # a self-incompatible "orphan" yet (Rankin et al. 2012: its toxicity
        # is the direct environmental side effect before partner recruitment).
        if getattr(self, "ta_phase", "complex") == "toxin-only":
            return 0.0
        self._primary()
        return sum(
            1.0 - self.best_self_rescue(module.toxin)
            for module in self.modules
            if module.toxin_state == "functional"
        )

    def antitoxin_loss_allowed(self, module: CifModule) -> bool:
        """Whether ``module``'s antitoxin may be lost without self-incompatibility.

        The 2024 Discussion argues toxins degrade first because that is
        neutral in maternally transmitted Wolbachia, and an antitoxin can only
        be lost "once cifB has lost its function as well"; the observed
        rapid loss of a cidA variant was tolerated because the repertoire
        still rescued the strain's own cidB.  So loss is allowed when the
        module's toxin is inert, or when another functional antitoxin in the
        repertoire still matches the toxin completely.  An antitoxin that is
        still the best rescue for another functional toxin in the strain cannot
        be lost either (Martinez et al. 2020: cifA loss is counterselected
        while a cognate cifB remains functional).
        """
        if module.antitoxin_state != "functional":
            return False
        if module.toxin_state == "functional" and not any(
            other is not module
            and other.antitoxin_state == "functional"
            and _bit_match_fraction(module.toxin, other.antitoxin) >= 1.0
            for other in self.modules
        ):
            return False
        remaining = [
            other
            for other in self.modules
            if other is not module and other.antitoxin_state == "functional"
        ]
        for other in self.modules:
            if other is module or other.toxin_state != "functional":
                continue
            before = _bit_match_fraction(other.toxin, module.antitoxin)
            after = max(
                (
                    _bit_match_fraction(other.toxin, candidate.antitoxin)
                    for candidate in remaining
                ),
                default=0.0,
            )
            if after < before:
                return False
        return True

    def tissue_density(self, sex: int, params: "ExperimentParams") -> float:
        """Relative intracellular density in the male hub or female germline.

        Host autophagy represses *w*Mel in the male gonadal hub, CifB
        counteracts that repression by deubiquitination, and in the female
        germline autophagy instead *raises* density; the effect is also
        strain-dependent (wMelCS is insensitive in the hub) ("Intracellular
        Density of Wolbachia Is Mediated by Host Autophagy and the Bacterial
        Cytoplasmic Incompatibility Gene cifB ...", 2021).  With the neutral
        defaults (effects 0, autophagy 1) the factor is exactly 1.
        """
        sensitivity = self.autophagy_sensitivity
        autophagy = params.host_autophagy
        if sex == 1:
            evasion = params.cifb_autophagy_evasion if self.has_functional_toxin() else 0.0
            exponent = -params.autophagy_male_effect * sensitivity * (1.0 - evasion)
        else:
            exponent = params.autophagy_female_effect * sensitivity
        return _clamp(self.density * autophagy**exponent, 0.0, 2.0 * MAX_DENSITY)

    def effective_transmission(self, params: "ExperimentParams") -> float:
        """Maternal transmission probability after tissue tropism and density.

        Ovarian tropism (Driscoll et al. 2020: ovarian wCfeT vs somatic
        wCfeJ) scales the baseline Fine/Turelli transmission ``d``.  Leakage
        ``mu = 1 - d`` shrinks as female-germline density rises (and grows as
        it falls), so low-density strains transmit less faithfully (Turelli
        1994; "Intracellular Density of Wolbachia ...", 2021).  At density 1
        this is the original value.
        """
        d = (
            getattr(self, "maternal_transmission_rate", 1.0)
            * getattr(self, "ovarian_tropism", 1.0)
        )
        density = self.tissue_density(0, params)
        if density == 1.0:
            return _clamp(d, 0.0, 1.0)
        return _clamp(1.0 - (1.0 - d) / max(density, 1e-9), 0.0, 1.0)

    def effective_relative_fecundity(
        self,
        cell: "MapCell",
        params: "ExperimentParams",
        fitness_factor: float = 1.0,
    ) -> float:
        """Condition-dependent relative fecundity ``F`` for one brood.

        Turelli et al. (2022) treat F as a context-dependent fitness effect
        that can fluctuate through time; Driscoll et al. (2020) show wCfeT's
        BOOM operon can provision biotin.  Resource-poor cells (low
        ``nitrogen_in_environment`` and ``amino_acids_to_analogues_ratio``)
        therefore receive the largest provisioning benefit.  The daily
        ``fitness_factor`` is the shared lognormal/seasonal fluctuation drawn
        by the engine from ``--fitness-cv`` and ``--seasonal-amplitude``.

        Additional terms (all neutral at their defaults):

        * the whole deviation from F = 1 scales with female-germline density,
          so lower density means a smaller fecundity cost (Turelli 1994:
          "reduced parasite density may result in higher relative fecundity");
        * Rankin et al. (2012) toxin-first / antitoxin-first context
          dependence: a functional toxin helps in amino-acid-rich cells and
          hurts where toxic analogues dominate, while a functional antitoxin
          gives a direct benefit where analogues dominate (the model's
          ``amino_acids_to_analogues_ratio`` cell field);
        * orphan toxins (active toxin with no matching own antitoxin) cost
          fecundity (2024 Discussion).
        """
        resource = _clamp(
            0.5
            * (
                cell.nitrogen_in_environment
                + cell.amino_acids_to_analogues_ratio
            ),
            0.0,
            1.0,
        )
        deviation = getattr(self, "relative_fecundity", 1.0) - 1.0
        deviation -= getattr(self, "metabolic_cost", 0.0)
        deviation += getattr(self, "biotin_provisioning", 0.0) * (1.0 - resource)
        ratio = cell.amino_acids_to_analogues_ratio
        if self.has_functional_toxin():
            deviation += params.toxin_environment_effect * (2.0 * ratio - 1.0)
        if self.has_functional_antitoxin():
            deviation += params.antitoxin_environment_benefit * (1.0 - ratio)
        # Optional CI-strength cost for targeted evolution experiments.  The
        # default is zero, so historical runs are numerically unchanged.
        strength_cost = float(getattr(params, "ci_strength_cost", 0.0))
        if strength_cost > 0.0:
            deviation -= strength_cost * self.intrinsic_ci_strength(params)
        base = 1.0 + deviation * self.tissue_density(0, params)
        orphan = self.orphan_toxin_load(params.ci_model) * params.orphan_toxin_cost
        base *= max(0.0, 1.0 - orphan)
        return max(0.0, base * fitness_factor)

    def effective_ci_kill_rate(
        self,
        male: "Insect | None",
        day: int,
        cell: "MapCell",
        params: "ExperimentParams",
    ) -> float:
        """Context-dependent CI kill rate ``s_h`` expressed by a male.

        Combines somatic tropism, age-dependent decay and optional temperature
        sensitivity; Turelli et al. (2022) note that CI intensity varies with
        host/Wolbachia genotype, temperature and male age.  It also scales
        with male-hub density (Turelli 1994: severity correlates with
        intrahost density; 2021 autophagy paper) and with the toxin's
        localisation and enzymatic efficiency (Beckmann et al. 2021, PNAS
        118:e2113271118; Beckmann et al. 2023).  Per-module catalytic
        `activity` (hypomorphs) is applied on top of this strain-level rate in
        ``Insect.reproduce``; defaults leave the Fine/Turelli presets
        unchanged.
        """
        if not self.ci_is_active():
            return 0.0
        kill = _clamp(getattr(self, "ci_kill_rate", 0.0), 0.0, 1.0)
        kill *= _clamp(getattr(self, "somatic_tropism", 1.0), 0.0, 1.0)
        kill *= self.toxin_localization * self.toxin_enzymatic_activity
        kill *= self.tissue_density(1, params)
        decay = params.ci_age_decay_rate
        if decay > 0.0 and male is not None:
            age_days = max(0, getattr(male, "age", 0) - 14)
            kill *= max(0.0, 1.0 - decay * age_days)
        sensitivity = params.ci_temperature_sensitivity
        if sensitivity > 0.0:
            temperature = _environment_temperature(cell, day, params)
            kill *= _clamp(
                1.0 + sensitivity * (temperature - 25.0) / 10.0, 0.0, 1.0
            )
        return _clamp(kill, 0.0, 1.0)

    def intrinsic_ci_strength(self, params: "ExperimentParams") -> float:
        """Context-free realized CI strength of this strain's module repertoire.

        Mirrors the module kill calculation in ``Insect.reproduce`` (including
        per-module hypomorph activity, copy-number saturation and 2x1 gating)
        while omitting male-age and temperature/cell context.  Used for trend
        diagnostics so hypomorphic weakening is visible (Beckmann et al.
        2021, PNAS 118:e2113271118).
        """
        if not self.ci_is_active():
            return 0.0
        kill = _clamp(getattr(self, "ci_kill_rate", 0.0), 0.0, 1.0)
        kill *= _clamp(getattr(self, "somatic_tropism", 1.0), 0.0, 1.0)
        kill *= self.toxin_localization * self.toxin_enzymatic_activity
        kill *= self.tissue_density(1, params)
        survival = 1.0
        for module in self.modules:
            if module.toxin_state != "functional":
                continue
            if (
                params.ci_model == "2x1"
                and module.antitoxin_state != "functional"
            ):
                continue
            effective_kill = _clamp(
                kill * _clamp(module.activity, 0.0, 1.0), 0.0, 1.0
            )
            if effective_kill <= 0.0:
                continue
            module_kill = 1.0 - (1.0 - effective_kill) ** module.copies
            survival *= 1.0 - module_kill
        return _clamp(1.0 - survival, 0.0, 1.0)

    def binary_fission(
        self,
        mutation_rate: float = 0.0,
        ci_loss_rate: float = 0.0,
        experiment: "Experiment | None" = None,
        params: "ExperimentParams | None" = None,
        day: int | None = None,
    ) -> "Wolbachia":
        """Return a clonal daughter strain, optionally mutated or rearranged.

        ``mutation_rate`` is the per-trait per-birth mutation probability.
        ``ci_loss_rate`` is a per-locus, per-birth probability that each
        functional toxin (cifB-like) gene degrades to a non-CI state; when a
        strain has several functional toxin modules each locus gets an
        independent draw, matching the similar per-site loss-of-function
        rates reported by Martinez et al. (2020, "Life and Death of Selfish
        Genes", MBE 38:2-15), while a single-module strain still consumes one
        RNG draw and keeps the previous seeded behaviour.  Degradation leaves
        the antitoxin (rescue) side intact, so a non-CI descendant can still
        rescue (Turelli et al. 2022; Driscoll et al. 2020).  When ``params``
        is given its repertoire rates also apply (all default to 0 and then
        consume no RNG):

        * ``antitoxin_loss_rate`` - lose a cidA-like antitoxin, only when the
          toxin is inert or another antitoxin still rescues the strain;
        * ``hypomorph_rate`` - per-locus probability that a functional toxin
          module acquires a single catalytic hypomorph mutation reducing its
          activity by ~2.4-fold (Beckmann et al. 2021, PNAS 118:e2113271118);
        * ``pseudogene_excision_rate`` - excise one degraded module, modelling
          the rapid elimination of pseudogenes via prophage excision or
          lineage extinction inferred by Martinez et al. (2020);
        * ``cif_recombination_rate`` - recombine two cid modules of the same
          cif Type (I-V), producing a chimeric toxin or antitoxin interface;
        * ``module_duplication_rate`` / ``module_deletion_rate`` - amplify or
          lose a tandem or a copy of it;
        * ``ta_recruit_rate`` - complete a solo-origin lineage by recruiting
          the missing cognate partner (Rankin et al. 2012).

        The repertoire processes follow Martinez et al. (2020) and
        "Intra-lineage microevolution of Wolbachia leads to the emergence of
        new cytoplasmic incompatibility patterns" (2024), where CI evolved in
        < 4 years through cidA loss and recombination; copy number variation
        and amplification follow the 2023 "Nanopore sequencing ... multicopy
        gene family reconstruction" abstract.  When a lineage changes it gets
        a new ``strain_id`` and records its parent for the JSON diagnostics.
        Existing calls with only ``mutation_rate`` keep the original RNG
        sequence so seeded single-strain runs stay comparable.
        """
        clone = self._clone_for_fission(copy_on_write=experiment is not None)
        antitoxin_loss_rate = params.antitoxin_loss_rate if params else 0.0
        hypomorph_rate = params.hypomorph_rate if params else 0.0
        excision_rate = params.pseudogene_excision_rate if params else 0.0
        recombination_rate = params.cif_recombination_rate if params else 0.0
        duplication_rate = params.module_duplication_rate if params else 0.0
        deletion_rate = params.module_deletion_rate if params else 0.0
        recruit_rate = (
            params.ta_recruit_rate
            if params is not None
            and clone.ta_phase in ("toxin-only", "antitoxin-only")
            else 0.0
        )

        # Fast path: fully clonal birth, avoids consuming RNG calls in the
        # default deterministic Fine/Turelli runs.  A completed or legacy
        # strain also skips recruitment so setting the option for a study
        # cannot perturb unrelated lineages.
        if (
            mutation_rate <= 0.0
            and ci_loss_rate <= 0.0
            and antitoxin_loss_rate <= 0.0
            and hypomorph_rate <= 0.0
            and excision_rate <= 0.0
            and recombination_rate <= 0.0
            and duplication_rate <= 0.0
            and deletion_rate <= 0.0
            and recruit_rate <= 0.0
        ):
            return clone

        events: list[str] = []
        if mutation_rate > 0.0:
            self._mutate_clone(clone, mutation_rate, experiment, events)
        if ci_loss_rate > 0.0:
            self._apply_ci_loss(clone, ci_loss_rate, experiment, events)
        if hypomorph_rate > 0.0:
            self._apply_hypomorphs(clone, hypomorph_rate, events)
        if (
            antitoxin_loss_rate > 0.0
            or recombination_rate > 0.0
            or duplication_rate > 0.0
            or deletion_rate > 0.0
            or excision_rate > 0.0
        ):
            self._apply_repertoire_changes(
                clone,
                antitoxin_loss_rate,
                recombination_rate,
                duplication_rate,
                deletion_rate,
                excision_rate,
                experiment,
                events,
            )
        recruited_event = (
            self._apply_recruitment(clone, recruit_rate, events)
            if recruit_rate > 0.0
            else None
        )
        if events or recruited_event is not None:
            self._record_fission_lineage(
                clone, events, recruited_event, experiment, day
            )
        return clone

    def _clone_for_fission(
        self, copy_on_write: bool = False
    ) -> "Wolbachia":
        """Copy heritable traits, optionally sharing modules copy-on-write."""
        clone = Wolbachia.__new__(Wolbachia)
        if copy_on_write:
            clone.modules = self.modules
            clone._modules_owned = False
            if getattr(self, "_modules_owned", True):
                self._modules_owned = False
        else:
            clone.modules = [module.copy() for module in self.modules]
            clone._modules_owned = True
        clone.binding_affinity = self.binding_affinity
        clone.relative_fecundity = self.relative_fecundity
        clone.maternal_transmission_rate = self.maternal_transmission_rate
        clone.relative_survival = self.relative_survival
        clone.ci_kill_rate = self.ci_kill_rate
        clone.ci_rescue_rate = self.ci_rescue_rate
        clone.biotin_provisioning = self.biotin_provisioning
        clone.metabolic_cost = self.metabolic_cost
        clone.ovarian_tropism = self.ovarian_tropism
        clone.somatic_tropism = self.somatic_tropism
        clone.density = self.density
        clone.autophagy_sensitivity = self.autophagy_sensitivity
        clone.toxin_localization = self.toxin_localization
        clone.toxin_enzymatic_activity = self.toxin_enzymatic_activity
        clone.ta_phase = self.ta_phase
        clone.ta_origin_hypothesis = self.ta_origin_hypothesis
        clone.strain_id = self.strain_id
        clone.parent_strain_id = self.parent_strain_id
        return clone

    def _mutate_clone(
        self,
        clone: "Wolbachia",
        mutation_rate: float,
        experiment: "Experiment | None",
        events: list[str],
    ) -> None:
        """Apply specificity and quantitative-trait mutation in RNG order."""
        if mutation_rate <= 0.0:
            return
        # Polymorphic (cid-like) modules; cin-like modules are monomorphic and
        # never mutate, recombine or amplify (wPip, 2024).
        cid_modules = [m for m in clone.modules if m.family != "cin"]

        # 1. Specificity module: flip one shared bit so the module stays
        #    cognate with itself but changes its compatibility score with
        #    other strains.  Single-module strains keep the historical RNG
        #    order exactly.  Mutating one copy of an amplified tandem splits
        #    it into a diverging variant, so repertoires expand by
        #    amplification followed by diversification (2024).
        if helpers._rand() < mutation_rate and cid_modules:
            clone._ensure_own_modules()
            cid_modules = [m for m in clone.modules if m.family != "cin"]
            if len(cid_modules) > 1:
                module = cid_modules[int(helpers._rand() * len(cid_modules))]
            else:
                module = cid_modules[0]
            if module.copies > 1 and len(clone.modules) < MAX_MODULES:
                module.copies -= 1
                module = module.copy()
                module.copies = 1
                clone.modules.append(module)
            bit_index = int(helpers._rand() * len(module.toxin))
            module.toxin[bit_index] ^= 1
            module.antitoxin[bit_index] ^= 1
            events.append("mutation")

        # 2. Quantitative traits, in the historical RNG order so existing
        #    seeded tests and runs are unchanged.
        mutated_trait = False
        for attr, low, high, weight in _CORE_MUTABLE_TRAITS:
            if helpers._rand() < min(1.0, mutation_rate * weight):
                setattr(
                    clone,
                    attr,
                    _trait_mutation(getattr(clone, attr), 0.05, low, high),
                )
                mutated_trait = True

        # 3. Real-world traits mutate only during actual simulation births
        #    (experiment is supplied), preserving the legacy unit-test RNG
        #    sequence when binary_fission is called alone.  Localisation
        #    signals mutate fastest and enzymatic activity slowest (Beckmann
        #    et al. 2023); density trades CI strength against fecundity
        #    (Turelli 1994).
        if experiment is not None:
            for attr, low, high, weight in _SIMULATION_MUTABLE_TRAITS:
                if helpers._rand() < min(1.0, mutation_rate * weight):
                    setattr(
                        clone,
                        attr,
                        _trait_mutation(getattr(clone, attr), 0.05, low, high),
                    )
                    mutated_trait = True
        if mutated_trait and "mutation" not in events:
            events.append("mutation")

    def _apply_ci_loss(
        self,
        clone: "Wolbachia",
        ci_loss_rate: float,
        experiment: "Experiment | None",
        events: list[str],
    ) -> None:
        """Degrade functional toxin loci independently (Martinez 2020)."""
        if ci_loss_rate <= 0.0:
            return
        # Discrete CI loss: each functional toxin locus degrades independently
        # with per-locus probability ``ci_loss_rate``; the antitoxin (rescue)
        # side remains, so a non-CI descendant can still rescue (Turelli et
        # al. 2022; Driscoll et al. 2020 degraded WO prophage regions;
        # Martinez et al. 2020: cifB pseudogenizes first because that is
        # neutral for maternally transmitted Wolbachia, and per-site
        # loss-of-function rates are similar for cifA and cifB).  The strain
        # only stops inducing CI altogether once its last functional toxin is
        # gone.  With one module this consumes exactly one RNG draw, matching
        # the previous seeded behaviour.
        functional_indices = [
            index
            for index, module in enumerate(clone.modules)
            if module.toxin_state == "functional"
        ]
        for index in functional_indices:
            if helpers._rand() < ci_loss_rate:
                clone._ensure_own_modules()
                module = clone.modules[index]
                module.toxin_state = "degraded"
                events.append("ci_loss")
                if experiment is not None:
                    experiment.ci_loss_events += 1
                    if module.antitoxin_state == "functional":
                        experiment.cif_loss_order["cifB_first"] += 1
        if functional_indices and not clone.has_functional_toxin():
            clone.ci_kill_rate = 0.0

    def _apply_hypomorphs(
        self,
        clone: "Wolbachia",
        hypomorph_rate: float,
        events: list[str],
    ) -> None:
        """Apply single catalytic hypomorph mutations (Beckmann 2021)."""
        if hypomorph_rate <= 0.0:
            return
        # Single hypomorphic catalytic mutation (Beckmann et al. 2021, PNAS
        # 118:e2113271118): one point mutation such as the wYak CidB V875L
        # DUB-domain substitution lowers catalytic efficiency ~2.4-fold and
        # weakens CI ~2.6-fold without ablating the toxin or its antitoxin's
        # rescue function.  Each functional toxin locus gets an independent
        # per-birth draw; the strain-level toxin_enzymatic_activity trait
        # remains a separate background multiplier.  Unlike a truncation /
        # catalytic-null (toxin_state="degraded"), hypomorph activity can be
        # partly compensated by more tandem copies or higher density.
        functional_indices = [
            index
            for index, module in enumerate(clone.modules)
            if module.toxin_state == "functional"
        ]
        for index in functional_indices:
            if helpers._rand() < hypomorph_rate:
                clone._ensure_own_modules()
                module = clone.modules[index]
                module.activity = _clamp(
                    module.activity * HYPOMORPH_ACTIVITY_FACTOR,
                    0.0,
                    1.0,
                )
                events.append("hypomorph")

    @staticmethod
    def _pick_module(modules: list[CifModule]) -> CifModule:
        return (
            modules[int(helpers._rand() * len(modules))]
            if len(modules) > 1
            else modules[0]
        )

    def _apply_repertoire_changes(
        self,
        clone: "Wolbachia",
        antitoxin_loss_rate: float,
        recombination_rate: float,
        duplication_rate: float,
        deletion_rate: float,
        excision_rate: float,
        experiment: "Experiment | None",
        events: list[str],
    ) -> None:
        """Conditional loss, recombination, copy-number changes and excision."""
        # Repertoire rearrangements ("Intra-lineage microevolution", 2024;
        # "Nanopore sequencing ... multicopy gene family", 2023).
        cid_modules = [m for m in clone.modules if m.family != "cin"]

        # Conditional antitoxin loss (Martinez et al. 2020: cifB loses
        # function first, then cifA; 2024 Discussion): never leaves an
        # active toxin without any rescue in the repertoire.  If the toxin is
        # still functional, this loss is a cifA-first event.
        if antitoxin_loss_rate > 0.0 and helpers._rand() < antitoxin_loss_rate:
            candidates = [
                m for m in clone.modules if clone.antitoxin_loss_allowed(m)
            ]
            if candidates:
                clone._ensure_own_modules()
                candidates = [
                    m for m in clone.modules
                    if clone.antitoxin_loss_allowed(m)
                ]
                chosen = self._pick_module(candidates)
                if experiment is not None and chosen.toxin_state == "functional":
                    experiment.cif_loss_order["cifA_first"] += 1
                chosen.antitoxin_state = "degraded"
                events.append("antitoxin_loss")

        # Recombination between homologous variants: a crossover in either
        # the toxin or the antitoxin interface creates a chimeric specificity.
        # The paper found that a new rescue interface (CidA interface I) and a
        # highly effective cidB both arose from recombination of two existing
        # variants, and that recombination rather than point mutation may
        # drive rapid CI evolution; chimeric Cif proteins also bind their
        # parental cognates only partially ("Crystal Structures of Wolbachia
        # CidA and CidB ...", 2022), which the bit-fraction compatibility
        # score represents.  Martinez et al. (2020) showed recombination is
        # restricted to closely related homologs (82/83 events within a Type,
        # none between Types), so a partner with a different cif_type is not
        # eligible (the same-Type cid case keeps the previous RNG sequence).
        if recombination_rate > 0.0 and len(cid_modules) >= 2:
            if helpers._rand() < recombination_rate:
                clone._ensure_own_modules()
                cid_modules = [m for m in clone.modules if m.family != "cin"]
                first = int(helpers._rand() * len(cid_modules))
                recipient = cid_modules[first]
                partners = [
                    m
                    for m in cid_modules
                    if m is not recipient and m.cif_type == recipient.cif_type
                ]
                if partners:
                    donor = partners[int(helpers._rand() * len(partners))]
                    use_toxin = helpers._rand() < 0.5
                    target = recipient.toxin if use_toxin else recipient.antitoxin
                    source = donor.toxin if use_toxin else donor.antitoxin
                    if len(target) >= 2:
                        cut = 1 + int(helpers._rand() * (len(target) - 1))
                        chimera = target[:cut] + source[cut:]
                        if chimera != target:
                            target[:] = chimera
                            events.append("recombination")

        # Amplification (extra tandem copy, raising toxin dosage) and loss of
        # a copy or of a whole tandem; at least one module always remains.
        if duplication_rate > 0.0 and cid_modules and helpers._rand() < duplication_rate:
            clone._ensure_own_modules()
            cid_modules = [m for m in clone.modules if m.family != "cin"]
            module = self._pick_module(cid_modules)
            if module.copies < MAX_MODULE_COPIES:
                module.copies += 1
                events.append("duplication")
        if deletion_rate > 0.0 and cid_modules and helpers._rand() < deletion_rate:
            clone._ensure_own_modules()
            cid_modules = [m for m in clone.modules if m.family != "cin"]
            module = self._pick_module(cid_modules)
            if module.copies > 1:
                module.copies -= 1
                events.append("deletion")
            elif len(clone.modules) > 1:
                clone.modules.remove(module)
                events.append("deletion")

        # Pseudogene excision: Martinez et al. (2020) found loss-of-function
        # mutations sit on terminal branches and pseudogenes rarely persist,
        # consistent with elimination by prophage excision or loss of the
        # infection.  Excise one degraded module while at least one module
        # remains, matching the never-last-module rule of deletion.
        if excision_rate > 0.0 and len(clone.modules) > 1:
            degraded = [
                m
                for m in clone.modules
                if m.toxin_state != "functional"
                or m.antitoxin_state != "functional"
            ]
            if degraded and helpers._rand() < excision_rate:
                clone._ensure_own_modules()
                degraded = [
                    m
                    for m in clone.modules
                    if m.toxin_state != "functional"
                    or m.antitoxin_state != "functional"
                ]
                module = self._pick_module(degraded)
                clone.modules.remove(module)
                events.append("excision")

    @staticmethod
    def _apply_recruitment(
        clone: "Wolbachia", recruit_rate: float, events: list[str]
    ) -> str | None:
        """Complete a solo-origin lineage with its missing cognate partner."""
        # Rankin et al. (2012) "chicken-and-egg" completion: once a solo gene
        # has survived and spread, a rare birth recruits its missing cognate
        # partner.  Both origins use the same rate and create a new lineage
        # ID through the shared event path below.  The acquired partner is
        # made cognate to the existing gene so the new complex is immediately
        # self-compatible and CI-capable.
        recruited_event: str | None = None
        if recruit_rate > 0.0 and helpers._rand() < recruit_rate:
            clone._ensure_own_modules()
            if clone.ta_phase == "toxin-only":
                for module in clone.modules:
                    if (
                        module.toxin_state == "functional"
                        and module.antitoxin_state != "functional"
                    ):
                        module.antitoxin = list(module.toxin)
                        module.antitoxin_state = "functional"
                        recruited_event = "recruit_antitoxin"
                        break
            elif clone.ta_phase == "antitoxin-only":
                for module in clone.modules:
                    if (
                        module.antitoxin_state == "functional"
                        and module.toxin_state != "functional"
                    ):
                        module.toxin = list(module.antitoxin)
                        module.toxin_state = "functional"
                        recruited_event = "recruit_toxin"
                        break
            if recruited_event is not None:
                clone.ta_phase = "complex"
                events.append(recruited_event)
        return recruited_event

    def _record_fission_lineage(
        self,
        clone: "Wolbachia",
        events: list[str],
        recruited_event: str | None,
        experiment: "Experiment | None",
        day: int | None,
    ) -> None:
        """Assign a new strain id for changed lineages and record diagnostics."""
        if events and clone.strain_id == getattr(self, "strain_id", 0):
            _note_strain_id(getattr(self, "strain_id", 0))
            clone.strain_id = _next_strain_id()
            clone.parent_strain_id = getattr(self, "strain_id", 0)
            if experiment is not None and not experiment.lean_diagnostics:
                event = "+".join(events)
                experiment.lineage_events.append(
                    {
                        "parentStrainId": clone.parent_strain_id,
                        "childStrainId": clone.strain_id,
                        "event": event,
                    }
                )
                experiment.register_strain(clone, origin=event)
        if experiment is not None:
            for event in events:
                if event in experiment.repertoire_events:
                    experiment.repertoire_events[event] += 1
            if recruited_event is not None:
                experiment.recruitment_events += 1
                if experiment.recruitment_day is None and day is not None:
                    experiment.recruitment_day = day
