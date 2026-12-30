"""Per-experiment parameters and defaults."""

from __future__ import annotations

from .constants import (
    DEFAULT_BINDING_AFFINITY,
    DEFAULT_COOLDOWN_JITTER,
    DEFAULT_HOST_INHERITANCE_NOISE,
    DEFAULT_HOST_SURVIVAL_COUPLING,
    DEFAULT_LOCK_KEY_BITS,
    DEFAULT_ELEVATION_MIN_TRAVERSAL_PROBABILITY,
    DEFAULT_MAX_CLUTCHES,
    DEFAULT_POST_FIXATION_DAYS,
    DEFAULT_TOXIN_PAIRS,
)
from .options import (
    NATURE_OPTIONS,
    _parse_cif_type_list,
    _parse_module_activities,
)


# ---------------------------------------------------------------------------
# Experiments
# ---------------------------------------------------------------------------


class ExperimentParams:
    """Per-experiment strain traits, host genetics and demography.

    The original Fine/Turelli parameters are first; the remaining defaults
    keep existing presets and tests unchanged while enabling the real-world
    extensions from Turelli et al. (2022), Driscoll et al. (2020) and Rankin
    et al. (2012).  Every initial infection copies the strain traits into a
    new ``Wolbachia``; mutation/CI loss/LGT can create variation later.
    """

    __slots__ = (
        "ci_kill_rate",  # Fine's w / Turelli's s_h = 1 - H
        "ci_rescue_rate",  # rescue probability for compatible infected eggs
        "relative_fecundity",  # Fine's alpha / Turelli's F
        "maternal_transmission_rate",  # Fine's d / Turelli's 1 - mu
        "relative_survival",  # Fine's beta
        "mutation_rate",  # per-trait per-birth mutation probability (default 0)
        # Lock-and-key / binding extensions (background/notes/2026_01_20.md;
        # background/notes/2024-08-08.md; Beckmann et al. 2023)
        "lock_key_bits",
        "toxin_pairs",
        "module_types",
        "module_activities",
        "binding_affinity",
        # Life-history refinements (background/notes/2026_03_31.md)
        "max_clutches",
        "cooldown_jitter",
        "host_inheritance_noise",
        "host_survival_coupling",
        # Post-fixation observation window (background/notes/2024-08-08.md)
        "post_fixation_days",
        # Real-world strain traits (Turelli et al. 2022; Driscoll et al. 2020)
        "biotin_provisioning",
        "metabolic_cost",
        "ovarian_tropism",
        "somatic_tropism",
        "toxin_state",
        "antitoxin_state",
        # Evolutionary processes and context-dependent CI
        "ci_loss_rate",
        "lgt_rate",
        "horizontal_transmission_rate",
        "ci_age_decay_rate",
        "temperature",
        "temperature_amplitude",
        "temperature_period",
        "ci_temperature_sensitivity",
        "fitness_cv",
        "seasonal_amplitude",
        "seasonal_period",
        # Host antidote / resistance (Driscoll et al. 2020; Rankin et al. 2012)
        "host_antidote_rate",
        "host_antidote_cost",
        # Demography and spatial structure
        "founder_strain_count",
        "secondary_strain_config",
        "migration_rate",
        "elevation_min_traversal_probability",
        "bottleneck_period",
        "bottleneck_survival",
        "well_mixed",
        "infected_male_count",
        "infected_female_count",
        # Origin hypothesis selected for this run ("none", "toxin-first" or
        # "antitoxin-first"); used only to build the solo founder state.
        "ta_origin_hypothesis",
        # Repertoire / density / expression options generated from
        # NATURE_OPTIONS (see the table near the top of the module).
        *(option.name for option in NATURE_OPTIONS),
    )

    def __init__(
        self,
        ci_kill_rate: float,
        ci_rescue_rate: float,
        relative_fecundity: float,
        maternal_transmission_rate: float,
        relative_survival: float,
        mutation_rate: float = 0.0,
        lock_key_bits: int = DEFAULT_LOCK_KEY_BITS,
        toxin_pairs: int = DEFAULT_TOXIN_PAIRS,
        module_types: tuple[str, ...] | list[str] | str = (),
        module_activities: tuple[float, ...] | list[float] | str = (),
        binding_affinity: float = DEFAULT_BINDING_AFFINITY,
        max_clutches: int = DEFAULT_MAX_CLUTCHES,
        cooldown_jitter: int = DEFAULT_COOLDOWN_JITTER,
        host_inheritance_noise: float = DEFAULT_HOST_INHERITANCE_NOISE,
        host_survival_coupling: float = DEFAULT_HOST_SURVIVAL_COUPLING,
        post_fixation_days: int = DEFAULT_POST_FIXATION_DAYS,
        biotin_provisioning: float = 0.0,
        metabolic_cost: float = 0.0,
        ovarian_tropism: float = 1.0,
        somatic_tropism: float = 1.0,
        toxin_state: str = "functional",
        antitoxin_state: str = "functional",
        ci_loss_rate: float = 0.0,
        lgt_rate: float = 0.0,
        horizontal_transmission_rate: float = 0.0,
        ci_age_decay_rate: float = 0.0,
        temperature: float = 25.0,
        temperature_amplitude: float = 0.0,
        temperature_period: float = 365.0,
        ci_temperature_sensitivity: float = 0.0,
        fitness_cv: float = 0.0,
        seasonal_amplitude: float = 0.0,
        seasonal_period: float = 365.0,
        host_antidote_rate: float = 0.0,
        host_antidote_cost: float = 0.0,
        founder_strain_count: int = 1,
        secondary_strain_config: dict[str, object] | None = None,
        migration_rate: float = 1.0,
        elevation_min_traversal_probability: float = (
            DEFAULT_ELEVATION_MIN_TRAVERSAL_PROBABILITY
        ),
        bottleneck_period: int = 0,
        bottleneck_survival: float = 1.0,
        well_mixed: bool = False,
        infected_male_count: int | None = None,
        infected_female_count: int | None = None,
        ta_origin_hypothesis: str = "none",
        **nature_options,
    ) -> None:
        self.ci_kill_rate = ci_kill_rate
        self.ci_rescue_rate = ci_rescue_rate
        self.relative_fecundity = relative_fecundity
        self.maternal_transmission_rate = maternal_transmission_rate
        self.relative_survival = relative_survival
        self.mutation_rate = mutation_rate
        self.lock_key_bits = lock_key_bits
        self.toxin_pairs = toxin_pairs
        self.module_types = _parse_cif_type_list(module_types)
        self.module_activities = _parse_module_activities(module_activities)
        self.binding_affinity = binding_affinity
        self.max_clutches = max_clutches
        self.cooldown_jitter = cooldown_jitter
        self.host_inheritance_noise = host_inheritance_noise
        self.host_survival_coupling = host_survival_coupling
        self.post_fixation_days = post_fixation_days
        self.biotin_provisioning = biotin_provisioning
        self.metabolic_cost = metabolic_cost
        self.ovarian_tropism = ovarian_tropism
        self.somatic_tropism = somatic_tropism
        self.toxin_state = toxin_state
        self.antitoxin_state = antitoxin_state
        self.ci_loss_rate = ci_loss_rate
        self.lgt_rate = lgt_rate
        self.horizontal_transmission_rate = horizontal_transmission_rate
        self.ci_age_decay_rate = ci_age_decay_rate
        self.temperature = temperature
        self.temperature_amplitude = temperature_amplitude
        self.temperature_period = temperature_period
        self.ci_temperature_sensitivity = ci_temperature_sensitivity
        self.fitness_cv = fitness_cv
        self.seasonal_amplitude = seasonal_amplitude
        self.seasonal_period = seasonal_period
        self.host_antidote_rate = host_antidote_rate
        self.host_antidote_cost = host_antidote_cost
        self.founder_strain_count = founder_strain_count
        self.secondary_strain_config = (
            dict(secondary_strain_config)
            if secondary_strain_config is not None
            else None
        )
        self.migration_rate = migration_rate
        self.elevation_min_traversal_probability = float(
            elevation_min_traversal_probability
        )
        self.bottleneck_period = bottleneck_period
        self.bottleneck_survival = bottleneck_survival
        self.well_mixed = well_mixed
        self.infected_male_count = infected_male_count
        self.infected_female_count = infected_female_count
        self.ta_origin_hypothesis = ta_origin_hypothesis
        for option in NATURE_OPTIONS:
            setattr(self, option.name, nature_options.pop(option.name, option.default))
        if nature_options:
            raise TypeError(f"Unknown parameters: {sorted(nature_options)}")
