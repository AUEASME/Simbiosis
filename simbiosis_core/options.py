"""Declarative option tables shared by CLI parsing and model setup.

Each scalar CLI/preset option is declared once by name, default, range and
help text; argument parsing, preset resolution, validation, scenario-parameter
serialization and ``ExperimentParams`` construction all derive from these
tables.
"""

from __future__ import annotations

import argparse
from typing import NamedTuple

from .constants import (
    CIF_TYPES,
    DEFAULT_CARRYING_CAPACITY,
    DEFAULT_COOLDOWN_JITTER,
    DEFAULT_DAYS,
    DEFAULT_FIXATION_THRESHOLD,
    DEFAULT_FIXATION_WINDOW,
    DEFAULT_HEIGHT,
    DEFAULT_HOST_INHERITANCE_NOISE,
    DEFAULT_HOST_SURVIVAL_COUPLING,
    DEFAULT_MAX_CLUTCHES,
    DEFAULT_POST_FIXATION_DAYS,
    DEFAULT_ELEVATION_MIN_TRAVERSAL_PROBABILITY,
    DEFAULT_TOXIN_PAIRS,
    DEFAULT_WIDTH,
    ENZYMATIC_MUTATION_WEIGHT,
    HYPOMORPH_ACTIVITY_FACTOR,
    LOCALIZATION_MUTATION_WEIGHT,
    MAX_BINDING_AFFINITY,
    MAX_DENSITY,
    MAX_MODULE_COPIES,
    MAX_RELATIVE_FECUNDITY,
    MAX_RELATIVE_SURVIVAL,
    MAX_TOXIN_PAIRS,
    MIN_DENSITY,
)


class _Opt(NamedTuple):
    """Declarative description of one scalar scenario option.

    ``main`` builds the argparse flag, preset resolution, range validation,
    ``ExperimentParams`` slot and JSON ``scenarioParameters`` entry from this
    table so each new parameter is defined in exactly one place.
    """

    name: str
    default: object
    low: float | None  # inclusive bounds; None when unbounded/not numeric
    high: float | None
    help: str
    choices: tuple | None = None
    # Parser/coercion kind ("float", "int", "str", "flag"); inferred from the
    # default when omitted.  scientific=False marks CLI/runtime-only options
    # that are not written to scenarioParameters or passed to ExperimentParams.
    kind: str | None = None
    scientific: bool = True


NATURE_OPTIONS: tuple[_Opt, ...] = (
    # --- Phase 1: repertoire architecture (copy number, recombination) ----
    _Opt("cif_recombination_rate", 0.0, 0.0, 1.0,
         "Per-birth probability of recombination between cid modules of the "
         "same cif Type, creating chimeric toxin or antitoxin interfaces. "
         "Martinez et al. (2020) found recombination was largely restricted "
         "to closely related homologs (82/83 events within the same Type); "
         "Intra-lineage microevolution 2024; Crystal structures 2022."),
    _Opt("module_duplication_rate", 0.0, 0.0, 1.0,
         "Per-birth probability of amplifying one toxin-antitoxin tandem "
         "(raises toxin dosage; Intra-lineage microevolution 2024)."),
    _Opt("module_deletion_rate", 0.0, 0.0, 1.0,
         "Per-birth probability of losing a copy or a whole toxin-antitoxin "
         "tandem (rapid repertoire loss; Intra-lineage microevolution 2024)."),
    _Opt("module_copies", 1, 1, MAX_MODULE_COPIES,
         "Initial copy number of each cid module (wPip-like amplification)."),
    _Opt("cin_modules", 0, 0, MAX_TOXIN_PAIRS,
         "How many of --toxin-pairs are monomorphic cin-like modules that "
         "never mutate, recombine or amplify (wPip cin genes; 2024)."),
    # --- Phase 2: conditional loss and orphan toxins ----------------------
    _Opt("antitoxin_loss_rate", 0.0, 0.0, 1.0,
         "Per-birth probability of losing a cidA-like antitoxin; only allowed "
         "once its toxin is inactive or another antitoxin still rescues it "
         "(Martinez et al. 2020 cifB-first pseudogenization; Intra-lineage "
         "microevolution 2024, Discussion)."),
    _Opt("pseudogene_excision_rate", 0.0, 0.0, 1.0,
         "Per-birth probability of excising one degraded (pseudogenized) "
         "module while at least one module remains. Martinez et al. (2020) "
         "found pseudogenes rarely persist, consistent with prophage "
         "excision; default 0 preserves previous behaviour."),
    _Opt("orphan_toxin_cost", 0.5, 0.0, 1.0,
         "Fecundity cost per unrescued (orphan) active toxin module: "
         "self-incompatibility/host toxicity (Intra-lineage microevolution "
         "2024; Turelli 1994)."),
    _Opt("hypomorph_rate", 0.0, 0.0, 1.0,
         "Per-locus, per-birth probability that a functional toxin module "
         "acquires a single hypomorphic catalytic mutation reducing its "
         "activity by "
         f"{1.0 / HYPOMORPH_ACTIVITY_FACTOR:.1f}-fold (Beckmann et al. 2021 "
         "V875L DUB hypomorph; default 0)."),
    # --- Phase 3: intracellular density and cell-type regulation ----------
    _Opt("wolbachia_density", 1.0, MIN_DENSITY, MAX_DENSITY,
         "Relative intracellular Wolbachia density; scales CI strength, the "
         "fecundity effect and transmission fidelity (Turelli 1994; "
         "Wolbachia density/autophagy 2021)."),
    _Opt("host_autophagy", 1.0, MIN_DENSITY, 2.0,
         "Host autophagy activity, 1 = reference (Wolbachia density/"
         "autophagy 2021)."),
    _Opt("autophagy_male_effect", 0.0, 0.0, 2.0,
         "Strength of autophagy's negative effect on density in the male "
         "gonadal hub (Wolbachia density/autophagy 2021)."),
    _Opt("autophagy_female_effect", 0.0, 0.0, 2.0,
         "Strength of autophagy's positive effect on density in the female "
         "germline (Wolbachia density/autophagy 2021)."),
    _Opt("cifb_autophagy_evasion", 0.0, 0.0, 1.0,
         "Fraction of autophagy repression of hub density removed by a "
         "functional CifB-like toxin (Wolbachia density/autophagy 2021)."),
    _Opt("autophagy_sensitivity", 1.0, 0.0, 2.0,
         "Strain sensitivity to host autophagy; wMelCS-like strains ~0 "
         "(Wolbachia density/autophagy 2021)."),
    # --- Phase 4: CI model, molecular efficiency, life-cycle effects ------
    _Opt("ci_model", "ta", None, None,
         "CI architecture: 'ta' (toxin and antitoxin are separate) or '2x1' "
         "(sterility needs both cifA and cifB, only cifA rescues; Beckmann "
         "et al. 2023; Molecular models of CI 2022).",
         ("ta", "2x1")),
    _Opt("toxin_localization", 1.0, 0.0, 1.0,
         "Probability-like efficiency of toxin nuclear localisation/secretion "
         "signals (fast-evolving; Beckmann et al. 2023)."),
    _Opt("toxin_enzymatic_activity", 1.0, 0.0, 1.0,
         "Strain-level toxin enzymatic (DUB/nuclease) activity multiplier; "
         "a V875L-like DUB hypomorph is ~1/2.4 (Beckmann et al. 2021, PNAS "
         "118:e2113271118; Beckmann et al. 2023)."),
    _Opt("developmental_curing_rate", 0.0, 0.0, 1.0,
         "Probability an infected offspring is cured during development "
         "(Turelli 1994, citing Turelli et al. 1992)."),
    _Opt("paternal_transmission_rate", 0.0, 0.0, 1.0,
         "Laboratory-only paternal transmission; absent in nature "
         "(Turelli 1994)."),
    _Opt("toxin_environment_effect", 0.0, 0.0, 1.0,
         "Toxin-first context dependence: a functional toxin helps hosts in "
         "amino-acid-rich cells and harms them where toxic analogues "
         "dominate (Rankin et al. 2012, Discussion)."),
    _Opt("antitoxin_environment_benefit", 0.0, 0.0, 1.0,
         "Antitoxin-first direct benefit z: a functional antitoxin helps "
         "hosts where toxic analogues dominate (Rankin et al. 2012)."),
    _Opt("ta_recruit_rate", 0.0, 0.0, 1.0,
         "Per-infected-birth probability that a solo toxin or antitoxin "
         "lineage acquires its missing cognate partner, completing the TA "
         "complex (Rankin et al. 2012 'chicken-and-egg' routes)."),
    _Opt("isolation_days", 0, 0, 100000,
         "Isolate west/east halves for this many days, then allow secondary "
         "contact (Intra-lineage microevolution 2024 two-step emergence)."),
    # Targeted driver support: an optional direct fecundity cost of CI
    # strength (0 disables, preserving the historical neutral model) and
    # separate controls for the two processes previously combined under
    # --lgt-rate.  A -1 rate means "use --lgt-rate".
    _Opt("ci_strength_cost", 0.0, 0.0, 2.0,
         "Optional fecundity cost proportional to intrinsic CI strength; "
         "0 disables the cost (default 0)."),
    _Opt("host_antidote_capture_rate", -1.0, -1.0, 1.0,
         "Per-day probability of capturing a donor toxin as a host "
         "chromosomal antidote inside a co-infected host; -1 uses "
         "--lgt-rate (default -1)."),
    _Opt("strain_module_transfer_rate", -1.0, -1.0, 1.0,
         "Per-day probability of transferring an intact module between "
         "co-infecting strains; -1 uses --lgt-rate (default -1)."),
)

# Every remaining scalar CLI/preset option.  Parser flags, preset resolution,
# validation, scenarioParameters and ExperimentParams construction all read
# this table (plus NATURE_OPTIONS above), so options are declared once.
SCALAR_OPTIONS: tuple[_Opt, ...] = NATURE_OPTIONS + (
    # --- Real-world traits and demography (explicit ExperimentParams args) --
    _Opt("biotin_provisioning", 0.0, 0.0, 5.0,
         "Nutritional provisioning benefit (Driscoll et al. 2020 wCfeT "
         "BOOM operon); larger effect in resource-poor cells. Default from preset."),
    _Opt("metabolic_cost", 0.0, 0.0, 5.0,
         "Metabolic cost subtracted from infected-female fecundity. Default from preset."),
    _Opt("ovarian_tropism", 1.0, 0.0, 1.0,
         "Ovarian tropism scaling maternal transmission (Driscoll et al. 2020)."),
    _Opt("somatic_tropism", 1.0, 0.0, 1.0,
         "Somatic tropism scaling CI induction and horizontal transfer "
         "(Driscoll et al. 2020)."),
    _Opt("toxin_state", "functional", None, None,
         "CI toxin locus state (Turelli et al. 2022 CI loss; Driscoll et al. 2020).",
         choices=("functional", "degraded", "absent")),
    _Opt("antitoxin_state", "functional", None, None,
         "CI antitoxin locus state.",
         choices=("functional", "degraded", "absent")),
    _Opt("ci_loss_rate", 0.0, 0.0, 1.0,
         "Per-locus, per-birth probability a functional toxin (cifB-like) "
         "gene degrades (Turelli et al. 2022; Martinez et al. 2020)."),
    _Opt("lgt_rate", 0.0, 0.0, 1.0,
         "Per-day lateral gene transfer rate between co-infecting strains "
         "and host antidote capture; tandem transfer requires an intact "
         "functional toxin-antitoxin pair (Driscoll et al. 2020; Martinez "
         "et al. 2020)."),
    _Opt("horizontal_transmission_rate", 0.0, 0.0, 1.0,
         "Per-day host-to-host horizontal transmission rate for somatic-tropic "
         "strains (Driscoll et al. 2020)."),
    _Opt("ci_age_decay_rate", 0.0, 0.0, 1.0,
         "Per-day CI decay after male maturity (Turelli et al. 2022)."),
    _Opt("temperature", 25.0, None, None,
         "Mean temperature for context-dependent CI (default 25 C)."),
    _Opt("temperature_amplitude", 0.0, None, None,
         "Seasonal temperature amplitude for context-dependent CI."),
    _Opt("temperature_period", 365.0, None, None,
         "Seasonal temperature period in days (default 365)."),
    _Opt("ci_temperature_sensitivity", 0.0, 0.0, None,
         "Fractional CI change per 10 C deviation from 25 C (Turelli et al. 2022)."),
    _Opt("fitness_cv", 0.0, 0.0, None,
         "Coefficient of variation for daily lognormal F fluctuations "
         "(Turelli et al. 2022 use ~0.4)."),
    _Opt("seasonal_amplitude", 0.0, 0.0, None,
         "Amplitude of seasonal F modulation (0 disables)."),
    _Opt("seasonal_period", 365.0, None, None,
         "Seasonal period in days (default 365)."),
    _Opt("host_antidote_rate", 0.0, 0.0, 1.0,
         "Fraction of founders carrying a host chromosomal CI antidote "
         "(Driscoll et al. 2020; Rankin et al. 2012)."),
    _Opt("host_antidote_cost", 0.0, 0.0, 1.0,
         "Fecundity cost of carrying a host antidote (Rankin et al. 2012 cost c/y_c)."),
    _Opt("founder_strain_count", 1, 1, None,
         "Number of distinct Wolbachia founder strains seeded (co-infection scenarios)."),
    _Opt("toxin_pairs", DEFAULT_TOXIN_PAIRS, 1, MAX_TOXIN_PAIRS,
         "Number of toxin-antitoxin pairs per strain "
         f"(1-{MAX_TOXIN_PAIRS}, default {DEFAULT_TOXIN_PAIRS}; "
         "background/notes/2026_01_20.md; Martinez et al. 2020 found up "
         "to seven syntenic cifA-cifB pairs per genome)."),
    _Opt("max_clutches", DEFAULT_MAX_CLUTCHES, 0, None,
         "Maximum broods per female (default "
         f"{DEFAULT_MAX_CLUTCHES}; 0 disables the cap; "
         "background/notes/2026_03_31.md)."),
    _Opt("cooldown_jitter", DEFAULT_COOLDOWN_JITTER, 0, None,
         "Maximum +/- days of random jitter added to the 4-day brood "
         f"cooldown (default {DEFAULT_COOLDOWN_JITTER})."),
    _Opt("host_inheritance_noise", DEFAULT_HOST_INHERITANCE_NOISE, 0.0, 1.0,
         "Uniform +/- noise added to midparent host-quality inheritance "
         f"(default {DEFAULT_HOST_INHERITANCE_NOISE:g}; "
         "background/notes/2026_03_31.md)."),
    _Opt("host_survival_coupling", DEFAULT_HOST_SURVIVAL_COUPLING, 0.0, 1.0,
         "0-1 coupling of host baseline quality to adult survival "
         f"(default {DEFAULT_HOST_SURVIVAL_COUPLING:g})."),
    _Opt("post_fixation_days", DEFAULT_POST_FIXATION_DAYS, 0, None,
         "Continue recording for this many days after fixation/near-fixation "
         f"is detected (default {DEFAULT_POST_FIXATION_DAYS}; "
         "background/notes/2024-08-08.md)."),
    _Opt("migration_rate", 1.0, 0.0, 1.0,
         "Probability an insect performs its daily movement pass (default 1.0)."),
    _Opt(
        "elevation_min_traversal_probability",
        DEFAULT_ELEVATION_MIN_TRAVERSAL_PROBABILITY,
        0.0,
        1.0,
        "Probability of entering maximum-elevation land (0 = impassable, "
        "1 = no elevation penalty; default "
        f"{DEFAULT_ELEVATION_MIN_TRAVERSAL_PROBABILITY:g}). Traversal "
        "probability decreases linearly from 1 at elevation 0 to this value "
        "at elevation 1.",
    ),
    _Opt("bottleneck_period", 0, 0, None,
         "Days between colony bottlenecks (0 disables; Driscoll et al. 2020 colony contrast)."),
    _Opt("bottleneck_survival", 1.0, 0.0, 1.0,
         "Fraction of each cell surviving a bottleneck (0-1)."),
    _Opt("well_mixed", False, None, None,
         "Use one global mating pool and global carrying capacity "
         "(Turelli et al. 2022 finite-N comparison).",
         kind="flag"),
    _Opt("infected_male_count", None, 0, None,
         "Exact number of initially infected males instead of "
         "--infected-males fraction.",
         kind="int"),
    _Opt("infected_female_count", None, 0, None,
         "Exact number of initially infected females (e.g. 1 for a "
         "single-founder introduction).",
         kind="int"),
    # --- Runtime/CLI-only options (resolved from CLI/preset or defaults) ----
    _Opt("days", DEFAULT_DAYS, 0, None,
         "Maximum number of simulated days (default: preset value, "
         f"otherwise {DEFAULT_DAYS}).",
         scientific=False),
    _Opt("repeats", 1, 1, None,
         "Number of times to run each parameter combination; in a paired "
         "origin study this is the number of paired seeds per benefit "
         "level (default: preset value, otherwise 1).",
         scientific=False),
    _Opt("seed", None, None, None,
         "Optional random seed for reproducible runs.",
         kind="int", scientific=False),
    _Opt("width", DEFAULT_WIDTH, 1, None,
         "World width in cells (default: preset value, otherwise "
         f"{DEFAULT_WIDTH}).",
         scientific=False),
    _Opt("height", DEFAULT_HEIGHT, 1, None,
         "World height in cells (default: preset value, otherwise "
         f"{DEFAULT_HEIGHT}).",
         scientific=False),
    _Opt("carrying_capacity", DEFAULT_CARRYING_CAPACITY, 1, None,
         "Insects per cell (default: preset value, otherwise "
         f"{DEFAULT_CARRYING_CAPACITY}).",
         scientific=False),
    _Opt("display", "auto", None, None,
         "Display the coloured ■ grid: auto = live in-place animation in a "
         "terminal and a final snapshot when redirected, always = same as "
         "auto, never = no grid. Default comes from --preset (paired "
         "origin studies always use compact output).",
         choices=("auto", "always", "never"), scientific=False),
    _Opt("ta_origin", "none", None, None,
         "Toxin-first / antitoxin-first origin mode (Rankin et al. 2012). "
         "'both' runs a paired study and prints which hypothesis fixed "
         "more often; 'none' disables the origin stage. Default comes "
         "from --preset (ta-origin defaults to 'both').",
         choices=("none", "toxin-first", "antitoxin-first", "both"),
         scientific=False),
    _Opt("mating_mode", "random", None, None,
         "Mate choice: random (Fine/Turelli default) or baseline-fitness tournament.",
         choices=("random", "tournament"), scientific=False),
    _Opt("population_control", "random", None, None,
         "Carrying-capacity thinning: random neutral culling (default, used "
         "for comparison with analytical models) or keep highest "
         "baseline-fitness hosts.",
         choices=("random", "fitness"), scientific=False),
    _Opt("fixation_threshold", DEFAULT_FIXATION_THRESHOLD, None, None,
         "Prevalence (0-1] counted as fixation/near-fixation "
         f"(default: {DEFAULT_FIXATION_THRESHOLD}).",
         scientific=False),
    _Opt("fixation_window", DEFAULT_FIXATION_WINDOW, None, None,
         "Consecutive days prevalence must stay at/above "
         "--fixation-threshold before stopping "
         f"(default: {DEFAULT_FIXATION_WINDOW}).",
         scientific=False),
    _Opt("delay", 0.1, 0.0, None,
         "Seconds to wait between live frames (default: 0.1).",
         scientific=False),
    _Opt("output_dir", ".", None, None,
         "Directory for experiment_*.json output files (default: current directory).",
         kind="str", scientific=False),
    _Opt("terrain_file", None, None, None,
         "Optional legacy JSON matrix of terrain ('grass', 'water', "
         "'mountain' or colour names). 'mountain' becomes maximum-elevation "
         "land; explicit maps keep flat elevation and uniform human density. "
         "Default: generate a Perlin-noise terrain, elevation and human map.",
         kind="str", scientific=False),
    _Opt("trend_csv", None, None, None,
         "Optional CSV path for prevalence/CI/trait trends. Use {index} "
         "for multi-experiment grids (otherwise an index suffix is added).",
         kind="str", scientific=False),
    _Opt("trend_svg", None, None, None,
         "Optional SVG path for a dependency-free fixation-curve graph. "
         "Use {index} for multi-experiment grids.",
         kind="str", scientific=False),
)

# Mutable strain traits as (attribute, lower bound, upper bound, relative
# mutation weight).  The core list keeps the historical RNG order of the
# Fine/Turelli model; the simulation list only mutates during real births.
_CORE_MUTABLE_TRAITS = (
    ("relative_fecundity", 0.0, MAX_RELATIVE_FECUNDITY, 1.0),
    ("maternal_transmission_rate", 0.0, 1.0, 1.0),
    ("relative_survival", 0.0, MAX_RELATIVE_SURVIVAL, 1.0),
    ("ci_kill_rate", 0.0, 1.0, 1.0),
    ("ci_rescue_rate", 0.0, 1.0, 1.0),
)
_SIMULATION_MUTABLE_TRAITS = (
    ("biotin_provisioning", 0.0, 2.0, 1.0),
    ("metabolic_cost", 0.0, 2.0, 1.0),
    ("ovarian_tropism", 0.0, 1.0, 1.0),
    ("somatic_tropism", 0.0, 1.0, 1.0),
    ("binding_affinity", 0.0, MAX_BINDING_AFFINITY, 1.0),
    ("toxin_localization", 0.0, 1.0, LOCALIZATION_MUTATION_WEIGHT),
    ("toxin_enzymatic_activity", 0.0, 1.0, ENZYMATIC_MUTATION_WEIGHT),
    ("density", MIN_DENSITY, MAX_DENSITY, 1.0),
    ("autophagy_sensitivity", 0.0, 2.0, 1.0),
)


def _parse_cif_type_list(value, option: str = "--module-types") -> tuple[str, ...]:
    """Parse a comma-separated list of cif Types I-V (Martinez et al. 2020)."""
    if value is None or value == "" or value == ():
        return ()
    if isinstance(value, (list, tuple)):
        raw_parts = value
    else:
        raw_parts = str(value).split(",")
    result: list[str] = []
    for part in raw_parts:
        part = str(part).strip().upper()
        if part == "":
            continue
        if part not in CIF_TYPES:
            raise argparse.ArgumentTypeError(
                f"{option}: '{part}' is not one of {', '.join(CIF_TYPES)}."
            )
        result.append(part)
    return tuple(result)


def _parse_module_activities(
    value, option: str = "--module-activities"
) -> tuple[float, ...]:
    """Parse per-module initial catalytic activities (each in [0, 1])."""
    if value is None or value == "" or value == ():
        return ()
    if isinstance(value, (list, tuple)):
        raw_parts = value
    else:
        raw_parts = str(value).split(",")
    result: list[float] = []
    for part in raw_parts:
        if isinstance(part, (int, float)):
            parsed = float(part)
        else:
            text = str(part).strip()
            if text == "":
                continue
            try:
                parsed = float(text)
            except ValueError as exc:
                raise argparse.ArgumentTypeError(
                    f"{option}: '{text}' is not a valid number."
                ) from exc
        if parsed < 0.0 or parsed > 1.0:
            raise argparse.ArgumentTypeError(
                f"{option}: activity must be between 0 and 1 (got {parsed})."
            )
        result.append(parsed)
    return tuple(result)
