#!/usr/bin/env python3
"""Simbiosis CLI: agent-based *Wolbachia*/mosquito simulation.

CPU-optimized variant of ``simbiosis.py``.  It preserves the public CLI,
model behaviour and seeded random-number stream while removing hot-path
Python overhead: precomputed world neighbours, faster cell moves, skip-zero
fission/repertoire calls, copy-on-write module sharing, cached strain
registration, streamlined offspring creation, an inlined exact Fisher-Yates
shuffle, and lean diagnostics automatically enabled by --no-save when no
trend output is requested.  Use this file as a drop-in alternative until its
results have been validated against the reference implementation.
"""

from __future__ import annotations

import argparse
import ctypes
import gc
import itertools
import json
import math
import os
import random
import sys
import time
from array import array
from datetime import datetime, timezone
from typing import NamedTuple

# ---------------------------------------------------------------------------
# Simulation parameters
# ---------------------------------------------------------------------------

DEFAULT_WIDTH = 36
DEFAULT_HEIGHT = 36
DEFAULT_CARRYING_CAPACITY = 64
DEFAULT_DAYS = 730
DEFAULT_FIXATION_THRESHOLD = 0.99
DEFAULT_FIXATION_WINDOW = 5
DEFAULT_MUTATION_RATE = 0.0

# Maximum relative fecundity / survival allowed for mutating strains.  The
# paper presets all use values <= 1, but allowing modest beneficial effects
# keeps the simulation general.
MAX_RELATIVE_FECUNDITY = 2.0
MAX_RELATIVE_SURVIVAL = 2.0

# Lock-and-key / toxin-operon extensions requested in background/notes/
# 2026_01_20.md and 2026-08-04.md.  Keeping the defaults at four bits, one
# toxin-antitoxin pair and binding affinity 1.0 reproduces the previous
# Fine/Turelli/Beckmann-based model exactly.
DEFAULT_LOCK_KEY_BITS = 4
MAX_LOCK_KEY_BITS = 8
DEFAULT_TOXIN_PAIRS = 1
# Martinez et al. (2020, "Life and Death of Selfish Genes", MBE 38:2-15)
# found up to seven syntenic cifA-cifB pairs in one Wolbachia genome.
MAX_TOXIN_PAIRS = 7
DEFAULT_BINDING_AFFINITY = 1.0
MAX_BINDING_AFFINITY = 2.0

# cif phylogeny Types I-V (Martinez et al. 2020): Type I is the cid-like
# deubiquitinase clade, Types II-IV are cin-like PD-(D/E)XK nucleases and
# Type V is a divergent assemblage with mixed accessory domains.
CIF_TYPES = ("I", "II", "III", "IV", "V")
_CIF_TYPE_MECHANISMS = {
    "I": "deubiquitinase",
    "II": "nuclease",
    "III": "nuclease",
    "IV": "nuclease",
    "V": "diverse",
}

# Beckmann et al. (2021, PNAS 118:e2113271118, "A single mutation weakens
# symbiont-induced reproductive manipulation through reductions in
# deubiquitylation efficiency") showed that the naturally occurring wYak
# CidB V875L mutation in the DUB domain reduces K63-linked deubiquitylation
# efficiency 2.4-fold and transgenic CI strength ~2.6-fold.  A single
# hypomorphic mutation event multiplies a module's catalytic activity by
# 1/2.4; unlike a truncation/catalytic-null (toxin_state="degraded"), a
# hypomorph can be partly compensated by higher copy number or density.
HYPOMORPH_ACTIVITY_FACTOR = 1.0 / 2.4

# Life-history defaults requested in background/notes/2026_03_31.md.  The
# note suggests most mosquitoes produce only one or two clutches with a
# practical maximum of three; keep the value configurable because the
# original calibration had no cap.
DEFAULT_MAX_CLUTCHES = 3
DEFAULT_COOLDOWN_JITTER = 0
DEFAULT_HOST_INHERITANCE_NOISE = 0.0
DEFAULT_HOST_SURVIVAL_COUPLING = 0.0

# By default the simulation stops as soon as fixation/near-fixation is
# detected.  A positive value keeps recording for this many days afterwards
# so CI loss/mutation can reveal post-fixation collapse or cycles, as asked
# in background/notes/2024-08-08.md and the 2026-08-04 short-term task.
DEFAULT_POST_FIXATION_DAYS = 0

# ---------------------------------------------------------------------------
# CITA repertoire / density / expression extensions
# ---------------------------------------------------------------------------
# Constants for the paper-note follow-up (background/papers/notes/).  All
# defaults below are neutral: with every new option at its default the model
# reduces exactly to the previous single-repertoire Fine/Turelli behaviour.

# Gene amplification is common in wPip-like repertoires: the number of cidA
# copies always exceeded the number of distinct variants ("Intra-lineage
# microevolution of Wolbachia ..." 2024; "Nanopore sequencing of PCR
# products enables multicopy gene family reconstruction" 2023).  Cap copies and repertoire size so a
# runaway amplification cannot make the per-brood CI loop unbounded.
MAX_MODULE_COPIES = 8
MAX_MODULES = 12  # repertoire-size cap, incl. variants that diverge from copies
MAX_HOST_ANTIDOTES = 4  # Driscoll et al. 2020 found two in the cat flea genome

# Intracellular density bounds (Turelli 1994: CI severity correlates with
# intrahost density and reduced density can raise fecundity; "Intracellular
# Density of Wolbachia Is Mediated by Host Autophagy and ... cifB" 2021).
MIN_DENSITY = 0.05
MAX_DENSITY = 3.0

# Relative mutation weights for CI-factor functions.  Nuclear-localisation
# and secretion signals are short and evolve fast, binding interfaces are of
# intermediate complexity and enzymatic activity is the most complex and
# slowest to change (Beckmann et al. 2023, "Modeling emergence of Wolbachia
# toxin-antidote protein functions with an evolutionary algorithm").
LOCALIZATION_MUTATION_WEIGHT = 4.0
ENZYMATIC_MUTATION_WEIGHT = 0.25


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
         "Optional JSON matrix of terrain ('grass', 'water', 'mountain' or "
         "colour names). Default: generate a random terrain map.",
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

# Parameter presets derived directly from the two papers.  Each preset is a
# single-strain parameter set; every initially infected insect receives a
# clonal strain with these parameters (unless mutation is explicitly enabled).
#
#   caspari-watson  : Fine's alpha=beta=d=w=1 -> H=0, mu=0, F=1, beta=1.
#                     Any positive prevalence fixes (unstable root p_u = 0,
#                     stable root p_s = 1).
#   fine-commensal   : Fine Figure 4C (alpha=1, beta=0.9, d=0.999, w=0.95).
#                     H=1-w=0.05, mu=0.001; predicted threshold ~0.11 and
#                     equilibrium ~0.99994 (near-fixation from 25%).
#   turelli-simulans : Turelli's natural D. simulans example (F=0.95,
#                     mu=0.04, H=0.55 -> d=0.96, w=1-H=0.45).  Predicted
#                     unstable threshold ~0.217 and stable equilibrium
#                     ~0.938; starting at 0.25 spreads to about 94%.
PRESETS: dict[str, dict[str, object]] = {
    "caspari-watson": {
        "ci_kill_rate": 1.0,
        "ci_rescue_rate": 1.0,
        "relative_fecundity": 1.0,
        "maternal_transmission_rate": 1.0,
        "relative_survival": 1.0,
        # Original Fine/Turelli calibration had no clutch cap; the note's
        # max-clutch default applies to new scenarios, not this baseline.
        "max_clutches": 0,
    },
    "fine-commensal": {
        "ci_kill_rate": 0.95,
        "ci_rescue_rate": 1.0,
        "relative_fecundity": 1.0,
        "maternal_transmission_rate": 0.999,
        "relative_survival": 0.9,
        "max_clutches": 0,
    },
    "turelli-simulans": {
        "ci_kill_rate": 0.45,
        "ci_rescue_rate": 1.0,
        "relative_fecundity": 0.95,
        "maternal_transmission_rate": 0.96,
        "relative_survival": 1.0,
        "max_clutches": 0,
    },
    # wCfeT-like nutritional mutualist (Driscoll et al. 2020): BOOM biotin
    # provisioning benefits hosts most in resource-poor cells, no functional
    # CI toxin, efficient ovarian transmission and little somatic tropism.
    # Turelli et al. (2022) emphasize that F(1 - mu) > 1 lets such a strain
    # spread without CI; fluctuating F (CV = 0.4) is their persistence case.
    "wild-mutualist": {
        "ci_kill_rate": 0.0,
        "ci_rescue_rate": 1.0,
        "relative_fecundity": 0.95,
        "maternal_transmission_rate": 0.99,
        "relative_survival": 1.0,
        "biotin_provisioning": 0.6,
        "metabolic_cost": 0.03,
        "ovarian_tropism": 1.0,
        "somatic_tropism": 0.2,
        "toxin_state": "degraded",
        "antitoxin_state": "functional",
        "fitness_cv": 0.4,
    },
    # wCfeJ-like CI strain (Driscoll et al. 2020): putative cinAB CI operon,
    # slightly weaker ovarian transmission, stronger somatic tropism and
    # horizontal transfer, persistent under periodic bottlenecks.  Ovarian tropism stays
    # close to 1 because the predicted threshold rises steeply as vertical
    # transmission falls below ~0.8 (Turelli et al. 2022 Eq. 5).
    "colony-ci": {
        "ci_kill_rate": 0.95,
        "ci_rescue_rate": 1.0,
        "relative_fecundity": 0.95,
        "maternal_transmission_rate": 0.99,
        "relative_survival": 0.95,
        "biotin_provisioning": 0.0,
        "metabolic_cost": 0.02,
        "ovarian_tropism": 0.95,
        "somatic_tropism": 1.0,
        "toxin_state": "functional",
        "antitoxin_state": "functional",
        "fitness_cv": 0.2,
        "ci_loss_rate": 0.0001,
        "lgt_rate": 0.001,
        "horizontal_transmission_rate": 0.02,
        "ci_age_decay_rate": 0.01,
        "bottleneck_period": 30,
        "bottleneck_survival": 0.35,
    },
    # Co-infection scenario: wCfeT-like mutualist plus wCfeJ-like CI strain,
    # with occasional lateral transfer and colony bottlenecks (Driscoll et al.
    # 2020 found wCfeT alone in wild fleas but frequent co-infection in
    # laboratory colonies).
    "coinfection": {
        "ci_kill_rate": 0.0,
        "ci_rescue_rate": 1.0,
        "relative_fecundity": 0.95,
        "maternal_transmission_rate": 0.99,
        "relative_survival": 1.0,
        "biotin_provisioning": 0.6,
        "metabolic_cost": 0.03,
        "ovarian_tropism": 1.0,
        "somatic_tropism": 0.2,
        "toxin_state": "degraded",
        "antitoxin_state": "functional",
        "fitness_cv": 0.4,
        "ci_loss_rate": 0.0001,
        "lgt_rate": 0.001,
        "horizontal_transmission_rate": 0.005,
        "founder_strain_count": 2,
        "bottleneck_period": 30,
        "bottleneck_survival": 0.7,
    },
    # wPip-like amplified/polymorphic cid repertoire inside one lineage
    # ("Intra-lineage microevolution of Wolbachia leads to the emergence of
    # new cytoplasmic incompatibility patterns", 2024): several cid-like
    # tandems (amplified, diversifying) plus one monomorphic cin-like tandem.
    # The two halves of the world evolve in isolation for 60 days (local
    # repertoire change) and then meet (secondary contact), reproducing the
    # paper's two-step route to new compatibility types.  Toxin loss always
    # precedes antitoxin loss (Discussion of the same paper).
    "wpip-repertoire": {
        "ci_kill_rate": 0.9,
        "ci_rescue_rate": 1.0,
        "relative_fecundity": 0.95,
        "maternal_transmission_rate": 0.99,
        "relative_survival": 1.0,
        "lock_key_bits": 6,
        "toxin_pairs": 4,
        "cin_modules": 1,
        "module_copies": 2,
        "mutation_rate": 0.001,
        "cif_recombination_rate": 0.002,
        "module_duplication_rate": 0.002,
        "module_deletion_rate": 0.002,
        "antitoxin_loss_rate": 0.001,
        "ci_loss_rate": 0.0002,
        "isolation_days": 60,
    },
    # Martinez et al. (2020, "Life and Death of Selfish Genes", MBE 38:2-15)
    # show that cif genes are gained by horizontal transfer, pseudogenized
    # repeatedly (cifB before cifA) and then lost unless other fitness
    # benefits maintain the infection.  This scenario starts with an
    # amplified two-family repertoire (cid Type I + cin Type IV), observes
    # post-fixation decay for 120 days, and enables the turnover processes
    # measured in the paper: loss, excision, recombination and LGT.
    "cif-turnover": {
        "ci_kill_rate": 0.9,
        "ci_rescue_rate": 1.0,
        "relative_fecundity": 0.95,
        "maternal_transmission_rate": 0.99,
        "relative_survival": 0.95,
        "max_clutches": 3,
        "metabolic_cost": 0.02,
        "toxin_pairs": 2,
        "cin_modules": 1,
        "module_copies": 2,
        "lock_key_bits": 6,
        "mutation_rate": 0.0005,
        "ci_loss_rate": 0.0005,
        "antitoxin_loss_rate": 0.001,
        "pseudogene_excision_rate": 0.001,
        "cif_recombination_rate": 0.001,
        "lgt_rate": 0.001,
        "post_fixation_days": 120,
        "width": 18,
        "height": 18,
        "carrying_capacity": 32,
        "days": 600,
        "display": "never",
    },
    # Beckmann et al. (2021, PNAS 118:e2113271118): wYak-like weak CI from a
    # single CidB DUB-domain hypomorph (V875L, activity ~1/2.4) plus a Type IV
    # cin tandem whose toxin is transgenically inactive (activity 0) while its
    # antitoxin rescue remains intact.  With ci_kill_rate 0.56 (wild-type
    # hatch 0.44) the cid hypomorph gives hatch ~0.765, matching the ~77%
    # hatch reported for CidwMel(V-L) under the weak NGT driver; raising copy
    # number or density restores stronger CI (as with the MTD driver).
    "wyak-hypomorph": {
        "ci_kill_rate": 0.56,
        "ci_rescue_rate": 1.0,
        "relative_fecundity": 1.0,
        "maternal_transmission_rate": 0.99,
        "relative_survival": 0.95,
        "max_clutches": 3,
        "metabolic_cost": 0.02,
        "toxin_pairs": 2,
        "cin_modules": 1,
        "module_types": ["I", "IV"],
        "module_activities": [HYPOMORPH_ACTIVITY_FACTOR, 0.0],
        "lock_key_bits": 6,
        "display": "never",
    },
    # Toxin-first / antitoxin-first origin comparison (Rankin et al. 2012,
    # "The coevolution of toxin and antitoxin genes drives the dynamics of
    # bacterial addiction complexes and intragenomic conflict").  A lone
    # gene must pay the same baseline cost and spread by its direct
    # environmental benefit before recruiting its partner; once complete,
    # normal CI drives fixation.  The values below are the default paired
    # study used by a bare invocation.  Cost, F and transmission are shared
    # by both hypotheses so the only difference is which component exists
    # first.  Environment effects 0.15/0.30 are then mapped onto the
    # hypothesis-specific term.  The study dimensions keep the 12-run
    # default comparison practical.
    "ta-origin": {
        "ci_kill_rate": 0.95,
        "ci_rescue_rate": 1.0,
        "relative_fecundity": 1.0,
        "maternal_transmission_rate": 0.999,
        "relative_survival": 1.0,
        "max_clutches": 3,
        "metabolic_cost": 0.05,
        "migration_rate": 1.0,
        "ta_recruit_rate": 0.02,
        "ta_origin": "both",
        "ta_origin_effects": [0.15, 0.30],
        "width": 18,
        "height": 18,
        "carrying_capacity": 32,
        "days": 1600,
        "repeats": 3,
        "display": "never",
    },
}

# Overrides for additional founder strains in multi-strain presets.  Traits
# not listed inherit the primary preset configuration.
PRESET_SECONDARY_STRAINS: dict[str, dict[str, object]] = {
    "coinfection": {
        "ci_kill_rate": 0.95,
        "ci_rescue_rate": 1.0,
        "relative_fecundity": 0.95,
        "maternal_transmission_rate": 0.99,
        "relative_survival": 0.95,
        "biotin_provisioning": 0.0,
        "metabolic_cost": 0.02,
        "ovarian_tropism": 0.95,
        "somatic_tropism": 1.0,
        "toxin_state": "functional",
        "antitoxin_state": "functional",
    },
}
DEFAULT_PRESET = "ta-origin"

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


# Stable lineage IDs let the JSON diagnostics follow strains through
# co-infection, mutation, CI loss and lateral transfer.  The counter is reset
# at the start of every experiment so seeded runs stay reproducible.
_STRAIN_ID_COUNTER = 0


def _reset_strain_ids() -> None:
    global _STRAIN_ID_COUNTER
    _STRAIN_ID_COUNTER = 0


def _next_strain_id() -> int:
    global _STRAIN_ID_COUNTER
    _STRAIN_ID_COUNTER += 1
    return _STRAIN_ID_COUNTER


def _note_strain_id(strain_id: int) -> None:
    """Advance the lineage counter past an externally assigned strain id."""
    global _STRAIN_ID_COUNTER
    if strain_id > _STRAIN_ID_COUNTER:
        _STRAIN_ID_COUNTER = strain_id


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


# ---------------------------------------------------------------------------
# Wolbachia
# ---------------------------------------------------------------------------


class CifModule:
    """One toxin-antitoxin tandem (a ``cifB``/``cifA``-like pair) in a repertoire.

    The 2024 study "Intra-lineage microevolution of Wolbachia leads to the
    emergence of new cytoplasmic incompatibility patterns" found that cidA
    and cidB variants are *always located within tandems* and that a strain's
    full set of variants (its "cid repertoire") determines which males it can
    rescue.  A ``CifModule`` is one such tandem, so a strain carries a list of
    them instead of a single flat pair:

    ``toxin`` / ``antitoxin``
        Lock-and-key specificity bit vectors (the lock-and-key abstraction of
        the TA model; "From Wolbachia genomics to phenotype ... multiplicity of
        compatibility types", 2022; "Crystal Structures of Wolbachia CidA and
        CidB ...", 2022).  They start cognate, then diverge by recombination.

    ``toxin_state`` / ``antitoxin_state``
        ``"functional"``, ``"degraded"`` or ``"absent"`` for each locus
        independently, because toxins degrade first and an antitoxin can only
        be lost afterwards (2024 Discussion).

    ``copies``
        Amplification of the tandem.  Extra copies raise toxin dosage (the 2024
        paper reports cidB copy-number differences between lines); antitoxin
        copy number did not correlate with hatch rate there, so it does not
        change rescue.

    ``family``
        ``"cid"`` (amplified, polymorphic) or ``"cin"`` (always monomorphic in
        wPip, 2024); cin modules never mutate, recombine or amplify.

    ``cif_type``
        Phylogenetic Type I-V of the tandem (Martinez et al. 2020, "Life and
        Death of Selfish Genes", MBE 38:2-15).  Type I is the cid-like
        deubiquitinase clade, Types II-IV are the conserved cin-like
        PD-(D/E)XK nuclease clade, and Type V is a divergent assemblage with
        diverse accessory domains.  Recombination is restricted to modules of
        the same Type because the paper found 82/83 recombination events
        within a Type and none between Types.

    ``activity``
        Per-module catalytic efficiency, default 1.0.  A single hypomorphic
        mutation in the toxin catalytic domain multiplies this by
        ``HYPOMORPH_ACTIVITY_FACTOR`` (~1/2.4), calibrated to the CidB V875L
        DUB-domain mutation that reduced deubiquitylation efficiency ~2.4-fold
        and transgenic CI strength ~2.6-fold (Beckmann et al. 2021, PNAS
        118:e2113271118).  Unlike a degraded/truncated toxin, a hypomorph can
        be partly compensated by higher copy number or density; rescue via its
        antitoxin is unaffected.
    """

    __slots__ = (
        "toxin",
        "antitoxin",
        "toxin_state",
        "antitoxin_state",
        "copies",
        "family",
        "cif_type",
        "activity",
    )

    def __init__(
        self,
        toxin: list[int] | None = None,
        antitoxin: list[int] | None = None,
        toxin_state: str = "functional",
        antitoxin_state: str = "functional",
        copies: int = 1,
        family: str = "cid",
        cif_type: str = "I",
        activity: float = 1.0,
    ) -> None:
        if cif_type not in CIF_TYPES:
            raise ValueError(f"cif_type must be one of {', '.join(CIF_TYPES)}.")
        self.toxin = [] if toxin is None else toxin
        self.antitoxin = [] if antitoxin is None else antitoxin
        self.toxin_state = toxin_state
        self.antitoxin_state = antitoxin_state
        self.copies = copies
        self.family = family
        self.cif_type = cif_type
        self.activity = _clamp(float(activity), 0.0, 1.0)

    @property
    def mechanism(self) -> str:
        """Catalytic mechanism inferred from the cif Type (Martinez 2020)."""
        return _CIF_TYPE_MECHANISMS.get(self.cif_type, "diverse")

    def copy(self) -> "CifModule":
        clone = CifModule.__new__(CifModule)
        clone.toxin = self.toxin.copy()
        clone.antitoxin = self.antitoxin.copy()
        clone.toxin_state = self.toxin_state
        clone.antitoxin_state = self.antitoxin_state
        clone.copies = self.copies
        clone.family = self.family
        clone.cif_type = self.cif_type
        clone.activity = self.activity
        return clone

    def describe(self) -> dict:
        """JSON-friendly module description for ``strainMetadata``."""
        return {
            "toxin": list(self.toxin),
            "antitoxin": list(self.antitoxin),
            "toxinState": self.toxin_state,
            "antitoxinState": self.antitoxin_state,
            "copies": self.copies,
            "family": self.family,
            "type": self.cif_type,
            "mechanism": self.mechanism,
            "activity": self.activity,
        }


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
        if _rand() < mutation_rate and cid_modules:
            clone._ensure_own_modules()
            cid_modules = [m for m in clone.modules if m.family != "cin"]
            if len(cid_modules) > 1:
                module = cid_modules[int(_rand() * len(cid_modules))]
            else:
                module = cid_modules[0]
            if module.copies > 1 and len(clone.modules) < MAX_MODULES:
                module.copies -= 1
                module = module.copy()
                module.copies = 1
                clone.modules.append(module)
            bit_index = int(_rand() * len(module.toxin))
            module.toxin[bit_index] ^= 1
            module.antitoxin[bit_index] ^= 1
            events.append("mutation")

        # 2. Quantitative traits, in the historical RNG order so existing
        #    seeded tests and runs are unchanged.
        mutated_trait = False
        for attr, low, high, weight in _CORE_MUTABLE_TRAITS:
            if _rand() < min(1.0, mutation_rate * weight):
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
                if _rand() < min(1.0, mutation_rate * weight):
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
            if _rand() < ci_loss_rate:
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
            if _rand() < hypomorph_rate:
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
            modules[int(_rand() * len(modules))]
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
        if antitoxin_loss_rate > 0.0 and _rand() < antitoxin_loss_rate:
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
            if _rand() < recombination_rate:
                clone._ensure_own_modules()
                cid_modules = [m for m in clone.modules if m.family != "cin"]
                first = int(_rand() * len(cid_modules))
                recipient = cid_modules[first]
                partners = [
                    m
                    for m in cid_modules
                    if m is not recipient and m.cif_type == recipient.cif_type
                ]
                if partners:
                    donor = partners[int(_rand() * len(partners))]
                    use_toxin = _rand() < 0.5
                    target = recipient.toxin if use_toxin else recipient.antitoxin
                    source = donor.toxin if use_toxin else donor.antitoxin
                    if len(target) >= 2:
                        cut = 1 + int(_rand() * (len(target) - 1))
                        chimera = target[:cut] + source[cut:]
                        if chimera != target:
                            target[:] = chimera
                            events.append("recombination")

        # Amplification (extra tandem copy, raising toxin dosage) and loss of
        # a copy or of a whole tandem; at least one module always remains.
        if duplication_rate > 0.0 and cid_modules and _rand() < duplication_rate:
            clone._ensure_own_modules()
            cid_modules = [m for m in clone.modules if m.family != "cin"]
            module = self._pick_module(cid_modules)
            if module.copies < MAX_MODULE_COPIES:
                module.copies += 1
                events.append("duplication")
        if deletion_rate > 0.0 and cid_modules and _rand() < deletion_rate:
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
            if degraded and _rand() < excision_rate:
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
        if recruit_rate > 0.0 and _rand() < recruit_rate:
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


# ---------------------------------------------------------------------------
# Insects
# ---------------------------------------------------------------------------


class Insect:
    """A mosquito host.  ``sex`` is 0 for female and 1 for male.

    ``baseline_fecundity`` is an infection-independent host quality drawn
    uniformly from [0, 1] for founders and inherited as the average of the two
    parents for offspring.  It is deliberately separate from the *Wolbachia*
    relative fecundity ``F`` so that pathogen effects are not confounded with
    heritable host condition.  The expected egg count of an uninfected female
    is ``100 * baseline_fecundity``; an infected female's expected egg count
    is multiplied by her strain's ``relative_fecundity`` in ``reproduce``.

    Infection status is assigned in ``reproduce`` when an egg is created; the
    constructor never performs a second, hidden inheritance draw.
    """

    __slots__ = (
        "sex",
        "_infections",
        "_antidotes",
        "baseline_fecundity",
        "x",
        "y",
        "initial_x",
        "initial_y",
        "age",
        "breeding_cooldown",
        "clutches",
        "blood",
        "breeding_successes",
    )

    def __init__(
        self,
        dad: "Insect | None" = None,
        mom: "Insect | None" = None,
        params: "ExperimentParams | None" = None,
    ) -> None:
        # 0 = female, 1 = male.
        rand = _rand
        self.sex = 1 if rand() >= 0.5 else 0
        # Co-infection is represented as a list of Wolbachia strains.  The
        # ``strains`` property below keeps the old single-strain API working:
        # getter returns the primary strain, setter replaces the infection.
        self._infections = []

        # Haploid host chromosomal CI-antidote repertoire (Driscoll et al.
        # 2020 found *two* divergent CI-like antidotes in the cat flea genome;
        # Rankin et al. 2012 chromosomal resistance).  The first entry is the
        # primary allele exposed as ``host_antidote``; an empty list means no
        # host antidote is carried.  Each entry is a lock-and-key bit vector.
        self._antidotes = []

        # Host quality / baseline fecundity.  Founders draw a fresh random
        # value; offspring inherit the average of their parents' baseline
        # quality.  background/notes/2026_03_31.md notes that not every child
        # is exactly the parental average, so --host-inheritance-noise adds
        # stochastic quantitative-genetic variation around the midparent
        # value (default 0 preserves previous behavior and RNG order).
        self.baseline_fecundity = rand()
        if dad is not None and mom is not None:
            self.baseline_fecundity = (
                dad.baseline_fecundity + mom.baseline_fecundity
            ) / 2.0
            if params is not None:
                inheritance_noise = params.host_inheritance_noise
                if inheritance_noise > 0.0:
                    self.baseline_fecundity = _clamp(
                        self.baseline_fecundity
                        + (2.0 * rand() - 1.0) * inheritance_noise,
                        0.0,
                        1.0,
                    )
            # Host antidote repertoires are inherited whole from either
            # parent.  When both carry one we choose one at random; this
            # haploid simplification still lets resistance spread through both
            # sexes as in Rankin et al.'s (2012) chromosomal-resistance model.
            mother_alleles = mom._antidotes
            father_alleles = dad._antidotes
            if mother_alleles or father_alleles:
                if mother_alleles and father_alleles:
                    alleles = (
                        mother_alleles if rand() < 0.5 else father_alleles
                    )
                else:
                    alleles = mother_alleles or father_alleles
                antidotes = [list(allele) for allele in alleles]
                self._antidotes = antidotes
                if (
                    params is not None
                    and params.mutation_rate > 0.0
                    and rand() < params.mutation_rate
                ):
                    if len(antidotes) > 1:
                        allele = antidotes[int(rand() * len(antidotes))]
                    else:
                        allele = antidotes[0]
                    allele[int(rand() * len(allele))] ^= 1

        # Position is assigned by the world or by the parent's cell.
        self.x = 0
        self.y = 0
        self.initial_x = 0
        self.initial_y = 0

        # Life-cycle state.  Mosquitoes mature after 14 days; females become
        # eligible to lay eggs in a water cell once ``breeding_cooldown`` is
        # zero and they have acquired a blood meal.
        self.age = 0
        self.breeding_cooldown = 0
        self.clutches = 0
        self.blood = 0
        # Number of viable offspring produced in the most recent brood.
        self.breeding_successes = 0.0

    @property
    def strains(self) -> Wolbachia | None:
        """Primary infecting strain, kept for single-strain compatibility."""
        return self._infections[0] if self._infections else None

    @strains.setter
    def strains(self, value: Wolbachia | None) -> None:
        self._infections = [] if value is None else [value]

    @property
    def host_antidote(self) -> list[int] | None:
        """Primary host antidote allele (``None`` when the host has none)."""
        return self._antidotes[0] if self._antidotes else None

    @host_antidote.setter
    def host_antidote(self, value: list[int] | None) -> None:
        self._antidotes = [] if value is None else [value]

    def capture_antidote(self, bits: list[int]) -> bool:
        """Add a laterally captured antidote variant to the host repertoire.

        Driscoll et al. (2020) found two divergent CI-like antidote genes
        acquired from different *Wolbachia* in one host genome; repeated
        captures of distinct variants build such a repertoire (up to
        ``MAX_HOST_ANTIDOTES``).  Returns ``True`` if a new variant was added.
        """
        if len(self._antidotes) >= MAX_HOST_ANTIDOTES or any(
            allele == bits for allele in self._antidotes
        ):
            return False
        self._antidotes.append(list(bits))
        return True

    def has_strain(self, strain_id: int) -> bool:
        return any(
            getattr(existing, "strain_id", 0) == strain_id
            for existing in self._infections
        )

    def introduce_infection(
        self,
        params: "ExperimentParams",
        template: "Wolbachia | None" = None,
        allow_additional: bool = False,
    ) -> None:
        """Infect a host with a clone of ``template`` (or a fresh strain).

        ``allow_additional`` permits adding a second founder strain during
        multi-strain co-infection setup; duplicate lineage ids are ignored.
        If no template is supplied, a fresh random-specificity strain is
        created from ``params``.
        """
        if self._infections and not allow_additional:
            return
        if template is not None:
            new_strain = template.binary_fission(0.0)
        else:
            new_strain = Wolbachia(params)
        if self.has_strain(getattr(new_strain, "strain_id", 0)):
            return
        self._infections.append(new_strain)

    def can_traverse_cell(self, x: int, y: int, world: "World") -> bool:
        if world.map[y][x].terrain_type == "mountain":
            return _rand() < 0.25
        return True

    def move_to_cell(
        self, x: int, y: int, original_x: int, original_y: int, world: "World"
    ) -> bool:
        # Staying put does not require a traversal check.
        if x == original_x and y == original_y:
            self.x = x
            self.y = y
            return True

        # Isolation barrier for the two-step "local change, then secondary
        # contact" scenario ("Intra-lineage microevolution of Wolbachia ...",
        # 2024): west and east halves cannot exchange insects while it is up.
        barrier_x = world.barrier_x
        if (
            barrier_x is not None
            and world.barrier_active
            and (original_x < barrier_x) != (x < barrier_x)
        ):
            return False

        world_map = world.map
        if world_map[y][x].terrain_type == "mountain" and _rand() >= 0.25:
            return False

        world_map[original_y][original_x].insects.remove(self)
        world_map[y][x].insects.append(self)
        self.x = x
        self.y = y
        return True

    def migrate(self, world: "World", migration_rate: float = 1.0) -> None:
        """Move/feed/seek water for one day.

        ``migration_rate`` is the probability an insect performs its normal
        daily movement pass; the default 1.0 leaves RNG consumption unchanged.
        Lower values model spatially
        structured or low-dispersal populations (Rankin et al. 2012;
        Turelli et al. 2022).
        """
        rand = _rand
        if migration_rate < 1.0 and rand() >= migration_rate:
            return
        original_x = self.x
        original_y = self.y
        x = original_x
        y = original_y
        grid = world.map
        terrain_type = grid[y][x].terrain_type
        move = self.move_to_cell

        # If we still need blood, make sure we're over land.
        if self.breeding_cooldown < 1 and self.blood < 1:
            if terrain_type == "water":
                nearest_land = world.nearest_land[y][x]
                if nearest_land:
                    target = nearest_land[int(rand() * len(nearest_land))]
                    dx = target[0] - x
                    dy = target[1] - y
                    next_x = x
                    next_y = y
                    if abs(dx) > abs(dy):
                        if dx > 0:
                            next_x += 1
                        else:
                            next_x -= 1
                    else:
                        if dy > 0:
                            next_y += 1
                        else:
                            next_y -= 1
                    if move(next_x, next_y, original_x, original_y, world):
                        return
            else:
                # Already on land: drink blood.
                self.blood = 1

        # If ready to breed, blood-fed, and not in water, head to water.
        if (
            self.breeding_cooldown < 1
            and self.blood > 0
            and terrain_type != "water"
        ):
            nearest_water = world.nearest_water[y][x]
            if nearest_water:
                target = nearest_water[int(rand() * len(nearest_water))]
                dx = target[0] - x
                dy = target[1] - y
                next_x = x
                next_y = y
                if abs(dx) > abs(dy):
                    if dx > 0:
                        next_x += 1
                    else:
                        next_x -= 1
                else:
                    if dy > 0:
                        next_y += 1
                    else:
                        next_y -= 1
                if move(next_x, next_y, original_x, original_y, world):
                    return

        neighbors = world.neighbors[y][x]

        # Move to a neighbouring cell with fewer (or equal) insects.
        best_population = len(grid[y][x].insects)
        best_cells = []
        for neighbor in neighbors:
            population = len(neighbor[2].insects)
            if population <= best_population:
                if population < best_population:
                    best_cells = []
                best_population = population
                best_cells.append(neighbor)
        if best_cells:
            chosen = best_cells[int(rand() * len(best_cells))]
            new_x, new_y = chosen[0], chosen[1]
            if new_x == original_x and new_y == original_y:
                return
            if move(new_x, new_y, original_x, original_y, world):
                return

        # If not breeding (and the density move was blocked), move randomly.
        if self.breeding_cooldown > 0 and neighbors:
            chosen = neighbors[int(rand() * len(neighbors))]
            new_x, new_y = chosen[0], chosen[1]
            if new_x != original_x or new_y != original_y:
                move(new_x, new_y, original_x, original_y, world)

    def age_up(
        self,
        world: "World",
        experiment: "Experiment",
        params: "ExperimentParams | None" = None,
    ) -> None:
        """Advance age/cooldown and apply age-specific mortality.

        Fine (1978) defines ``beta`` as the relative survival of infected
        versus uninfected individuals.  Both classes therefore experience the
        same baseline mortality here.

        The baseline daily mortality probabilities after maturation are 0.25
        for males and 0.025 for females.  For an infected strain with
        ``relative_survival = beta``, daily survival is adjusted to

            s_infected = s_baseline * beta ** baseline_mortality

        so that over the expected adult lifespan ``1 / baseline_mortality``
        days, cumulative survival of infected insects is exactly ``beta``
        times that of uninfected insects.  This maps Fine's relative survival
        onto an overlapping-generation, daily-mortality simulation without
        applying ``beta`` once per day (which would compound excessively).

        ``host_survival_coupling`` (background/notes/2026_03_31.md) optionally
        links host baseline quality to mortality: high-quality hosts survive
        better and low-quality hosts worse.  Its default is 0.0 so previous
        behavior and RNG consumption are unchanged.
        """
        age = self.age + 1
        self.age = age
        if age > 14 and self.breeding_cooldown > 0:
            self.breeding_cooldown -= 1

        # Only mature insects experience adult mortality.
        if age <= 14:
            return

        sex = self.sex
        if sex == 1:
            baseline_mortality = 0.25  # males: mean adult life ~4 days
        elif sex == 0:
            baseline_mortality = 0.025  # females: mean adult life ~40 days
        else:
            return

        mortality = baseline_mortality
        coupling = params.host_survival_coupling if params is not None else 0.0
        if coupling > 0.0:
            # Quality 0.5 is neutral; extremes shift mortality by at most
            # +/- 50% at coupling 1, avoiding immortality at quality 1.
            multiplier = 1.0 - coupling * (self.baseline_fecundity - 0.5)
            if multiplier < 0.25:
                multiplier = 0.25
            elif multiplier > 1.75:
                multiplier = 1.75
            mortality = baseline_mortality * multiplier
            if mortality < 0.0:
                mortality = 0.0
            elif mortality > 0.95:
                mortality = 0.95

        daily_survival = 1.0 - mortality
        infections = self._infections
        if infections:
            # Co-infection combines the survival effects multiplicatively;
            # for one strain this is exactly Fine's beta.
            beta = 1.0
            for strain in infections:
                beta *= strain.relative_survival
            # See the docstring above for why the hazard is scaled by m.
            daily_survival *= beta ** mortality
        if daily_survival < 0.0:
            daily_survival = 0.0
        elif daily_survival > 1.0:
            daily_survival = 1.0

        if _rand() < (1.0 - daily_survival):
            self._die(world, experiment)

    def _die(self, world: "World", experiment: "Experiment") -> None:
        world.map[self.y][self.x].insects.remove(self)
        # Record migration pattern compactly as (initial x, initial y,
        # final x, final y); serialized to JSON on output.
        patterns = experiment.migration_patterns
        patterns.append(self.initial_x)
        patterns.append(self.initial_y)
        patterns.append(self.x)
        patterns.append(self.y)

    def reproduce(
        self,
        mate: "Insect",
        world: "World",
        params: "ExperimentParams",
        experiment: "Experiment | None" = None,
        day: int = 0,
    ) -> None:
        """Lay one brood with multi-strain co-infection and host antidotes.

        Extends Turelli's (1994) single-strain cross table as follows:

        1. **Fecundity.** Each carried strain contributes its condition-
           dependent relative fecundity (Fine's alpha / Turelli's F).  A
           biotin-provisioning mutualist (wCfeT-like, Driscoll et al. 2020)
           gains more in resource-poor cells, and Turelli et al.'s (2022)
           fluctuating F multiplies the effect for that day.  Host antidote
           cost (Rankin et al. 2012) reduces the brood.

        2. **Independent maternal transmission.** Each strain is transmitted
           with probability ``d_i * ovarian_tropism_i``; eggs can inherit zero,
           one or several strains, and co-infection frequencies follow from
           the independent draws.

        3. **Generalized CI rescue.** A male expresses every carried
           functional toxin.  An egg rescues a toxin if any inherited strain
           has a matching functional antitoxin, or if the mother carries a
           matching host chromosomal antidote (Driscoll et al. 2020).  The
           survival factors for multiple unmatched male toxins multiply, the
           multi-strain extension of Turelli's ``H_ij``.  CI strength reflects
           somatic tropism, male age and optional temperature (Turelli et al.
           2022).

        4. **Offspring and diagnostics.** Surviving offspring inherit clones
           of the strains in their egg (with optional mutation / CI loss /
           repertoire rearrangement); brood counts and strain-pair/host-
           genotype hatch rates are recorded.

        5. **Repertoire-level CI.** Toxins act per tandem (``CifModule``),
           with copy-number dosage, optional 2x1 gating, a host antidote
           repertoire, intracellular-density scaling and orphan-toxin costs,
           following "Intra-lineage microevolution of Wolbachia ..." (2024),
           Beckmann et al. (2023), Turelli (1994) and the 2021 density/
           autophagy study.  Developmental curing and laboratory paternal
           transmission are applied to surviving offspring (Turelli 1994).
        """
        if mate is None:
            return
        # background/notes/2026_03_31.md: most mosquitoes produce only one or
        # two clutches and a practical maximum of three.  --max-clutches
        # (default 3) caps reproduction per female; a value <= 0 disables the
        # cap.  --cooldown-jitter optionally adds noise to the 4-day
        # refractory period without changing RNG use at the default 0.
        max_clutches = int(params.max_clutches)
        if max_clutches > 0 and self.clutches >= max_clutches:
            return
        cooldown = 4
        jitter = int(params.cooldown_jitter)
        if jitter > 0:
            cooldown = max(1, cooldown + int((2.0 * _rand() - 1.0) * jitter))
        self.breeding_cooldown = cooldown
        self.clutches += 1
        mom = self
        dad = mate
        mom_strains = list(mom._infections)
        dad_strains = list(dad._infections)
        cell = world.map[self.y][self.x]
        fitness_factor = (
            experiment.current_fitness_factor
            if experiment is not None
            else 1.0
        )

        eggs = self._brood_egg_count(
            mom_strains, mom, cell, params, fitness_factor
        )
        category = ("I" if mom_strains else "U") + (
            "I" if dad_strains else "U"
        )
        group_counts = self._transmission_groups(mom_strains, eggs, params)

        cell_insects = cell.insects
        curing_rate = params.developmental_curing_rate
        paternal_rate = params.paternal_transmission_rate
        surviving_total = 0
        surviving_groups: list[tuple[list[Wolbachia], int]] = []
        for key, count in group_counts.items():
            if count <= 0:
                continue
            egg_strains = [mom_strains[index] for index in key]
            hatch = self._hatch_probability(
                dad_strains,
                egg_strains,
                mom._antidotes,
                dad,
                day,
                cell,
                params,
            )
            surviving = _binomial(count, hatch)
            surviving_total += surviving
            surviving_groups.append((egg_strains, surviving))
            if experiment is not None:
                self._record_strain_pair_stats(
                    experiment,
                    mom_strains,
                    dad_strains,
                    len(mom._antidotes),
                    count,
                    surviving,
                )

        create_offspring = self._create_offspring
        x = self.x
        y = self.y
        for egg_strains, surviving in surviving_groups:
            if surviving <= 0:
                continue
            if (
                curing_rate <= 0.0
                and paternal_rate <= 0.0
                and len(egg_strains) <= 1
            ):
                if egg_strains:
                    source_strain = egg_strains[0]
                    binary_fission = source_strain.binary_fission
                    mutation_rate = params.mutation_rate
                    ci_loss_rate = params.ci_loss_rate
                    register = (
                        experiment.register_strain
                        if experiment is not None
                        else None
                    )
                    for _ in range(surviving):
                        child = Insect(dad, mom, params)
                        child_strain = binary_fission(
                            mutation_rate,
                            ci_loss_rate=ci_loss_rate,
                            experiment=experiment,
                            params=params,
                            day=day,
                        )
                        child._infections.append(child_strain)
                        if register is not None:
                            register(child_strain)
                        cell_insects.append(child)
                        child.x = x
                        child.y = y
                        child.initial_x = x
                        child.initial_y = y
                else:
                    for _ in range(surviving):
                        child = Insect(dad, mom, params)
                        cell_insects.append(child)
                        child.x = x
                        child.y = y
                        child.initial_x = x
                        child.initial_y = y
            else:
                for _ in range(surviving):
                    create_offspring(
                        cell_insects,
                        dad,
                        dad_strains,
                        egg_strains,
                        params,
                        experiment,
                        day,
                        curing_rate,
                        paternal_rate,
                    )

        # --- 4. Record cross-type diagnostics -----------------------------
        # Kept per brood (not per egg group) so the original UU/UI/IU/II
        # statistics retain their single-strain interpretation.
        if experiment is not None:
            stats = experiment.cross_type_stats[category]
            stats[0] += eggs
            stats[1] += surviving_total

        self.breeding_successes = float(surviving_total)
        mate.breeding_successes = float(surviving_total)

    @staticmethod
    def _brood_egg_count(
        mom_strains: list[Wolbachia],
        mom: "Insect",
        cell: "MapCell",
        params: "ExperimentParams",
        fitness_factor: float,
    ) -> int:
        """Potential brood size after condition-dependent F and antidote cost."""
        eggs = max(round(100.0 * mom.baseline_fecundity), 0)
        if mom_strains:
            fecundity_multiplier = 1.0
            for strain in mom_strains:
                fecundity_multiplier *= strain.effective_relative_fecundity(
                    cell, params, fitness_factor
                )
            eggs = max(round(eggs * fecundity_multiplier), 0)
        # Each carried host antidote costs fecundity (Rankin et al. 2012).
        if mom._antidotes:
            cost = _clamp(params.host_antidote_cost, 0.0, 1.0)
            eggs = max(round(eggs * (1.0 - cost) ** len(mom._antidotes)), 0)
        return eggs

    @staticmethod
    def _transmission_groups(
        mom_strains: list[Wolbachia], eggs: int, params: "ExperimentParams"
    ) -> dict[tuple[int, ...], int]:
        """Group eggs by the exact subset of maternal strains they inherit."""
        group_counts: dict[tuple[int, ...], int] = {}
        if eggs <= 0:
            return group_counts
        if len(mom_strains) == 1:
            count = _binomial(
                eggs, mom_strains[0].effective_transmission(params)
            )
            if count > 0:
                group_counts[(0,)] = count
            if eggs - count > 0:
                group_counts[()] = eggs - count
        elif not mom_strains:
            group_counts[()] = eggs
        else:
            egg_sets: list[set[int]] = []
            for strain in mom_strains:
                count = _binomial(eggs, strain.effective_transmission(params))
                if count <= 0:
                    indices: set[int] = set()
                elif count >= eggs:
                    indices = set(range(eggs))
                else:
                    indices = set(random.sample(range(eggs), count))
                egg_sets.append(indices)
            for egg_index in range(eggs):
                key = tuple(
                    strain_index
                    for strain_index, indices in enumerate(egg_sets)
                    if egg_index in indices
                )
                group_counts[key] = group_counts.get(key, 0) + 1
        return group_counts

    @staticmethod
    def _hatch_probability(
        dad_strains: list[Wolbachia],
        egg_strains: list[Wolbachia],
        host_antidotes: list[list[int]],
        dad: "Insect",
        day: int,
        cell: "MapCell",
        params: "ExperimentParams",
    ) -> float:
        """Hatch probability for an egg carrying ``egg_strains``."""
        if not dad_strains:
            return 1.0
        hatch = 1.0
        for father_strain in dad_strains:
            # Strain-level kill includes somatic tropism, male-age decay,
            # temperature (Turelli et al. 2022), intracellular density
            # (Turelli 1994), toxin localisation and strain-level enzymatic
            # efficiency (Beckmann et al. 2021, 2023); defaults equal
            # Turelli's constant s_h.
            kill = father_strain.effective_ci_kill_rate(dad, day, cell, params)
            if kill <= 0.0:
                continue
            # Each toxin-antitoxin tandem is an independent specificity lock
            # (background/notes/2026_01_20.md; Beckmann et al. 2023;
            # "Intra-lineage microevolution ...", 2024 repertoires).
            for module in father_strain.modules:
                if module.toxin_state != "functional":
                    continue
                # 2x1 model: sterility needs both cifA and cifB in the male,
                # so a tandem without a working antitoxin is inert (Beckmann
                # et al. 2023; "Molecular models of CI ...", 2022).
                if (
                    params.ci_model == "2x1"
                    and module.antitoxin_state != "functional"
                ):
                    continue
                # Per-module catalytic activity captures single-mutation
                # hypomorphs (Beckmann et al. 2021, PNAS 118:e2113271118:
                # CidB V875L reduces DUB efficiency ~2.4-fold and CI strength
                # ~2.6-fold).  Extra tandem copies then raise toxin dosage
                # with saturating returns, so higher copy number or density
                # can partly compensate a hypomorph while a degradation/
                # truncation (toxin_state != "functional") cannot be rescued.
                effective_kill = _clamp(
                    kill * _clamp(module.activity, 0.0, 1.0), 0.0, 1.0
                )
                if effective_kill <= 0.0:
                    continue
                module_kill = 1.0 - (1.0 - effective_kill) ** module.copies
                # An egg rescues the module if any host antidote (Driscoll
                # et al. 2020) or any carried strain antitoxin matches,
                # weighted by that strain's rescue rate and binding affinity
                # (background/notes/2024-08-08.md).  A broader antitoxin
                # repertoire rescues more toxins ("a greater diversity in the
                # cidA repertoire enables the rescue of a wider range of
                # toxins", 2024).
                rescue = 0.0
                for host_antidote in host_antidotes:
                    rescue = max(
                        rescue, _host_antidote_match(host_antidote, module.toxin)
                    )
                for egg_strain in egg_strains:
                    binding = _clamp(
                        getattr(
                            egg_strain,
                            "binding_affinity",
                            DEFAULT_BINDING_AFFINITY,
                        ),
                        0.0,
                        MAX_BINDING_AFFINITY,
                    )
                    for egg_module in egg_strain.modules:
                        if egg_module.antitoxin_state != "functional":
                            continue
                        compatibility = _bit_match_fraction(
                            module.toxin, egg_module.antitoxin
                        )
                        if compatibility > 0.0:
                            strain_rescue = _clamp(
                                getattr(egg_strain, "ci_rescue_rate", 0.0)
                                * binding
                                * compatibility,
                                0.0,
                                1.0,
                            )
                            rescue = max(rescue, strain_rescue)
                hatch *= _clamp(1.0 - module_kill * (1.0 - rescue), 0.0, 1.0)
        return _clamp(hatch, 0.0, 1.0)

    @staticmethod
    def _record_strain_pair_stats(
        experiment: "Experiment",
        mom_strains: list[Wolbachia],
        dad_strains: list[Wolbachia],
        antidote_count: int,
        count: int,
        surviving: int,
    ) -> None:
        """Accumulate per strain-pair/host-antidote hatch diagnostics."""
        mom_label = (
            "+".join(str(getattr(s, "strain_id", 0)) for s in mom_strains)
            or "U"
        )
        dad_label = (
            "+".join(str(getattr(s, "strain_id", 0)) for s in dad_strains)
            or "U"
        )
        pair_key = f"{mom_label}x{dad_label}|A{antidote_count}"
        pair_stats = experiment.strain_pair_stats.get(pair_key)
        if pair_stats is None:
            pair_stats = [0.0, 0.0]
            experiment.strain_pair_stats[pair_key] = pair_stats
        pair_stats[0] += count
        pair_stats[1] += surviving

    def _create_offspring(
        self,
        cell_insects: list["Insect"],
        dad: "Insect",
        dad_strains: list[Wolbachia],
        egg_strains: list[Wolbachia],
        params: "ExperimentParams",
        experiment: "Experiment | None",
        day: int,
        curing_rate: float,
        paternal_rate: float,
    ) -> None:
        """Create one surviving offspring inheriting strains with mutation."""
        child = Insect(dad, self, params)
        infections = child._infections
        if egg_strains:
            if curing_rate <= 0.0 and len(egg_strains) == 1:
                source_strain = egg_strains[0]
                child_strain = source_strain.binary_fission(
                    params.mutation_rate,
                    ci_loss_rate=params.ci_loss_rate,
                    experiment=experiment,
                    params=params,
                    day=day,
                )
                infections.append(child_strain)
                if experiment is not None:
                    experiment.register_strain(child_strain)
            else:
                for source_strain in egg_strains:
                    # Developmental curing: some infected larvae lose their
                    # infection during development, one explanation for
                    # uninfected individuals in mostly infected populations
                    # (Turelli 1994, citing Turelli et al. 1992).
                    if curing_rate > 0.0 and _rand() < curing_rate:
                        continue
                    child_strain = source_strain.binary_fission(
                        params.mutation_rate,
                        ci_loss_rate=params.ci_loss_rate,
                        experiment=experiment,
                        params=params,
                        day=day,
                    )
                    infections.append(child_strain)
                    if experiment is not None:
                        experiment.register_strain(child_strain)
        # Laboratory-only paternal transmission; absent in nature (Turelli
        # 1994 notes it happens in the lab but not in the field), default 0.
        if paternal_rate > 0.0:
            for father_strain in dad_strains:
                if (
                    not child.has_strain(father_strain.strain_id)
                    and _rand() < paternal_rate
                ):
                    paternal_strain = father_strain.binary_fission(0.0)
                    infections.append(paternal_strain)
                    if experiment is not None:
                        experiment.register_strain(paternal_strain)
        cell_insects.append(child)
        x = self.x
        y = self.y
        child.x = x
        child.y = y
        child.initial_x = x
        child.initial_y = y


# ---------------------------------------------------------------------------
# World
# ---------------------------------------------------------------------------


class MapCell:
    __slots__ = (
        "x",
        "y",
        "terrain_type",
        "nitrogen_in_environment",
        "amino_acids_to_analogues_ratio",
        "insects",
    )

    def __init__(self) -> None:
        self.x = 0
        self.y = 0
        self.terrain_type = "grass"
        # Resource fields used by condition-dependent biotin provisioning
        # and thermal microclimate.
        self.nitrogen_in_environment = _rand()
        self.amino_acids_to_analogues_ratio = _rand()
        self.insects: list[Insect] = []


_TERRAIN_CACHE: dict[tuple, tuple[list, list]] = {}


def _nearest_lists(terrain: list[list[str]]):
    """Precompute nearest water/land cells for every cell (terrain is static)."""
    key = tuple(tuple(row) for row in terrain)
    cached = _TERRAIN_CACHE.get(key)
    if cached is not None:
        return cached

    height = len(terrain)
    width = len(terrain[0])
    water_cells = []
    land_cells = []
    for y in range(height):
        row = terrain[y]
        for x in range(width):
            if row[x] == "water":
                water_cells.append((x, y))
            else:
                land_cells.append((x, y))

    nearest_water: list[list[list[tuple[int, int]]]] = [
        [[] for _ in range(width)] for _ in range(height)
    ]
    nearest_land: list[list[list[tuple[int, int]]]] = [
        [[] for _ in range(width)] for _ in range(height)
    ]
    max_distance = width + height
    for y in range(height):
        row = terrain[y]
        for x in range(width):
            targets = land_cells if row[x] == "water" else water_cells
            if not targets:
                continue
            best_distance = max_distance
            best: list[tuple[int, int]] = []
            for tx, ty in targets:
                distance = abs(x - tx) + abs(y - ty)
                if distance <= best_distance:
                    if distance < best_distance:
                        best = []
                    best_distance = distance
                    best.append((tx, ty))
            if row[x] == "water":
                nearest_land[y][x] = best
            else:
                nearest_water[y][x] = best

    result = (nearest_water, nearest_land)
    _TERRAIN_CACHE[key] = result
    return result


class World:
    def __init__(
        self, width: int, height: int, terrain: list[list[str]] | None = None
    ) -> None:
        self.width = width
        self.height = height
        # Optional vertical isolation barrier (x index of the first eastern
        # column) toggled by the engine for the secondary-contact scenario.
        self.barrier_x: int | None = None
        self.barrier_active = False
        self.map: list[list[MapCell]] = [
            [MapCell() for _ in range(width)] for _ in range(height)
        ]
        for y in range(height):
            row = self.map[y]
            for x in range(width):
                row[x].x = x
                row[x].y = y

        if terrain is not None:
            for y in range(height):
                row = self.map[y]
                terrain_row = terrain[y]
                for x in range(width):
                    cell = row[x]
                    terrain_type = terrain_row[x]
                    if terrain_type not in ("grass", "water", "mountain"):
                        terrain_type = "grass"
                    cell.terrain_type = terrain_type
            self.terrain = [
                [
                    (t if t in ("grass", "water", "mountain") else "grass")
                    for t in row
                ]
                for row in terrain
            ]
        else:
            self.terrain = [["grass"] * width for _ in range(height)]

        self.nearest_water, self.nearest_land = _nearest_lists(self.terrain)
        self.neighbors = [
            [
                [
                    (nx, ny, self.map[ny][nx])
                    for dy in (-1, 0, 1)
                    for ny in (y + dy,)
                    if 0 <= ny < height
                    for dx in (-1, 0, 1)
                    for nx in (x + dx,)
                    if 0 <= nx < width
                ]
                for x in range(width)
            ]
            for y in range(height)
        ]

    def populate(self, carrying_capacity: int) -> None:
        for y in range(self.height):
            row = self.map[y]
            for x in range(self.width):
                cell_insects = row[x].insects
                for _ in range(carrying_capacity):
                    insect = Insect()
                    insect.age = int(_rand() * 14)
                    insect.breeding_cooldown = int(_rand() * 4)
                    insect.x = x
                    insect.y = y
                    insect.initial_x = x
                    insect.initial_y = y
                    cell_insects.append(insect)

    def flatten_insects(self) -> list[Insect]:
        insects: list[Insect] = []
        for row in self.map:
            for cell in row:
                insects.extend(cell.insects)
        return insects


# ---------------------------------------------------------------------------
# Terrain generation
# ---------------------------------------------------------------------------


def _paint_line(
    pixels: list[list[str]], x0: int, y0: int, x1: int, y1: int, color: str
) -> None:
    dx = abs(x1 - x0)
    dy = abs(y1 - y0)
    sx = 1 if x0 < x1 else -1
    sy = 1 if y0 < y1 else -1
    err = dx - dy
    while True:
        pixels[y0][x0] = color
        if x0 == x1 and y0 == y1:
            break
        e2 = 2 * err
        if e2 > -dy:
            err -= dy
            x0 += sx
        if e2 < dx:
            err += dx
            y0 += sy


def generate_terrain(width: int = 36, height: int = 36) -> list[list[str]]:
    """Generate a random terrain map using the default terrain rules."""
    pixels = [["grass" for _ in range(width)] for _ in range(height)]
    for y in range(height):
        for x in range(width):
            if _rand() < 0.0625:
                pixels[y][x] = "water"

    edge_points = [
        (0, int(_rand() * height)),
        (int(_rand() * width), 0),
        (width - 1, int(_rand() * height)),
        (int(_rand() * width), height - 1),
    ]
    first_index = int(_rand() * len(edge_points))
    p1 = edge_points[first_index]
    p2 = edge_points[(first_index + 2) % len(edge_points)]
    _paint_line(pixels, p1[0], p1[1], p2[0], p2[1], "mountain")
    return pixels


_COLOR_TO_TERRAIN = {
    "ForestGreen": "grass",
    "DarkTurquoise": "water",
    "SaddleBrown": "mountain",
    "forestgreen": "grass",
    "darkturquoise": "water",
    "saddlebrown": "mountain",
}


def load_terrain(path: str, width: int, height: int) -> list[list[str]]:
    with open(path, "r", encoding="utf-8") as handle:
        data = json.load(handle)
    if not isinstance(data, list) or len(data) != height or not all(
        isinstance(row, list) and len(row) == width for row in data
    ):
        raise ValueError(
            f"Terrain file must be a {height}x{width} JSON matrix "
            "with one terrain entry per cell."
        )
    terrain: list[list[str]] = []
    for row in data:
        converted_row = []
        for value in row:
            if value in ("grass", "water", "mountain"):
                converted_row.append(value)
            else:
                converted_row.append(_COLOR_TO_TERRAIN.get(value, "grass"))
        terrain.append(converted_row)
    return terrain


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


class Experiment:
    """Recorded parameter set, time series and diagnostics for one run.

    The JSON fields include the core series (``infectionRatio``,
    ``migrationPatterns``, etc.) and the variables needed to compare a
    run with Fine (1978) and Turelli (1994):

    * sex-specific prevalence series;
    * average infected-strain F, d, s_h, rescue and beta over time;
    * cumulative egg/survival counts for each mother-father cross type
      (``UU``, ``UI``, ``IU``, ``II``);
    * analytically predicted threshold and stable equilibrium;
    * per-strain frequency, co-infection, host antidote, CI loss/LGT/horizontal
      transfer, local relatedness and effective female population size
      diagnostics for the Turelli et al. (2022), Driscoll et al. (2020) and
      Rankin et al. (2012) extensions.
    """

    __slots__ = (
        "start_time",
        "infected_males_at_start",
        "infected_females_at_start",
        "ci_kill_rate",
        "ci_rescue_rate",
        "relative_fecundity",
        "maternal_transmission_rate",
        "relative_survival",
        "preset",
        "scenario_parameters",
        "predicted_threshold",
        "predicted_equilibrium",
        "infection_ratio",
        "male_infection_ratio",
        "female_infection_ratio",
        "reproductive_success_over_time",
        "average_relative_fecundity_over_time",
        "average_maternal_transmission_over_time",
        "average_ci_kill_rate_over_time",
        "average_effective_ci_kill_rate_over_time",
        "average_ci_rescue_rate_over_time",
        "average_relative_survival_over_time",
        "strain_metadata",
        "_registered_strain_ids",
        "strain_frequency_over_time",
        "coinfection_frequency_over_time",
        "host_antidote_frequency_over_time",
        "local_relatedness_over_time",
        "female_census_over_time",
        "strain_pair_stats",
        "ci_loss_events",
        "lgt_events",
        "horizontal_transfer_events",
        "bottleneck_events",
        "current_fitness_factor",
        "fixation_reached_day",
        "lineage_events",
        "repertoire_events",
        "cif_loss_order",
        "repertoire_series",
        "secondary_contact_day",
        "ta_origin_hypothesis",
        "ta_origin_effect",
        "recruitment_events",
        "recruitment_day",
        "final_strain_counts",
        "final_population_size",
        "cross_type_stats",
        "migration_patterns",
        "simulation_length",
        "stop_reason",
        "lean_diagnostics",
        "final_complete_carriers",
        "final_functional_ci_carriers",
    )

    def __init__(
        self,
        infected_male_percent: float,
        infected_female_percent: float,
        ci_kill_rate: float,
        ci_rescue_rate: float,
        relative_fecundity: float,
        maternal_transmission_rate: float,
        relative_survival: float,
    ) -> None:
        self.start_time = datetime.now(timezone.utc)
        self.infected_males_at_start = infected_male_percent
        self.infected_females_at_start = infected_female_percent
        self.ci_kill_rate = ci_kill_rate
        self.ci_rescue_rate = ci_rescue_rate
        self.relative_fecundity = relative_fecundity
        self.maternal_transmission_rate = maternal_transmission_rate
        self.relative_survival = relative_survival
        self.preset = ""
        self.scenario_parameters: dict[str, object] = {}

        # Analytical Fine/Turelli expectations for the initial strain
        # parameters.  These are filled in by the CLI runner using
        # ``turelli_equilibria``; None means no polymorphic equilibrium.
        self.predicted_threshold: float | None = None
        self.predicted_equilibrium: float | None = None

        # Time series recorded once per simulated day (before that day's
        # births/deaths).
        self.infection_ratio: list[float] = []
        self.male_infection_ratio: list[float] = []
        self.female_infection_ratio: list[float] = []
        self.reproductive_success_over_time: list[float] = []
        self.average_relative_fecundity_over_time: list[float] = []
        self.average_maternal_transmission_over_time: list[float] = []
        self.average_ci_kill_rate_over_time: list[float] = []
        self.average_effective_ci_kill_rate_over_time: list[float] = []
        self.average_ci_rescue_rate_over_time: list[float] = []
        self.average_relative_survival_over_time: list[float] = []

        # Real-world extension diagnostics (Turelli et al. 2022; Driscoll et
        # al. 2020; Rankin et al. 2012).
        self.strain_metadata: dict[str, dict] = {}
        self._registered_strain_ids: set[int] = set()
        self.strain_frequency_over_time: list[dict[str, float]] = []
        self.coinfection_frequency_over_time: list[float] = []
        self.host_antidote_frequency_over_time: list[float] = []
        self.local_relatedness_over_time: list[float] = []
        self.female_census_over_time: list[int] = []
        self.strain_pair_stats: dict[str, list[float]] = {}
        self.ci_loss_events = 0
        self.lgt_events = 0
        self.horizontal_transfer_events = 0
        self.bottleneck_events = 0
        self.current_fitness_factor = 1.0
        # Post-fixation / lineage / mutation-summary state
        # (background/notes/2024-08-08.md; background/notes/2026_01_20.md).
        self.fixation_reached_day: int | None = None
        self.lineage_events: list[dict] = []
        # Counts of repertoire rearrangements (2024 microevolution; 2023
        # multicopy reconstruction) and per-day repertoire statistics.
        self.repertoire_events: dict[str, int] = {
            "recombination": 0,
            "duplication": 0,
            "deletion": 0,
            "antitoxin_loss": 0,
            "excision": 0,
            "hypomorph": 0,
        }
        # Martinez et al. (2020): cifB pseudogenizes before cifA.  Count the
        # order in which each module first loses a functional locus.
        self.cif_loss_order: dict[str, int] = {
            "cifB_first": 0,
            "cifA_first": 0,
        }
        self.repertoire_series: dict[str, list[float]] = {
            "meanModulesPerStrain": [],
            "meanCopiesPerStrain": [],
            "distinctToxinVariants": [],
            "distinctAntitoxinVariants": [],
            "meanDensity": [],
            "meanToxinActivity": [],
        }
        self.secondary_contact_day: int | None = None
        # Origin-study diagnostics (Rankin et al. 2012).  ``recruitment_day``
        # is the first day any solo lineage completed its TA complex.
        self.ta_origin_hypothesis = "none"
        self.ta_origin_effect = 0.0
        self.recruitment_events = 0
        self.recruitment_day: int | None = None
        self.final_strain_counts: dict[int, int] = {}
        self.final_population_size = 0

        # Accumulate [eggs laid, surviving offspring] per cross category.
        # The first letter is the mother's status (U/I), the second the
        # father's status; e.g. "UI" is an infected male x uninfected female.
        self.cross_type_stats: dict[str, list[float]] = {
            category: [0.0, 0.0] for category in ("UU", "UI", "IU", "II")
        }

        # Flat array of (initial x, initial y, final x, final y) per death.
        self.migration_patterns = array("H")
        self.simulation_length = 0
        self.stop_reason = ""
        self.lean_diagnostics = False
        self.final_complete_carriers = 0
        self.final_functional_ci_carriers = 0

    def register_strain(
        self, strain: Wolbachia, origin: str | None = None
    ) -> None:
        """Record a strain lineage's traits once for JSON diagnostics.

        ``origin`` is ``"founder"`` for seeded strains and ``"mutation"``,
        ``"ci_loss"``, ``"mutation+ci_loss"`` or ``"lgt"`` for lineage splits
        tracked by ``parentStrainId`` (background/notes/2026_01_20.md).
        """
        if self.lean_diagnostics:
            return
        strain_id = strain.strain_id
        registered = self._registered_strain_ids
        if strain_id in registered:
            return
        _note_strain_id(strain_id)
        key = f"strain-{strain_id}"
        parent_strain_id = strain.parent_strain_id
        if origin is None:
            origin = "founder" if parent_strain_id is None else "descendant"
        strain._primary()
        additional_pairs = strain.additional_pairs
        self.strain_metadata[key] = {
            "strainId": strain_id,
            "parentStrainId": parent_strain_id,
            "origin": origin,
            "toxin": list(strain.toxin),
            "antitoxin": list(strain.antitoxin),
            "additionalToxinPairs": [
                {"toxin": list(toxin), "antitoxin": list(antitoxin)}
                for toxin, antitoxin in additional_pairs
            ],
            "toxinPairs": 1 + len(additional_pairs),
            # Full repertoire with per-module states, copy numbers and family
            # ("Intra-lineage microevolution ...", 2024).
            "modules": [module.describe() for module in strain.modules],
            "totalCopies": strain.total_copies(),
            "taPhase": strain.ta_phase,
            "taOriginHypothesis": strain.ta_origin_hypothesis,
            "bindingAffinity": strain.binding_affinity,
            "toxinState": strain.toxin_state,
            "antitoxinState": strain.antitoxin_state,
            "density": strain.density,
            "autophagySensitivity": strain.autophagy_sensitivity,
            "toxinLocalization": strain.toxin_localization,
            "toxinEnzymaticActivity": strain.toxin_enzymatic_activity,
            "relativeFecundity": strain.relative_fecundity,
            "maternalTransmissionRate": strain.maternal_transmission_rate,
            "relativeSurvival": strain.relative_survival,
            "ciKillRate": strain.ci_kill_rate,
            "ciRescueRate": strain.ci_rescue_rate,
            "biotinProvisioning": strain.biotin_provisioning,
            "metabolicCost": strain.metabolic_cost,
            "ovarianTropism": strain.ovarian_tropism,
            "somaticTropism": strain.somatic_tropism,
        }
        registered.add(strain_id)

    def cross_stats_json(self) -> dict:
        """Convert accumulated cross counts into JSON-friendly diagnostics."""
        result: dict[str, dict] = {}
        for category, (eggs, survivors) in self.cross_type_stats.items():
            result[category] = {
                "eggs": eggs,
                "survivingOffspring": survivors,
                "hatchRate": (survivors / eggs) if eggs > 0 else None,
            }
        return result

    def strain_cross_stats_json(self) -> dict:
        """Convert per-strain-pair / host-genotype hatch diagnostics."""
        result: dict[str, dict] = {}
        for key, (eggs, survivors) in self.strain_pair_stats.items():
            result[key] = {
                "eggs": eggs,
                "survivingOffspring": survivors,
                "hatchRate": (survivors / eggs) if eggs > 0 else None,
            }
        return result

    def effective_female_population_size(self) -> float | None:
        """Harmonic-mean adult female census (sensitive to bottlenecks).

        This is a census-based approximation to the effective female size N
        used in Turelli et al.'s (2022) Wright-Fisher transition matrix; it
        does not estimate coalescent N_e.
        """
        censuses = [count for count in self.female_census_over_time if count > 0]
        if not censuses:
            return None
        return len(censuses) / sum(1.0 / count for count in censuses)

    def lineage_tree_json(self) -> list[dict]:
        """Derive a parent/children lineage tree from ``strainMetadata``.

        Requested in background/notes/2026_01_20.md ("phylogenetic tree of
        locks and keys/variants/strains").  Strain IDs are already assigned
        in ``Wolbachia.binary_fission`` / LGT; this method adds no state and
        simply nests the recorded parent links.
        """
        nodes: dict[int, dict] = {}
        for key in sorted(
            self.strain_metadata,
            key=lambda name: self.strain_metadata[name].get("strainId", 0),
        ):
            metadata = self.strain_metadata[key]
            strain_id = metadata.get("strainId", 0)
            nodes[strain_id] = {
                "strainId": strain_id,
                "parentStrainId": metadata.get("parentStrainId"),
                "origin": metadata.get("origin"),
                "children": [],
            }
        roots: list[dict] = []
        for strain_id in sorted(nodes):
            node = nodes[strain_id]
            parent_id = node["parentStrainId"]
            if parent_id is not None and parent_id in nodes and parent_id != strain_id:
                nodes[parent_id]["children"].append(node)
            else:
                roots.append(node)
        return roots

    def strain_summary_json(self) -> dict[str, dict]:
        """Per-strain final frequency and mutation-trait summary.

        Answers the background/notes/2026_01_20.md request for final
        statistics on mutated parameters and population percentages.
        """
        result: dict[str, dict] = {}
        total = self.final_population_size
        for key in sorted(
            self.strain_metadata,
            key=lambda name: self.strain_metadata[name].get("strainId", 0),
        ):
            metadata = self.strain_metadata[key]
            strain_id = metadata.get("strainId", 0)
            carriers = self.final_strain_counts.get(strain_id, 0)
            frequency_series = [
                frame.get(key, 0.0) for frame in self.strain_frequency_over_time
            ]
            frequency_stats = _series_stats(frequency_series)
            result[key] = {
                **metadata,
                "finalCarriers": carriers,
                "finalFrequency": (carriers / total) if total else 0.0,
                "meanFrequencyOverTime": frequency_stats["mean"],
                "stdFrequencyOverTime": frequency_stats["std"],
            }
        return result

    def final_ci_functional_frequency(self) -> float:
        """Fraction of final hosts whose strain still has a functional CI pair.

        Unlike ``completeFinalFrequency`` (which only requires a recruited
        ``taPhase == "complex"`` lineage), this excludes descendants whose
        toxin and/or antitoxin has since pseudogenized (Martinez et al. 2020,
        "Life and Death of Selfish Genes", MBE 38:2-15), so post-fixation
        cif decay is visible in origin-study output.
        """
        total = self.final_population_size
        if total <= 0:
            return 0.0
        functional = 0
        for strain_id, count in self.final_strain_counts.items():
            metadata = self.strain_metadata.get(f"strain-{strain_id}")
            if not metadata or metadata.get("taPhase") != "complex":
                continue
            modules = metadata.get("modules", [])
            has_toxin = any(
                module.get("toxinState") == "functional" for module in modules
            )
            has_antitoxin = any(
                module.get("antitoxinState") == "functional"
                for module in modules
            )
            if has_toxin and has_antitoxin:
                functional += count
        return functional / total

    def cif_repertoire_summary_json(self) -> dict[str, object]:
        """Repertoire state counts and CI-functional carrier fraction.

        Classifies every recorded lineage's modules as intact, rescue-only
        (toxin pseudogenized first, Martinez et al. 2020), orphan-toxin or
        pseudogene, complementing the per-lineage ``modules`` metadata, and
        adds the final functional-CI carrier frequency.
        """
        counts = {
            "intact": 0,
            "rescueOnly": 0,
            "orphanToxin": 0,
            "pseudogene": 0,
        }
        activity_sum = 0.0
        activity_count = 0
        for metadata in self.strain_metadata.values():
            for module in metadata.get("modules", []):
                activity_sum += float(module.get("activity", 1.0))
                activity_count += 1
                toxin = module.get("toxinState") == "functional"
                antitoxin = module.get("antitoxinState") == "functional"
                if toxin and antitoxin:
                    counts["intact"] += 1
                elif antitoxin:
                    counts["rescueOnly"] += 1
                elif toxin:
                    counts["orphanToxin"] += 1
                else:
                    counts["pseudogene"] += 1
        counts["meanModuleActivity"] = (
            activity_sum / activity_count if activity_count else 0.0
        )
        counts["finalFunctionalCiFrequency"] = (
            self.final_ci_functional_frequency()
        )
        return counts

    def trait_summary_json(self) -> dict[str, dict]:
        """Mean/std/min/max/final summary of the average-trait time series."""
        series = {
            "relativeFecundity": self.average_relative_fecundity_over_time,
            "maternalTransmission": self.average_maternal_transmission_over_time,
            "ciKillRate": self.average_ci_kill_rate_over_time,
            "effectiveCiKillRate": self.average_effective_ci_kill_rate_over_time,
            "ciRescueRate": self.average_ci_rescue_rate_over_time,
            "relativeSurvival": self.average_relative_survival_over_time,
        }
        return {name: _series_stats(values) for name, values in series.items()}

    def trend_summary_json(self) -> dict[str, float | int | None]:
        """Post-run fixation-curve and oscillation diagnostics.

        Supports the handwritten 2026-08-04 short-term task ("can we replicate
        fixation in population?" / "impacts on fixation curve") and the
        2024-08-08 question about post-fixation periodicity.
        """
        prevalence_stats = _series_stats(self.infection_ratio)
        ci_kill_stats = _series_stats(self.average_ci_kill_rate_over_time)
        effective_ci_stats = _series_stats(
            self.average_effective_ci_kill_rate_over_time
        )
        return {
            "daysRecorded": len(self.infection_ratio),
            "prevalenceMean": prevalence_stats["mean"],
            "prevalenceStd": prevalence_stats["std"],
            "prevalenceMin": prevalence_stats["min"],
            "prevalenceMax": prevalence_stats["max"],
            "prevalenceFinal": prevalence_stats["final"],
            "ciKillMean": ci_kill_stats["mean"],
            "ciKillStd": ci_kill_stats["std"],
            "ciKillFinal": ci_kill_stats["final"],
            "effectiveCiKillMean": effective_ci_stats["mean"],
            "effectiveCiKillFinal": effective_ci_stats["final"],
            "oscillationPeriodEstimate": _estimate_oscillation_period(
                self.infection_ratio
            ),
            "ciKillOscillationPeriodEstimate": _estimate_oscillation_period(
                self.average_ci_kill_rate_over_time
            ),
        }

    def to_json_dict(self) -> dict:
        """Return the header portion of the experiment record.

        ``migrationPatterns`` is deliberately omitted here and streamed by
        ``write_experiment_json`` because it can contain millions of entries.
        """
        relatedness_series = self.local_relatedness_over_time
        relatedness_summary = (
            sum(relatedness_series) / len(relatedness_series)
            if relatedness_series
            else None
        )
        return {
            "startTime": self.start_time.isoformat(timespec="milliseconds").replace(
                "+00:00", "Z"
            ),
            "preset": self.preset,
            "scenarioParameters": self.scenario_parameters,
            "infectedMalesAtStart": self.infected_males_at_start,
            "infectedFemalesAtStart": self.infected_females_at_start,
            "ciKillRate": self.ci_kill_rate,
            "ciRescueRate": self.ci_rescue_rate,
            "relativeFecundity": self.relative_fecundity,
            "maternalTransmissionRate": self.maternal_transmission_rate,
            "maternalLeakage": 1.0 - self.maternal_transmission_rate,
            "relativeSurvival": self.relative_survival,
            "incompatibleHatchRate": 1.0 - self.ci_kill_rate,
            "predictedThreshold": self.predicted_threshold,
            "predictedEquilibrium": self.predicted_equilibrium,
            "simulationLength": self.simulation_length,
            "stopReason": self.stop_reason,
            "infectionRatio": self.infection_ratio,
            "maleInfectionRatio": self.male_infection_ratio,
            "femaleInfectionRatio": self.female_infection_ratio,
            "reproductiveSuccessOverTime": self.reproductive_success_over_time,
            "averageRelativeFecundityOverTime": (
                self.average_relative_fecundity_over_time
            ),
            "averageMaternalTransmissionOverTime": (
                self.average_maternal_transmission_over_time
            ),
            "averageCiKillRateOverTime": self.average_ci_kill_rate_over_time,
            "averageEffectiveCiKillRateOverTime": (
                self.average_effective_ci_kill_rate_over_time
            ),
            "averageCiRescueRateOverTime": self.average_ci_rescue_rate_over_time,
            "averageRelativeSurvivalOverTime": (
                self.average_relative_survival_over_time
            ),
            "strainMetadata": self.strain_metadata,
            "strainFrequencyOverTime": self.strain_frequency_over_time,
            "coinfectionFrequencyOverTime": self.coinfection_frequency_over_time,
            "hostAntidoteFrequencyOverTime": self.host_antidote_frequency_over_time,
            "localRelatednessOverTime": relatedness_series,
            "localRelatedness": relatedness_summary,
            "effectiveFemalePopulationSize": (
                self.effective_female_population_size()
            ),
            "ciLossEvents": self.ci_loss_events,
            "lgtEvents": self.lgt_events,
            "horizontalTransferEvents": self.horizontal_transfer_events,
            "bottleneckEvents": self.bottleneck_events,
            "fixationReachedDay": self.fixation_reached_day,
            "finalPopulationSize": self.final_population_size,
            "lineageEvents": self.lineage_events,
            "repertoireEvents": self.repertoire_events,
            "cifLossOrder": self.cif_loss_order,
            "cifRepertoireSummary": self.cif_repertoire_summary_json(),
            "repertoireOverTime": self.repertoire_series,
            "secondaryContactDay": self.secondary_contact_day,
            "taOrigin": self.ta_origin_hypothesis,
            "taOriginEffect": self.ta_origin_effect,
            "recruitmentEvents": self.recruitment_events,
            "recruitmentDay": self.recruitment_day,
            "lineageTree": self.lineage_tree_json(),
            "strainSummary": self.strain_summary_json(),
            "traitSummary": self.trait_summary_json(),
            "trendSummary": self.trend_summary_json(),
            "crossTypeStats": self.cross_stats_json(),
            "strainCrossTypeStats": self.strain_cross_stats_json(),
        }


def _iter_migration_json(patterns: array):
    length = len(patterns)
    for i in range(0, length, 4):
        yield (
            '{"initialLocation":{"x":%d,"y":%d},'
            '"finalLocation":{"x":%d,"y":%d}}'
            % (patterns[i], patterns[i + 1], patterns[i + 2], patterns[i + 3])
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
        chunk: list[str] = []
        total = len(patterns) // 4
        for index, item in enumerate(_iter_migration_json(patterns)):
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


# ---------------------------------------------------------------------------
# Simulation engine
# ---------------------------------------------------------------------------


def k_tournament_with_replacement(eligible_males: list[Insect], k: int = 3):
    """Select a male by tournament among his host baseline quality.

    This is an *optional* sexual-selection mode; the default Fine/Turelli
    mating model is random mating (``--mating-mode random``).  When enabled,
    ``k`` males are sampled with replacement and the one with the highest
    ``baseline_fecundity`` wins (ties broken randomly).  Wolbachia traits do
    not enter this score directly, so any effect of infection on male mating
    success comes only through host baseline quality.
    """
    valid_males = [
        male
        for male in eligible_males
        if male is not None and math.isfinite(male.baseline_fecundity)
    ]
    if not valid_males:
        return None

    selected = [valid_males[int(_rand() * len(valid_males))] for _ in range(k)]
    selected.sort(key=lambda male: male.baseline_fecundity, reverse=True)

    top_quality = selected[0].baseline_fecundity
    top_males = [
        male for male in selected if male.baseline_fecundity == top_quality
    ]
    if not top_males:
        return selected[0] or None
    return top_males[int(_rand() * len(top_males))]


class SimulationEngine:
    """Runs one experiment on a fresh world.

    The daily cycle is: insects migrate, mature females
    on water cells mate and lay eggs, insects age and may die, and cells are
    trimmed to carrying capacity.  In addition to the Fine (1978) / Turelli
    (1994) single-strain rules, the engine implements the real-world
    extensions from Turelli et al. (2022), Driscoll et al. (2020) and Rankin
    et al. (2012): multi-strain founders and co-infection, host antidotes,
    condition-dependent F, CI loss/LGT/horizontal transfer, bottlenecks,
    migration control and a well-mixed finite-population mode.
    """

    def __init__(
        self,
        terrain: list[list[str]],
        carrying_capacity: int,
        experiment: Experiment,
        params: ExperimentParams,
        mating_mode: str = "random",
        population_control: str = "random",
        fixation_threshold: float = DEFAULT_FIXATION_THRESHOLD,
        fixation_window: int = DEFAULT_FIXATION_WINDOW,
    ) -> None:
        self.width = len(terrain[0])
        self.height = len(terrain)
        self.terrain = terrain
        self.carrying_capacity = carrying_capacity
        self.experiment = experiment
        self.params = params
        self.days = DEFAULT_DAYS
        self.experiment_label = ""
        # "random" = random mating among mature males in the cell (Turelli/
        # Fine assumption); "tournament" = optional sexual selection.
        self.mating_mode = mating_mode
        # "random" = neutral density regulation (recommended for comparing to
        # the analytical models); "fitness" = keep the highest baseline
        # quality insects in each cell.
        self.population_control = population_control
        # Fixation definition: prevalence must stay at or above the threshold
        # for ``fixation_window`` consecutive simulated days.
        self.fixation_threshold = fixation_threshold
        self.fixation_window = fixation_window

    def _select_mate(self, eligible_males: list[Insect]):
        """Pick one mature male according to the configured mating mode."""
        if not eligible_males:
            return None
        if self.mating_mode == "tournament":
            return k_tournament_with_replacement(eligible_males, 3)
        # Random mating as assumed in Fine (1978) and Turelli (1994).
        return eligible_males[int(_rand() * len(eligible_males))]

    def _trim_cell(self, cell_insects: list[Insect]) -> None:
        """Apply carrying-capacity regulation to one grid cell.

        ``random`` is the neutral default used for model validation.  It
        prevents carrying capacity from acting as an additional infection
        fitness term (fecundity selection is already represented by egg
        production).  ``fitness`` keeps the *highest* baseline-fecundity hosts.
        """
        if len(cell_insects) <= self.carrying_capacity:
            return
        if self.population_control == "fitness":
            cell_insects.sort(key=lambda m: m.baseline_fecundity, reverse=True)
        else:
            _shuffle(cell_insects)
        del cell_insects[self.carrying_capacity :]

    def _fitness_factor(self, day: int) -> float:
        """Daily shared environmental factor on infected-female F.

        Turelli et al. (2022) model fluctuating fitness with a lognormal
        multiplier (CV about 0.4 in their persistence analysis).  A seasonal
        sine component is also available for predictable environmental
        heterogeneity.  With the default CV=0 and amplitude=0 this returns
        exactly 1.0 without consuming RNG.
        """
        params = self.params
        factor = 1.0
        cv = params.fitness_cv
        if cv > 0.0:
            sigma = math.sqrt(math.log(1.0 + cv * cv))
            factor = math.exp(random.gauss(-0.5 * sigma * sigma, sigma))
        amplitude = params.seasonal_amplitude
        if amplitude > 0.0:
            period = max(1.0, params.seasonal_period)
            factor *= max(
                0.0,
                1.0 + amplitude * math.sin(2.0 * math.pi * day / period),
            )
        return factor

    def _local_relatedness(self, world: World) -> float:
        """Local strain-sharing probability per cell (Rankin's r analogue).

        For each cell with at least two infected hosts, compute the
        probability that a random pair of infected hosts shares a strain,
        then pool across cells.  This is a diagnostic approximation to the
        local relatedness ``r`` that governs whether a CI/toxin-antidote
        strategy can invade (Rankin et al. 2012, inequality 2.3); pairs
        sharing more than one strain are counted once per shared strain.
        """
        shared = 0
        total_pairs = 0
        for row in world.map:
            for cell in row:
                counts: dict[int, int] = {}
                count_hosts = 0
                for host in cell.insects:
                    infections = host._infections
                    if not infections:
                        continue
                    count_hosts += 1
                    if len(infections) == 1:
                        strain_id = infections[0].strain_id
                        counts[strain_id] = counts.get(strain_id, 0) + 1
                    else:
                        for strain_id in {s.strain_id for s in infections}:
                            counts[strain_id] = counts.get(strain_id, 0) + 1
                if count_hosts < 2:
                    continue
                shared += sum(count * (count - 1) for count in counts.values())
                total_pairs += count_hosts * (count_hosts - 1)
        return shared / total_pairs if total_pairs else 0.0

    def _apply_horizontal_and_lgt(self, world: World, day: int) -> None:
        """Apply low-rate horizontal transfer and lateral gene transfer.

        Driscoll et al. (2020) show that somatic wCfeJ-like strains may move
        horizontally between hosts, and that CI-like modules and BOOM loci
        move via mobile genetic elements; Turelli et al. (2022) note that
        CI-causing loci can convert between CI and non-CI lineages.  Both
        processes are skipped entirely at the default rates of 0, so the
        Fine/Turelli presets keep their original dynamics.  The cell loop is
        kept here so the RNG order of horizontal transfer followed by LGT is
        identical to the single-pass implementation.
        """
        horizontal_rate = self.params.horizontal_transmission_rate
        lgt_rate = self.params.lgt_rate
        if horizontal_rate <= 0.0 and lgt_rate <= 0.0:
            return

        for row in world.map:
            for cell in row:
                insects = cell.insects
                if not insects:
                    continue
                if horizontal_rate > 0.0:
                    self._horizontal_transmission_cell(insects, horizontal_rate)
                if lgt_rate > 0.0:
                    self._apply_lgt_cell(insects, lgt_rate)

    def _horizontal_transmission_cell(
        self, insects: list[Insect], horizontal_rate: float
    ) -> None:
        """Move clones of somatic-tropic strains to uninfected co-located hosts."""
        experiment = self.experiment
        donors: list[tuple[Wolbachia, float]] = []
        for host in insects:
            for strain in host._infections:
                transfer_rate = horizontal_rate * _clamp(
                    getattr(strain, "somatic_tropism", 1.0), 0.0, 1.0
                )
                if transfer_rate > 0.0:
                    donors.append((strain, transfer_rate))
        if not donors:
            return
        # Dense colonies have more host-to-host contacts.
        density = _clamp(
            len(insects) / max(1, self.carrying_capacity), 0.0, 1.0
        )
        for host in list(insects):
            if host._infections:
                continue
            donor, transfer_rate = donors[int(_rand() * len(donors))]
            if _rand() < _clamp(transfer_rate * density, 0.0, 1.0):
                clone = donor.binary_fission(0.0)
                host._infections.append(clone)
                experiment.register_strain(clone)
                experiment.horizontal_transfer_events += 1

    def _apply_lgt_cell(self, insects: list[Insect], lgt_rate: float) -> None:
        """Apply lateral transfer and host-antidote capture within one cell."""
        experiment = self.experiment
        for host in insects:
            if len(host._infections) < 2:
                continue
            if _rand() >= lgt_rate:
                continue
            count = len(host._infections)
            donor_index = int(_rand() * count)
            other_index = (
                donor_index + 1 + int(_rand() * (count - 1))
            ) % count
            donor = host._infections[donor_index]
            recipient = host._infections[other_index]

            # Host chromosomal antidote capture models the C. felis CI-like
            # antidote genes in Driscoll et al. (2020) and the chromosomal
            # resistance of Rankin et al. (2012); repeated captures of
            # distinct toxin variants build a host antidote repertoire.
            donor_module = next(
                (m for m in donor.modules if m.toxin_state == "functional"),
                None,
            )
            if donor_module is not None and host.capture_antidote(
                donor_module.toxin
            ):
                experiment.lgt_events += 1

            # Transfer an INTACT toxin-antitoxin tandem into a daughter of
            # the recipient strain, creating a new lineage.  Martinez et al.
            # (2020) found cif genes are overwhelmingly present as syntenic
            # cifA-cifB pairs (115/129 cifA copies), are frequently moved
            # between Wolbachia by WO prophages, and that pseudogenized copies
            # are rarely horizontally transmitted.  So only a tandem with
            # functional toxin and antitoxin is an eligible donor; a
            # pseudogenized tandem is not used as a fallback.  A degraded-toxin
            # slot in the recipient is replaced first (re-acquiring CI after
            # loss, Turelli et al. 2022); otherwise the repertoire grows,
            # replacing a random tandem only at the size cap.
            intact_module = next(
                (
                    m
                    for m in donor.modules
                    if m.toxin_state == "functional"
                    and m.antitoxin_state == "functional"
                ),
                None,
            )
            if intact_module is None:
                continue
            transfer = recipient.binary_fission(0.0)
            transfer._ensure_own_modules()
            incoming = intact_module.copy()
            slot = next(
                (
                    i
                    for i, m in enumerate(transfer.modules)
                    if m.toxin_state != "functional"
                ),
                None,
            )
            if slot is not None:
                transfer.modules[slot] = incoming
            elif len(transfer.modules) < MAX_MODULES:
                transfer.modules.append(incoming)
            else:
                transfer.modules[
                    int(_rand() * len(transfer.modules))
                ] = incoming
            transfer.ci_kill_rate = max(
                transfer.ci_kill_rate, getattr(donor, "ci_kill_rate", 0.0)
            )
            transfer.ci_rescue_rate = max(
                transfer.ci_rescue_rate, getattr(donor, "ci_rescue_rate", 0.0)
            )
            _note_strain_id(getattr(recipient, "strain_id", 0))
            _note_strain_id(getattr(donor, "strain_id", 0))
            transfer.strain_id = _next_strain_id()
            transfer.parent_strain_id = getattr(recipient, "strain_id", 0)
            host._infections[other_index] = transfer
            if not experiment.lean_diagnostics:
                experiment.register_strain(transfer, origin="lgt")
                experiment.lineage_events.append(
                    {
                        "parentStrainId": transfer.parent_strain_id,
                        "childStrainId": transfer.strain_id,
                        "event": "lgt",
                    }
                )
            experiment.lgt_events += 1

    def _apply_bottleneck(self, world: World) -> None:
        """Randomly thin each cell to model colony bottlenecks.

        Driscoll et al. (2020) found wCfeT/wCfeJ co-infection mainly in
        laboratory colonies, where periodic bottlenecks can let a CI-like
        strain persist; wild populations are larger and more stable.
        """
        survival = _clamp(
            self.params.bottleneck_survival, 0.0, 1.0
        )
        for row in world.map:
            for cell in row:
                insects = cell.insects
                if not insects:
                    continue
                keep = int(round(len(insects) * survival))
                if keep < len(insects):
                    _shuffle(insects)
                    del insects[keep:]
        self.experiment.bottleneck_events += 1

    def _well_mixed_regulate(
        self, world: World, all_insects: list[Insect]
    ) -> list[Insect]:
        """Global carrying-capacity trimming and uniform redistribution.

        Provides a single-deme comparison with Turelli et al.'s (2022)
        finite-N Wright-Fisher model instead of per-cell spatial regulation.
        """
        total_capacity = max(
            1, self.width * self.height * self.carrying_capacity
        )
        if len(all_insects) > total_capacity:
            if self.population_control == "fitness":
                all_insects.sort(
                    key=lambda m: m.baseline_fecundity, reverse=True
                )
            else:
                _shuffle(all_insects)
            del all_insects[total_capacity:]
        cells = []
        for row in world.map:
            for cell in row:
                cell.insects = []
                cells.append(cell)
        for index, insect in enumerate(all_insects):
            cell = cells[index % len(cells)]
            cell.insects.append(insect)
            insect.x = cell.x
            insect.y = cell.y
        return all_insects

    def _insect_day(
        self, population: list[Insect], world: World, day: int = 0
    ) -> None:
        """Run one daily insect activity pass over the whole population."""
        params = self.params
        experiment = self.experiment
        world_map = world.map

        max_clutches = int(
            params.max_clutches
        )

        # --- Well-mixed mode: one global mating pool and no dispersal ------
        migrate = Insect.migrate
        age_up = Insect.age_up
        reproduce = Insect.reproduce
        select_mate = self._select_mate
        if params.well_mixed:
            _shuffle(population)
            all_males = [male for male in population if male.sex == 1]
            for insect in population:
                if (
                    insect.sex == 0
                    and insect.breeding_cooldown < 1
                    and insect.age > 14
                    and (max_clutches <= 0 or insect.clutches < max_clutches)
                ):
                    eligible_males = [
                        male for male in all_males if male.age > 14
                    ]
                    mate = select_mate(eligible_males)
                    if mate is not None:
                        reproduce(insect, mate, world, params, experiment, day)
                age_up(insect, world, experiment, params)
            self._apply_horizontal_and_lgt(world, day)
            return

        width = self.width
        height = self.height
        # Index mature males by cell before movement so females can find
        # local mates efficiently.
        males: list[list[list[Insect]]] = [
            [[] for _ in range(width)] for _ in range(height)
        ]
        for insect in population:
            if insect.sex == 1:
                males[insect.y][insect.x].append(insect)

        # Randomize processing order so early/late cells do not bias events.
        _shuffle(population)
        migration_rate = params.migration_rate
        for insect in population:
            migrate(insect, world, migration_rate)
            if (
                insect.sex == 0
                and insect.breeding_cooldown < 1
                and insect.age > 14
                and (max_clutches <= 0 or insect.clutches < max_clutches)
            ):
                y = insect.y
                x = insect.x
                if world_map[y][x].terrain_type == "water":
                    # Females reproduce only in water cells, matching real
                    # culicine mosquito oviposition.
                    cell_males = males[y][x]
                    eligible_males = [
                        male for male in cell_males if male.age > 14
                    ]
                    mate = select_mate(eligible_males)
                    if mate is not None:
                        reproduce(insect, mate, world, params, experiment, day)
            age_up(insect, world, experiment, params)
        self._apply_horizontal_and_lgt(world, day)

    def _found_population(self, world: World) -> tuple[list[Insect], list[Wolbachia]]:
        """Populate the world and create the clonal founder strain(s)."""
        experiment = self.experiment
        params = self.params
        world.populate(self.carrying_capacity)
        all_insects = world.flatten_insects()

        # Reset lineage IDs per experiment so seeded runs are reproducible
        # even when several experiments share one Python process.
        _reset_strain_ids()

        # Multi-strain founders: the primary founder uses the experiment
        # traits; additional founders use the preset's secondary configuration
        # (e.g. colinear wCfeT-like mutualist + wCfeJ-like CI strain) or clone
        # the primary traits with a fresh random specificity.
        founder_count = max(1, int(params.founder_strain_count))
        secondary_config = params.secondary_strain_config
        founder_strains: list[Wolbachia] = []
        for founder_index in range(founder_count):
            founder = Wolbachia(params)
            if founder_index > 0 and secondary_config:
                for attr, value in secondary_config.items():
                    if hasattr(Wolbachia, attr):
                        setattr(founder, attr, value)
            founder_strains.append(founder)
            experiment.register_strain(founder, origin="founder")
        return all_insects, founder_strains

    def _seed_sex(
        self,
        hosts: list[Insect],
        percent: float,
        exact_count: int | None,
        founder_strains: list[Wolbachia],
    ) -> None:
        """Infect a sex class by fraction or exact count with all founders."""
        params = self.params
        # A host drawn as infected receives every founder strain; for one
        # founder this is exactly the original infection draw, while for
        # co-infection presets it seeds true multi-strain infections
        # (Driscoll et al. 2020).
        if exact_count is not None:
            count = min(len(hosts), max(0, int(exact_count)))
            chosen = random.sample(hosts, count)
            for host in chosen:
                for founder in founder_strains:
                    host.introduce_infection(
                        params, founder, allow_additional=True
                    )
            return
        for host in hosts:
            if _rand() < percent:
                for founder in founder_strains:
                    host.introduce_infection(
                        params, founder, allow_additional=True
                    )

    def _seed_initial_infections(
        self, all_insects: list[Insect], founder_strains: list[Wolbachia]
    ) -> None:
        """Seed male/female infections and optional host antidotes."""
        experiment = self.experiment
        params = self.params
        self._seed_sex(
            [insect for insect in all_insects if insect.sex == 1],
            experiment.infected_males_at_start,
            params.infected_male_count,
            founder_strains,
        )
        self._seed_sex(
            [insect for insect in all_insects if insect.sex == 0],
            experiment.infected_females_at_start,
            params.infected_female_count,
            founder_strains,
        )

        # Seed host chromosomal antidotes (Driscoll et al. 2020; Rankin et
        # al. 2012).  Off by default so legacy presets are unchanged.
        antidote_rate = _clamp(
            params.host_antidote_rate, 0.0, 1.0
        )
        if antidote_rate > 0.0:
            for host in all_insects:
                if _rand() < antidote_rate:
                    donor = founder_strains[int(_rand() * len(founder_strains))]
                    host.host_antidote = list(donor.toxin)

    @staticmethod
    def _count_infections(
        all_insects: list[Insect],
    ) -> tuple[int, int, int, int, list[Insect]]:
        """Count infected/total males and females and collect infected hosts."""
        infected_males = 0
        infected_females = 0
        males_total = 0
        females_total = 0
        infected_insects: list[Insect] = []
        for insect in all_insects:
            is_infected = bool(insect._infections)
            if insect.sex == 1:
                males_total += 1
                if is_infected:
                    infected_males += 1
            else:
                females_total += 1
                if is_infected:
                    infected_females += 1
            if is_infected:
                infected_insects.append(insect)
        return (
            infected_males,
            infected_females,
            males_total,
            females_total,
            infected_insects,
        )

    def _record_daily_stats(
        self,
        world: World,
        all_insects: list[Insect],
        infected_insects: list[Insect],
        total: int,
        prevalence: float,
        infected_males: int,
        infected_females: int,
        males_total: int,
        females_total: int,
    ) -> None:
        """Append infection, strain, repertoire and trait series for one day."""
        experiment = self.experiment
        if experiment.lean_diagnostics:
            experiment.infection_ratio.append(prevalence)
            return
        params = self.params
        experiment.infection_ratio.append(prevalence)
        experiment.male_infection_ratio.append(
            infected_males / males_total if males_total else 0.0
        )
        experiment.female_infection_ratio.append(
            infected_females / females_total if females_total else 0.0
        )

        reproducing_count = 0
        breeding_success_sum = 0.0
        antidote_hosts = 0
        for insect in all_insects:
            successes = insect.breeding_successes
            if successes > 0.0:
                reproducing_count += 1
                breeding_success_sum += successes
            if insect._antidotes:
                antidote_hosts += 1
        average_success = (
            breeding_success_sum / reproducing_count
            if reproducing_count
            else 0.0
        )
        experiment.reproductive_success_over_time.append(average_success)

        # Per-strain frequencies, co-infection and host antidotes.
        strain_counts: dict[int, int] = {}
        representatives: dict[int, Wolbachia] = {}
        all_strains: list[Wolbachia] = []
        coinfected_hosts = 0
        register_strain = experiment.register_strain
        for insect in infected_insects:
            carried_ids: set[int] = set()
            for strain in insect._infections:
                register_strain(strain)
                all_strains.append(strain)
                strain_id = strain.strain_id
                if strain_id not in representatives:
                    representatives[strain_id] = strain
                carried_ids.add(strain_id)
            for strain_id in carried_ids:
                strain_counts[strain_id] = strain_counts.get(strain_id, 0) + 1
            if len(carried_ids) >= 2:
                coinfected_hosts += 1
        metadata = experiment.strain_metadata
        metadata_keys = sorted(metadata)
        experiment.strain_frequency_over_time.append(
            {
                key: (
                    strain_counts.get(metadata[key]["strainId"], 0) / total
                    if total
                    else 0.0
                )
                for key in metadata_keys
            }
        )
        experiment.coinfection_frequency_over_time.append(
            coinfected_hosts / total if total else 0.0
        )
        experiment.host_antidote_frequency_over_time.append(
            antidote_hosts / total if total else 0.0
        )
        experiment.female_census_over_time.append(females_total)
        experiment.local_relatedness_over_time.append(
            self._local_relatedness(world)
        )

        # Repertoire statistics: size, amplification and diversity of the
        # toxin/antitoxin variants circulating in the population (the
        # observables of the 2024 cid-repertoire study and the 2023 copy-
        # number reconstruction), plus mean intracellular density and module
        # activity.  A strain's repertoire only changes when it gets a new
        # strain_id, so one representative per lineage weighted by its carrier
        # count is exact and much cheaper than scanning every carrier.
        series = experiment.repertoire_series
        carriers = sum(strain_counts.values())
        if carriers:
            series["meanModulesPerStrain"].append(
                sum(
                    len(representatives[i].modules) * n
                    for i, n in strain_counts.items()
                )
                / carriers
            )
            series["meanCopiesPerStrain"].append(
                sum(
                    representatives[i].total_copies() * n
                    for i, n in strain_counts.items()
                )
                / carriers
            )
            series["distinctToxinVariants"].append(
                len(
                    {
                        tuple(m.toxin)
                        for s in representatives.values()
                        for m in s.modules
                    }
                )
            )
            series["distinctAntitoxinVariants"].append(
                len(
                    {
                        tuple(m.antitoxin)
                        for s in representatives.values()
                        for m in s.modules
                    }
                )
            )
            series["meanDensity"].append(
                sum(
                    representatives[i].density * n
                    for i, n in strain_counts.items()
                )
                / carriers
            )
            series["meanToxinActivity"].append(
                sum(
                    (
                        sum(m.activity for m in representatives[i].modules)
                        / len(representatives[i].modules)
                        if representatives[i].modules
                        else 0.0
                    )
                    * n
                    for i, n in strain_counts.items()
                )
                / carriers
            )
        else:
            for values in series.values():
                values.append(0.0)

        # Average traits across all carried strains (identical to the
        # old per-host average when only one strain is present).
        num_strains = len(all_strains)
        sum_f = sum_d = sum_kill = sum_eff = sum_rescue = sum_beta = 0.0
        for strain in all_strains:
            sum_f += strain.relative_fecundity
            sum_d += strain.maternal_transmission_rate
            sum_kill += strain.ci_kill_rate
            sum_eff += strain.intrinsic_ci_strength(params)
            sum_rescue += strain.ci_rescue_rate
            sum_beta += strain.relative_survival
        experiment.average_relative_fecundity_over_time.append(
            sum_f / num_strains if num_strains else 0.0
        )
        experiment.average_maternal_transmission_over_time.append(
            sum_d / num_strains if num_strains else 0.0
        )
        experiment.average_ci_kill_rate_over_time.append(
            sum_kill / num_strains if num_strains else 0.0
        )
        experiment.average_effective_ci_kill_rate_over_time.append(
            sum_eff / num_strains if num_strains else 0.0
        )
        experiment.average_ci_rescue_rate_over_time.append(
            sum_rescue / num_strains if num_strains else 0.0
        )
        experiment.average_relative_survival_over_time.append(
            sum_beta / num_strains if num_strains else 0.0
        )

    def _regulate_population(
        self, world: World, all_insects: list[Insect]
    ) -> list[Insect]:
        """Apply well-mixed global regulation or per-cell carrying capacity."""
        params = self.params
        if params.well_mixed:
            # Gather live insects, trim globally and redistribute for
            # display/next-day cells.
            return self._well_mixed_regulate(world, world.flatten_insects())
        # Apply carrying capacity per cell after births and deaths.
        population: list[Insect] = []
        for y in range(self.height):
            row = world.map[y]
            for x in range(self.width):
                cell_insects = row[x].insects
                self._trim_cell(cell_insects)
                population.extend(cell_insects)
        return population

    @staticmethod
    def _draw_frame(
        display: "ConsoleDisplay | None",
        world: World,
        day: int,
        all_insects: list[Insect],
        delay: float,
    ) -> None:
        """Draw a live terminal frame when the display is in live mode."""
        if display is not None and not display.final_only:
            display.draw(
                world,
                day,
                sum(1 for m in all_insects if m._infections),
                len(all_insects),
            )
            if delay:
                time.sleep(delay)

    def _finalize_experiment(
        self,
        world: World,
        display: "ConsoleDisplay | None",
        all_insects: list[Insect],
        stop_reason: str,
        current_day: int,
        fixation_reached_day: int | None,
    ) -> list[Insect]:
        """Store final counts/stop state and close the display."""
        experiment = self.experiment
        experiment.fixation_reached_day = fixation_reached_day
        experiment.final_population_size = len(all_insects)
        final_strain_counts: dict[int, int] = {}
        if experiment.lean_diagnostics:
            complete_carriers = 0
            functional_ci_carriers = 0
            for insect in all_insects:
                for strain in insect._infections:
                    strain_id = strain.strain_id
                    final_strain_counts[strain_id] = (
                        final_strain_counts.get(strain_id, 0) + 1
                    )
                    if strain.ta_phase == "complex":
                        complete_carriers += 1
                        modules = strain.modules
                        has_toxin = any(
                            module.toxin_state == "functional"
                            for module in modules
                        )
                        has_antitoxin = has_toxin and any(
                            module.antitoxin_state == "functional"
                            for module in modules
                        )
                        if has_antitoxin:
                            functional_ci_carriers += 1
            experiment.final_complete_carriers = complete_carriers
            experiment.final_functional_ci_carriers = functional_ci_carriers
        else:
            for insect in all_insects:
                for strain in insect._infections:
                    experiment.register_strain(strain)
                    strain_id = getattr(strain, "strain_id", 0)
                    final_strain_counts[strain_id] = (
                        final_strain_counts.get(strain_id, 0) + 1
                    )
        experiment.final_strain_counts = final_strain_counts
        experiment.simulation_length = current_day
        experiment.stop_reason = stop_reason
        if display is not None:
            final_infected_count = sum(
                1 for m in all_insects if m._infections
            )
            if display.final_only:
                display.draw(
                    world, current_day, final_infected_count, len(all_insects)
                )
            display.end_experiment(
                stop_reason,
                current_day,
                final_infected_count,
                len(all_insects),
            )
        return all_insects

    def run(self, world: World, display=None, delay: float = 0.0) -> list[Insect]:
        """Execute the experiment until fixation, eradication or day limit."""
        experiment = self.experiment
        params = self.params

        # --- Found the population and introduce initial infections --------
        all_insects, founder_strains = self._found_population(world)
        self._seed_initial_infections(all_insects, founder_strains)

        # Two-step emergence of new CI patterns ("Intra-lineage microevolution
        # ...", 2024): the world is split into west/east halves that cannot
        # exchange insects until ``--isolation-days`` have passed, so the
        # repertoires can diverge locally before secondary contact.  A
        # one-column world cannot be split.
        isolation_days = int(params.isolation_days)
        if isolation_days > 0 and self.width >= 2 and not params.well_mixed:
            world.barrier_x = self.width // 2
            experiment.secondary_contact_day = isolation_days

        current_day = 0
        days = self.days
        if display is not None:
            display.begin_experiment(self.experiment_label)
            self._draw_frame(display, world, current_day, all_insects, delay)

        stop_reason = ""
        fixation_streak = 0
        fixation_reached = False
        fixation_reached_day: int | None = None
        post_fixation_days = max(
            0, int(params.post_fixation_days)
        )
        post_fixation_remaining = 0
        bottleneck_period = int(params.bottleneck_period)

        while True:
            experiment.current_fitness_factor = self._fitness_factor(current_day)
            world.barrier_active = current_day < isolation_days

            # --- Count current infection status by sex --------------------
            total = len(all_insects)
            (
                infected_males,
                infected_females,
                males_total,
                females_total,
                infected_insects,
            ) = self._count_infections(all_insects)
            infected_count = infected_males + infected_females

            # --- Stop conditions ------------------------------------------
            if total == 0 or infected_count == 0:
                stop_reason = "eradicated"
                break

            prevalence = infected_count / total

            if prevalence >= self.fixation_threshold:
                fixation_streak += 1
                if (
                    fixation_streak >= self.fixation_window
                    and not fixation_reached
                ):
                    fixation_reached = True
                    fixation_reached_day = current_day
                    stop_reason = (
                        "fixation" if infected_count == total else "near_fixation"
                    )
                    # background/notes/2024-08-08.md: once fixation is reached
                    # there is little CI selection left, so CI loci may decay
                    # or cycle.  --post-fixation-days keeps recording after
                    # the fixation criterion for that many extra days; 0
                    # preserves the immediate stop.
                    if post_fixation_days <= 0:
                        break
                    post_fixation_remaining = post_fixation_days
            else:
                fixation_streak = 0

            if current_day >= days:
                if not fixation_reached:
                    stop_reason = "day_limit"
                break

            # --- Record daily population and trait statistics -------------
            self._record_daily_stats(
                world,
                all_insects,
                infected_insects,
                total,
                prevalence,
                infected_males,
                infected_females,
                males_total,
                females_total,
            )

            # --- Advance one day ------------------------------------------
            self._insect_day(all_insects, world, current_day)

            if (
                bottleneck_period > 0
                and (current_day + 1) % bottleneck_period == 0
            ):
                self._apply_bottleneck(world)

            all_insects = self._regulate_population(world, all_insects)
            current_day += 1
            self._draw_frame(display, world, current_day, all_insects, delay)

            if fixation_reached and post_fixation_remaining > 0:
                post_fixation_remaining -= 1
                if post_fixation_remaining <= 0:
                    break

        return self._finalize_experiment(
            world, display, all_insects, stop_reason, current_day,
            fixation_reached_day,
        )


# ---------------------------------------------------------------------------
# Console rendering
# ---------------------------------------------------------------------------

_RESET = "\x1b[0m"
_CLEAR_TO_EOL = "\x1b[K"
_CLEAR_BELOW = "\x1b[J"
_HOME = "\x1b[H"
_CLEAR_SCREEN = "\x1b[2J"
_ENTER_ALT_SCREEN = "\x1b[?1049h"
_EXIT_ALT_SCREEN = "\x1b[?1049l"
_HIDE_CURSOR = "\x1b[?25l"
_SHOW_CURSOR = "\x1b[?25h"

# Terminal colour palette for terrain.
_TERRAIN_COLORS = {
    "grass": (34, 139, 34),  # ForestGreen
    "water": (0, 206, 209),  # DarkTurquoise
    "mountain": (139, 69, 19),  # SaddleBrown
}
_TERRAIN_SYMBOLS = {"grass": ".", "water": "~", "mountain": "^"}


def _enable_ansi_on_windows() -> None:
    if os.name != "nt":
        return
    try:
        kernel32 = ctypes.windll.kernel32
        for std_handle in (-11, -12):  # STD_OUTPUT_HANDLE, STD_ERROR_HANDLE
            handle = kernel32.GetStdHandle(std_handle)
            mode = ctypes.c_uint32()
            if kernel32.GetConsoleMode(handle, ctypes.byref(mode)):
                kernel32.SetConsoleMode(handle, mode.value | 0x0004)
    except Exception:
        pass


class ConsoleDisplay:
    """Draws the simulation grid with coloured ■ characters."""

    def __init__(
        self,
        stream=None,
        color: bool = True,
        live: bool = True,
        carrying_capacity: int = DEFAULT_CARRYING_CAPACITY,
        final_only: bool = False,
    ) -> None:
        self.stream = stream if stream is not None else sys.stdout
        self.color = color
        self.live = live
        self.final_only = final_only
        self.carrying_capacity = carrying_capacity
        self._started = False
        self._cursor_hidden = False
        self._in_alt_screen = False

    def _write(self, text: str) -> None:
        self.stream.write(text)
        self.stream.flush()

    def begin_experiment(self, label: str) -> None:
        self.label = label
        if self.live:
            if not self._started:
                _enable_ansi_on_windows()
                self._started = True
            # An alternate screen buffer keeps redraws out of scrollback, so
            # animating cannot grow the terminal log.
            if not self._in_alt_screen:
                self._write(_ENTER_ALT_SCREEN)
                self._in_alt_screen = True
            if not self._cursor_hidden:
                self._write(_HIDE_CURSOR)
                self._cursor_hidden = True
            self._write(_CLEAR_SCREEN + _HOME)

    def _cell_rgb(self, cell: MapCell) -> tuple[int, int, int]:
        red = 255.0
        green = 255.0
        blue = 255.0
        step = 255.0 / self.carrying_capacity
        for insect in cell.insects:
            if not insect._infections:
                green -= step
                blue -= step
            else:
                green -= step
                red -= step
        return (
            max(0, min(255, int(red + 0.5))),
            max(0, min(255, int(green + 0.5))),
            max(0, min(255, int(blue + 0.5))),
        )

    def _render_terrain_row(self, terrain_row: list[str]) -> str:
        if self.color:
            chunks = []
            for terrain in terrain_row:
                red, green, blue = _TERRAIN_COLORS.get(
                    terrain, _TERRAIN_COLORS["grass"]
                )
                chunks.append(f"\x1b[38;2;{red};{green};{blue}m■")
            return "".join(chunks) + _RESET
        return "".join(_TERRAIN_SYMBOLS.get(terrain, ".") for terrain in terrain_row)

    def _render(self, world: World, day: int, infected: int, total: int) -> str:
        percent = (100.0 * infected / total) if total else 0.0
        lines = [
            f"Simbiosis | {getattr(self, 'label', '')} | Day {day} | "
            f"Infected {infected}/{total} ({percent:.1f}%)"
        ]

        gap = "  "
        lines.append(f"{'Mosquito infection':<{world.width}}{gap}Environment")

        terrain_rows = world.terrain
        for y, row in enumerate(world.map):
            if self.color:
                chunks = []
                for cell in row:
                    red, green, blue = self._cell_rgb(cell)
                    chunks.append(f"\x1b[38;2;{red};{green};{blue}m■")
                infection_row = "".join(chunks) + _RESET
            else:
                infection_row = "".join("■" for _ in row)
            environment_row = self._render_terrain_row(terrain_rows[y])
            lines.append(f"{infection_row}{gap}{environment_row}")

        lines.append("Infection: red=uninfected, blue=infected, white=empty (purple=mixed).")
        lines.append("Environment: cyan=water, green=grass, brown=mountain.")
        if not self.color:
            lines.append("No color: . = grass, ~ = water, ^ = mountain.")
        return "\n".join(lines)

    def draw(self, world: World, day: int, infected: int, total: int) -> None:
        frame = self._render(world, day, infected, total)
        if self.live:
            lines = [line + _CLEAR_TO_EOL for line in frame.split("\n")]
            self._write(_HOME + "\n".join(lines) + "\n" + _CLEAR_BELOW)
        else:
            self._write(frame + "\n\n")

    def end_experiment(self, reason: str, day: int, infected: int, total: int) -> None:
        percent = (100.0 * infected / total) if total else 0.0
        summary = (
            f"Finished ({reason}) on day {day}: "
            f"{infected}/{total} infected ({percent:.1f}%)."
        )
        if self.live:
            # Leave the alternate screen and print the durable summary in the
            # normal terminal buffer; the animated frames are discarded.
            self._leave_alt_screen()
            self._show_cursor()
            self._write(summary + "\n")
        else:
            self._write(summary + "\n\n")

    def _leave_alt_screen(self) -> None:
        if self._in_alt_screen:
            self._write(_EXIT_ALT_SCREEN)
            self._in_alt_screen = False

    def _show_cursor(self) -> None:
        if self._cursor_hidden:
            self._write(_SHOW_CURSOR)
            self._cursor_hidden = False

    def close(self) -> None:
        if self.live:
            try:
                self._leave_alt_screen()
                self._show_cursor()
            except Exception:
                pass


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def _camel(name: str) -> str:
    """snake_case option name -> camelCase JSON key."""
    head, *tail = name.split("_")
    return head + "".join(part.capitalize() for part in tail)


def _parse_float_list(value: str, option: str) -> list[float]:
    if isinstance(value, (list, tuple)):
        raw_parts = value
    else:
        raw_parts = value.split(",")
    result: list[float] = []
    for part in raw_parts:
        if isinstance(part, (int, float)):
            result.append(float(part))
            continue
        part = part.strip()
        if part == "":
            continue
        try:
            result.append(float(part))
        except ValueError as exc:
            raise argparse.ArgumentTypeError(
                f"{option}: '{part}' is not a valid number."
            ) from exc
    if not result:
        raise argparse.ArgumentTypeError(f"{option}: at least one value is required.")
    return result


def _parse_int_list(value: str, option: str) -> list[int]:
    """Parse a comma-separated integer list for the parameter grid."""
    if isinstance(value, (list, tuple)):
        raw_parts = value
    else:
        raw_parts = value.split(",")
    result: list[int] = []
    for part in raw_parts:
        if isinstance(part, int):
            result.append(part)
            continue
        part = part.strip()
        if part == "":
            continue
        try:
            parsed = int(part)
        except ValueError as exc:
            raise argparse.ArgumentTypeError(
                f"{option}: '{part}' is not a valid integer."
            ) from exc
        result.append(parsed)
    if not result:
        raise argparse.ArgumentTypeError(f"{option}: at least one value is required.")
    return result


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
    discordant = b + c
    if discordant == 0:
        return 1.0
    tail = sum(math.comb(discordant, k) for k in range(0, min(b, c) + 1))
    return min(1.0, 2.0 * tail / (2 ** discordant))


def _summarize_origin_records(records: list[dict[str, object]]) -> dict:
    """Aggregate paired origin runs, effect sizes and paired comparisons."""
    hypotheses = ("toxin-first", "antitoxin-first")
    by_hypothesis: dict[str, dict[str, object]] = {}
    for hypothesis in hypotheses:
        rows = [row for row in records if row["hypothesis"] == hypothesis]
        fixed_rows = [row for row in rows if row["fixed"]]
        rate = len(fixed_rows) / len(rows) if rows else None
        interval = _wilson_interval(len(fixed_rows), len(rows))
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
        "Origin            Runs  Fixed  Exact  Near  Recruited  Mean day  Mean final prev  Complete freq  Func CI",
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
        lines.append(
            f"{name:<17} {stats['runs']:>4}  {stats['fixed']:>5}  "
            f"{stats['exactFixation']:>5}  {stats['nearFixation']:>4}  "
            f"{stats['recruited']:>9}  {mean_day:>8}  {mean_prev:>16}  "
            f"{complete:>13}  {functional_ci:>8}"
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


def _validate_range(
    values: list[float],
    low: float | None,
    high: float | None,
    label: str,
) -> None:
    for value in values:
        if value is None:
            continue
        if low is not None and value < low:
            raise ValueError(
                f"{label} must be between {low} and {high} (got {value})."
                if high is not None
                else f"{label} must be at least {low} (got {value})."
            )
        if high is not None and value > high:
            if low is not None:
                raise ValueError(
                    f"{label} must be between {low} and {high} (got {value})."
                )
            raise ValueError(
                f"{label} must be at most {high} (got {value})."
            )


class ResolvedParameters(NamedTuple):
    """Validated CLI/preset values plus the comma-separated sweep axes."""

    values: dict[str, object]
    infected_males: list[float]
    infected_females: list[float]
    ci_kill_rates: list[float]
    ci_rescue_rates: list[float]
    relative_fecundities: list[float]
    maternal_transmissions: list[float]
    relative_survivals: list[float]
    mutation_rates: list[float]
    binding_affinities: list[float]
    lock_key_bits_values: list[int]
    origin_effects: list[float]
    module_types: tuple[str, ...]
    module_activities: tuple[float, ...]


def _resolve_cli_options(args, preset: dict[str, object]) -> dict[str, object]:
    values: dict[str, object] = {}
    for option in SCALAR_OPTIONS:
        kind = _opt_kind(option)
        if kind == "flag":
            values[option.name] = bool(
                getattr(args, option.name)
                or preset.get(option.name, option.default)
            )
            continue
        raw = getattr(args, option.name)
        if raw is None:
            raw = preset.get(option.name, option.default)
        if raw is None:
            values[option.name] = None
        elif kind == "int":
            values[option.name] = int(raw)
        elif kind == "float":
            values[option.name] = float(raw)
        else:
            values[option.name] = str(raw)
    return values


def _validate_parameters(resolved: ResolvedParameters) -> None:
    values = resolved.values
    for option in SCALAR_OPTIONS:
        value = values[option.name]
        if option.choices is not None:
            if value not in option.choices:
                raise ValueError(
                    f"{option.name} must be one of {', '.join(option.choices)}."
                )
        elif _opt_kind(option) in ("int", "float"):
            _validate_range(
                [value],
                option.low,
                option.high,
                option.name.replace("_", " ").capitalize(),
            )

    _validate_range(
        resolved.infected_males, 0.0, 1.0, "Infected male fraction"
    )
    _validate_range(
        resolved.infected_females, 0.0, 1.0, "Infected female fraction"
    )
    _validate_range(
        resolved.ci_kill_rates, 0.0, 1.0, "CI kill rate"
    )
    _validate_range(
        resolved.ci_rescue_rates, 0.0, 1.0, "CI rescue rate"
    )
    _validate_range(
        resolved.relative_fecundities,
        0.0,
        MAX_RELATIVE_FECUNDITY,
        "Relative fecundity",
    )
    _validate_range(
        resolved.maternal_transmissions,
        0.0,
        1.0,
        "Maternal transmission",
    )
    _validate_range(
        resolved.relative_survivals,
        0.0,
        MAX_RELATIVE_SURVIVAL,
        "Relative survival",
    )
    _validate_range(resolved.mutation_rates, 0.0, 1.0, "Mutation rate")
    _validate_range(
        resolved.binding_affinities,
        0.0,
        MAX_BINDING_AFFINITY,
        "Binding affinity",
    )
    for bits in resolved.lock_key_bits_values:
        if bits < 1 or bits > MAX_LOCK_KEY_BITS:
            raise ValueError(
                f"Lock-key bits must be between 1 and {MAX_LOCK_KEY_BITS}."
            )

    toxin_pairs = int(values["toxin_pairs"])
    if len(resolved.module_types) > toxin_pairs:
        raise ValueError("module_types must not exceed toxin_pairs.")
    if len(resolved.module_activities) > toxin_pairs:
        raise ValueError("module_activities must not exceed toxin_pairs.")
    if int(values["cin_modules"]) > toxin_pairs:
        raise ValueError("cin_modules must not exceed toxin_pairs.")
    if int(values["isolation_days"]) > 0 and (
        bool(values["well_mixed"]) or int(values["width"]) < 2
    ):
        raise ValueError(
            "isolation_days needs a spatial world at least 2 cells wide "
            "(not --well-mixed)."
        )
    if (
        float(values["seasonal_period"]) <= 0.0
        or float(values["temperature_period"]) <= 0.0
    ):
        raise ValueError("Seasonal/temperature periods must be positive.")
    if not (0.0 < float(values["fixation_threshold"]) <= 1.0):
        raise ValueError("Fixation threshold must be in (0, 1].")
    if int(values["fixation_window"]) < 1:
        raise ValueError("Fixation window must be at least 1 day.")
    _validate_range(
        resolved.origin_effects,
        0.0,
        1.0,
        "Origin environmental benefit",
    )


def _resolve_parameters(args, preset: dict[str, object], parser) -> ResolvedParameters:
    try:
        scalar_values = _resolve_cli_options(args, preset)
        ta_origin = str(scalar_values["ta_origin"])
        infected_males = _parse_float_list(
            args.infected_males, "--infected-males"
        )
        infected_females = _parse_float_list(
            args.infected_females, "--infected-females"
        )
        ci_kill_rates = (
            [preset["ci_kill_rate"]]
            if args.ci_kill_rate is None
            else _parse_float_list(args.ci_kill_rate, "--ci-kill-rate")
        )
        ci_rescue_rates = (
            [preset["ci_rescue_rate"]]
            if args.ci_rescue_rate is None
            else _parse_float_list(args.ci_rescue_rate, "--ci-rescue-rate")
        )
        relative_fecundities = (
            [preset["relative_fecundity"]]
            if args.relative_fecundity is None
            else _parse_float_list(
                args.relative_fecundity, "--relative-fecundity"
            )
        )
        maternal_transmissions = (
            [preset["maternal_transmission_rate"]]
            if args.maternal_transmission is None
            else _parse_float_list(
                args.maternal_transmission, "--maternal-transmission"
            )
        )
        relative_survivals = (
            [preset["relative_survival"]]
            if args.relative_survival is None
            else _parse_float_list(
                args.relative_survival, "--relative-survival"
            )
        )
        mutation_rates = (
            [float(preset.get("mutation_rate", DEFAULT_MUTATION_RATE))]
            if args.mutation_rate is None
            else _parse_float_list(args.mutation_rate, "--mutation-rate")
        )
        binding_affinities = (
            [
                float(
                    preset.get("binding_affinity", DEFAULT_BINDING_AFFINITY)
                )
            ]
            if args.binding_affinity is None
            else _parse_float_list(
                args.binding_affinity, "--binding-affinity"
            )
        )
        lock_key_bits_values = (
            [int(preset.get("lock_key_bits", DEFAULT_LOCK_KEY_BITS))]
            if args.lock_key_bits is None
            else _parse_int_list(args.lock_key_bits, "--lock-key-bits")
        )
        if ta_origin == "none":
            origin_effects = [0.0]
        else:
            effect_source = (
                args.ta_origin_effect
                if args.ta_origin_effect is not None
                else preset.get("ta_origin_effects", [0.15, 0.30])
            )
            origin_effects = _parse_float_list(
                effect_source, "--ta-origin-effect"
            )
        module_type_source = (
            args.module_types
            if args.module_types is not None
            else preset.get("module_types", "")
        )
        module_types = _parse_cif_type_list(
            module_type_source, "--module-types"
        )
        module_activity_source = (
            args.module_activities
            if args.module_activities is not None
            else preset.get("module_activities", "")
        )
        module_activities = _parse_module_activities(
            module_activity_source, "--module-activities"
        )
    except argparse.ArgumentTypeError as exc:
        parser.error(str(exc))
        raise

    resolved = ResolvedParameters(
        values=scalar_values,
        infected_males=infected_males,
        infected_females=infected_females,
        ci_kill_rates=ci_kill_rates,
        ci_rescue_rates=ci_rescue_rates,
        relative_fecundities=relative_fecundities,
        maternal_transmissions=maternal_transmissions,
        relative_survivals=relative_survivals,
        mutation_rates=mutation_rates,
        binding_affinities=binding_affinities,
        lock_key_bits_values=lock_key_bits_values,
        origin_effects=origin_effects,
        module_types=module_types,
        module_activities=module_activities,
    )
    try:
        _validate_parameters(resolved)
    except ValueError as exc:
        parser.error(str(exc))
        raise
    return resolved


def _opt_kind(option: _Opt) -> str:
    if option.kind is not None:
        return option.kind
    if option.choices is not None:
        return "choice"
    if isinstance(option.default, bool):
        return "flag"
    if isinstance(option.default, int):
        return "int"
    if isinstance(option.default, float):
        return "float"
    return "str"


def build_argument_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="simbiosis.py",
        description=(
            "Run the Simbiosis Wolbachia simulation in the terminal. "
            "The core follows Fine (1978) and Turelli (1994), extended with "
            "co-infection, host antidotes, CI loss/LGT, condition-dependent "
            "mutualism and demography from Turelli et al. (2022), Driscoll "
            "et al. (2020) and Rankin et al. (2012); comma-separated "
            "parameter lists run a grid of experiments."
        ),
    )
    parser.add_argument(
        "--preset",
        choices=tuple(PRESETS),
        default=DEFAULT_PRESET,
        help=(
            "Paper-derived parameter preset: caspari-watson, fine-commensal, "
            "turelli-simulans (Fine 1978 / Turelli 1994); wild-mutualist, "
            "colony-ci, coinfection (Turelli et al. 2022; Driscoll et al. "
            "2020; Rankin et al. 2012); wpip-repertoire (2024 cid-repertoire "
            "microevolution); cif-turnover (Martinez et al. 2020); "
            "wyak-hypomorph (Beckmann et al. 2021); ta-origin (paired "
            f"toxin-first vs antitoxin-first study). Default: {DEFAULT_PRESET}."
        ),
    )
    parser.add_argument(
        "--infected-males",
        default="0.25",
        help="Comma-separated fraction of males infected at outset (default: 0.25).",
    )
    parser.add_argument(
        "--infected-females",
        default="0.25",
        help="Comma-separated fraction of females infected at outset (default: 0.25).",
    )
    parser.add_argument(
        "--ci-kill-rate",
        default=None,
        help=(
            "Comma-separated CI induction s_h = 1 - H (0.0-1.0). "
            "Hatch rate of an incompatible cross is H = 1 - s_h. "
            "Default comes from --preset."
        ),
    )
    parser.add_argument(
        "--ci-rescue-rate",
        default=None,
        help=(
            "Comma-separated rescue probability for compatible infected eggs "
            "(0.0-1.0). Default comes from --preset."
        ),
    )
    parser.add_argument(
        "--relative-fecundity",
        default=None,
        help=(
            "Comma-separated Turelli F / Fine alpha: relative fecundity of "
            "infected females (>= 0). Default comes from --preset."
        ),
    )
    parser.add_argument(
        "--maternal-transmission",
        "--maternal-transmission-rate",
        dest="maternal_transmission",
        default=None,
        help=(
            "Comma-separated maternal transmission d = 1 - mu (0.0-1.0). "
            "Default comes from --preset."
        ),
    )
    parser.add_argument(
        "--relative-survival",
        default=None,
        help=(
            "Comma-separated Fine beta: cumulative adult survival of infected "
            "relative to uninfected hosts (>= 0). Default comes from --preset."
        ),
    )
    parser.add_argument(
        "--lock-key-bits",
        default=None,
        help=(
            "Comma-separated lock-and-key specificity length in bits "
            f"(1-{MAX_LOCK_KEY_BITS}, default {DEFAULT_LOCK_KEY_BITS}). "
            "Larger values reduce spurious cross-strain compatibility "
            "(background/notes/2026_01_20.md; Beckmann et al. 2023)."
        ),
    )
    parser.add_argument(
        "--module-types",
        default=None,
        help=(
            "Comma-separated cif Types I-V assigned to the toxin-antitoxin "
            "modules in order; unspecified modules default to Type I (cid) "
            "or Type IV (cin).  Recombination is restricted to modules of "
            "the same Type (Martinez et al. 2020)."
        ),
    )
    parser.add_argument(
        "--module-activities",
        default=None,
        help=(
            "Comma-separated initial catalytic activities (0-1) for the "
            "toxin-antitoxin modules in order; unspecified modules default "
            "to 1.0.  A V875L-like DUB hypomorph is ~0.42 (Beckmann et al. "
            "2021, PNAS 118:e2113271118)."
        ),
    )
    parser.add_argument(
        "--binding-affinity",
        default=None,
        help=(
            "Comma-separated binding/rescue efficiency multiplier "
            f"(0-{MAX_BINDING_AFFINITY:g}, default {DEFAULT_BINDING_AFFINITY:g}). "
            "Mutated with --mutation-rate; background/notes/2024-08-08.md."
        ),
    )
    parser.add_argument(
        "--mutation-rate",
        default=None,
        help=(
            "Comma-separated per-trait mutation probability per birth. "
            f"Default: {DEFAULT_MUTATION_RATE:g} (fixed traits, matching the "
            "analytical Fine/Turelli models)."
        ),
    )
    parser.add_argument(
        "--ta-origin-effect",
        default=None,
        help=(
            "Comma-separated direct environmental benefit z used for the "
            "origin study (0-1). For toxin-first it sets "
            "--toxin-environment-effect; for antitoxin-first it sets "
            "--antitoxin-environment-benefit. Default comes from --preset."
        ),
    )
    parser.add_argument(
        "--no-color",
        action="store_true",
        help="Render the ? grid without ANSI colours.",
    )
    parser.add_argument(
        "--no-save",
        action="store_true",
        help="Do not write experiment JSON files.",
    )
    parser.add_argument(
        "--no-migration-log",
        action="store_true",
        help="Do not store migration patterns (saves memory on long runs).",
    )
    # Every scalar option is declared once in SCALAR_OPTIONS.
    for option in SCALAR_OPTIONS:
        flag = "--" + option.name.replace("_", "-")
        kind = _opt_kind(option)
        if kind == "flag":
            parser.add_argument(flag, action="store_true", help=option.help)
            continue
        help_text = option.help
        if (
            kind in ("float", "int")
            and option.low is not None
            and option.high is not None
            and "default" not in help_text.lower()
        ):
            help_text += (
                f" (default {option.default:g}; range "
                f"{option.low:g}-{option.high:g})."
            )
        if option.choices is not None:
            parser.add_argument(
                flag, choices=option.choices, default=None, help=help_text
            )
        else:
            arg_type = {"int": int, "float": float, "str": str}[kind]
            parser.add_argument(
                flag, type=arg_type, default=None, help=help_text
            )
    return parser


class RunSpec(NamedTuple):
    """One concrete simulation run before execution."""

    combination: tuple[
        float, float, float, float, float, float, float, float, float, int
    ]
    hypothesis: str
    effect: float
    seed: int | None
    pair_id: int | None
    repeat: int
    terrain: list[list[str]]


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


def _build_run_specs(
    resolved: ResolvedParameters,
    shared_terrain: list[list[str]] | None,
) -> list[RunSpec]:
    values = resolved.values
    width = int(values["width"])
    height = int(values["height"])
    repeats = int(values["repeats"])
    ta_origin = str(values["ta_origin"])
    seed = values["seed"]
    base_combinations = list(
        itertools.product(
            resolved.infected_males,
            resolved.infected_females,
            resolved.ci_kill_rates,
            resolved.ci_rescue_rates,
            resolved.relative_fecundities,
            resolved.maternal_transmissions,
            resolved.relative_survivals,
            resolved.mutation_rates,
            resolved.binding_affinities,
            resolved.lock_key_bits_values,
        )
    )

    # Build explicit run specifications.  Legacy/single runs preserve the old
    # ordering and one continuous RNG stream.  A paired origin study derives a
    # seed per matched pair, regenerates the terrain under that seed, and runs
    # both hypotheses from the same seed, resource map and initial hosts.
    run_specs: list[RunSpec] = []
    if ta_origin == "both":
        study_seed = int(seed) if seed is not None else 1
        pair_id = 0
        for combination in base_combinations:
            for repeat_index in range(repeats):
                for effect in resolved.origin_effects:
                    pair_seed = study_seed + pair_id
                    if shared_terrain is None:
                        random.seed(pair_seed)
                        trial_terrain = generate_terrain(width, height)
                    else:
                        trial_terrain = shared_terrain
                    for hypothesis in ("toxin-first", "antitoxin-first"):
                        run_specs.append(
                            RunSpec(
                                combination=combination,
                                hypothesis=hypothesis,
                                effect=effect,
                                seed=pair_seed,
                                pair_id=pair_id,
                                repeat=repeat_index,
                                terrain=trial_terrain,
                            )
                        )
                    pair_id += 1
    else:
        if shared_terrain is None:
            shared_terrain = generate_terrain(width, height)
        for repeat_index in range(repeats):
            for combination in base_combinations:
                if ta_origin in ("toxin-first", "antitoxin-first"):
                    for effect in resolved.origin_effects:
                        run_specs.append(
                            RunSpec(
                                combination=combination,
                                hypothesis=ta_origin,
                                effect=effect,
                                seed=None,
                                pair_id=None,
                                repeat=repeat_index,
                                terrain=shared_terrain,
                            )
                        )
                else:
                    run_specs.append(
                        RunSpec(
                            combination=combination,
                            hypothesis="none",
                            effect=0.0,
                            seed=None,
                            pair_id=None,
                            repeat=repeat_index,
                            terrain=shared_terrain,
                        )
                    )
    return run_specs


def _build_experiment(
    preset_name: str,
    resolved: ResolvedParameters,
    spec: RunSpec,
    index: int,
    total: int,
) -> tuple[Experiment, SimulationEngine]:
    """Construct the experiment record, parameters and engine for one run."""
    values = resolved.values
    (
        infected_male,
        infected_female,
        ci_kill_rate,
        ci_rescue_rate,
        relative_fecundity,
        maternal_transmission,
        relative_survival,
        mutation_rate,
        binding_affinity,
        lock_key_bits,
    ) = spec.combination
    hypothesis = spec.hypothesis
    effect = spec.effect

    # Map the unified origin benefit onto the hypothesis-specific direct-effect
    # term.  The opposite term stays zero so a recruited partner does not add
    # a second, unearned environmental advantage.
    run_values = {
        option.name: values[option.name]
        for option in SCALAR_OPTIONS
        if option.scientific
    }
    if hypothesis == "toxin-first":
        run_values["toxin_environment_effect"] = effect
        run_values["antitoxin_environment_benefit"] = 0.0
    elif hypothesis == "antitoxin-first":
        run_values["toxin_environment_effect"] = 0.0
        run_values["antitoxin_environment_benefit"] = effect

    # Experiment stores configuration plus time series/diagnostics.
    experiment = Experiment(
        infected_male,
        infected_female,
        ci_kill_rate,
        ci_rescue_rate,
        relative_fecundity,
        maternal_transmission,
        relative_survival,
    )
    experiment.preset = preset_name
    experiment.ta_origin_hypothesis = hypothesis
    experiment.ta_origin_effect = effect
    scenario_parameters = {
        "mutationRate": mutation_rate,
        "bindingAffinity": binding_affinity,
        "lockKeyBits": lock_key_bits,
        "moduleTypes": list(resolved.module_types),
        "moduleActivities": list(resolved.module_activities),
        "taOrigin": hypothesis,
        "taOriginEffect": effect,
    }
    scenario_parameters.update(
        {_camel(name): value for name, value in run_values.items()}
    )
    experiment.scenario_parameters = scenario_parameters

    # Analytical single-strain expectation from Turelli (1994) for this
    # parameter set.  Fine's relative survival beta enters the effective
    # relative fecundity as F*beta (Fine's recursion contains the product
    # alpha*beta), so the equilibrium helper is evaluated with F_effective =
    # F * beta.  These values provide an immediate sanity check in the JSON:
    # starting prevalence should increase above predictedThreshold and
    # approach predictedEquilibrium.
    p_unstable, p_stable = turelli_equilibria(
        relative_fecundity * relative_survival,
        1.0 - maternal_transmission,
        1.0 - ci_kill_rate,
    )
    experiment.predicted_threshold = p_unstable
    experiment.predicted_equilibrium = p_stable

    params = ExperimentParams(
        ci_kill_rate=ci_kill_rate,
        ci_rescue_rate=ci_rescue_rate,
        relative_fecundity=relative_fecundity,
        maternal_transmission_rate=maternal_transmission,
        relative_survival=relative_survival,
        mutation_rate=mutation_rate,
        lock_key_bits=lock_key_bits,
        module_types=resolved.module_types,
        module_activities=resolved.module_activities,
        binding_affinity=binding_affinity,
        secondary_strain_config=PRESET_SECONDARY_STRAINS.get(preset_name),
        ta_origin_hypothesis=hypothesis,
        **run_values,
    )
    engine = SimulationEngine(
        spec.terrain,
        int(values["carrying_capacity"]),
        experiment,
        params,
        mating_mode=str(values["mating_mode"]),
        population_control=str(values["population_control"]),
        fixation_threshold=float(values["fixation_threshold"]),
        fixation_window=int(values["fixation_window"]),
    )
    engine.days = int(values["days"])
    origin_label = (
        f" | origin={hypothesis} z={effect:g}"
        + (f" seed={spec.seed}" if spec.seed is not None else "")
        if hypothesis != "none"
        else ""
    )
    engine.experiment_label = (
        f"Experiment {index}/{total} | "
        f"start M={infected_male:g} F={infected_female:g} | "
        f"preset={preset_name} F={relative_fecundity:g} "
        f"d={maternal_transmission:g} s_h={ci_kill_rate:g} "
        f"beta={relative_survival:g} mut={mutation_rate:g} "
        f"binding={binding_affinity:g} bits={lock_key_bits}"
        f"{origin_label}"
    )
    return experiment, engine


def _print_run_start(
    preset_name: str, spec: RunSpec, index: int, total: int
) -> None:
    (
        infected_male,
        infected_female,
        ci_kill_rate,
        ci_rescue_rate,
        relative_fecundity,
        maternal_transmission,
        relative_survival,
        mutation_rate,
        binding_affinity,
        lock_key_bits,
    ) = spec.combination
    hypothesis = spec.hypothesis
    effect = spec.effect
    print(
        f"[{index}/{total}] Starting experiment: "
        f"preset={preset_name}, "
        f"infected males={infected_male:g}, females={infected_female:g}, "
        f"F={relative_fecundity:g}, d={maternal_transmission:g}, "
        f"ci_kill={ci_kill_rate:g}, rescue={ci_rescue_rate:g}, "
        f"beta={relative_survival:g}"
        + (
            f", origin={hypothesis}, effect={effect:g}, "
            f"seed={spec.seed}"
            if hypothesis != "none"
            else ""
        ),
        flush=True,
    )


def _print_run_finished(
    experiment: Experiment, index: int, total: int
) -> None:
    final_infected = (
        experiment.infection_ratio[-1]
        if experiment.infection_ratio
        else None
    )
    threshold_text = (
        "n/a"
        if experiment.predicted_threshold is None
        else f"{experiment.predicted_threshold:.4f}"
    )
    equilibrium_text = (
        "n/a"
        if experiment.predicted_equilibrium is None
        else f"{experiment.predicted_equilibrium:.4f}"
    )
    print(
        f"[{index}/{total}] Finished ({experiment.stop_reason}) "
        f"on day {experiment.simulation_length}; "
        f"final infection ratio: "
        f"{'n/a' if final_infected is None else f'{final_infected:.4f}'}; "
        f"Turelli predicted threshold={threshold_text}, "
        f"equilibrium={equilibrium_text}",
        flush=True,
    )


def _write_run_outputs(
    values: dict[str, object],
    experiment: Experiment,
    index: int,
    total: int,
    display: "ConsoleDisplay | None",
    output_dir: str | None,
) -> None:
    trend_csv = values["trend_csv"]
    if trend_csv:
        trend_path = _trend_output_path(str(trend_csv), index, total)
        write_trend_csv(experiment, trend_path)
        if display is None:
            print(f"Saved {trend_path}", flush=True)
    trend_svg = values["trend_svg"]
    if trend_svg:
        trend_path = _trend_output_path(str(trend_svg), index, total)
        write_trend_svg(experiment, trend_path)
        if display is None:
            print(f"Saved {trend_path}", flush=True)

    if output_dir is not None:
        timestamp = _utc_timestamp()
        path = _unique_output_path(
            output_dir, f"experiment_{timestamp}_{index:04d}"
        )
        if isinstance(experiment.migration_patterns, _DiscardArray):
            experiment.migration_patterns = array("H")
        write_experiment_json(experiment, path)
        if display is None:
            print(f"Saved {path}", flush=True)
        elif display.live:
            pass


def _write_origin_summary(
    origin_records: list[dict[str, object]], output_dir: str | None
) -> None:
    if not origin_records:
        return
    summary = _summarize_origin_records(origin_records)
    print("\n" + _format_origin_summary(summary), flush=True)
    if output_dir is not None:
        timestamp = _utc_timestamp()
        summary_path = os.path.join(
            output_dir, f"origin_summary_{timestamp}.json"
        )
        with open(summary_path, "w", encoding="utf-8") as handle:
            json.dump(
                {"summary": summary, "runs": origin_records},
                handle,
                indent=2,
                allow_nan=False,
            )
        print(f"Saved {summary_path}", flush=True)


def _ensure_utf8_stdout() -> None:
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass


def main(argv: list[str] | None = None) -> int:
    """CLI entry point: resolve presets, build the sweep, run experiments."""
    _ensure_utf8_stdout()
    parser = build_argument_parser()
    args = parser.parse_args(argv)
    preset_name = args.preset
    preset = PRESETS[preset_name]
    resolved = _resolve_parameters(args, preset, parser)
    values = resolved.values
    ta_origin = str(values["ta_origin"])
    seed = values["seed"]
    if seed is not None and ta_origin != "both":
        random.seed(int(seed))

    width = int(values["width"])
    height = int(values["height"])
    shared_terrain = None
    terrain_file = values["terrain_file"]
    if terrain_file:
        try:
            shared_terrain = load_terrain(str(terrain_file), width, height)
        except (OSError, ValueError, json.JSONDecodeError) as exc:
            parser.error(str(exc))
            return 2

    is_study = ta_origin == "both"

    # Display mode: live in a terminal, one final snapshot when redirected,
    # or no grid at all.  See ConsoleDisplay for the alternate-screen logic.
    # Paired origin studies always use compact progress plus the summary table
    # so a dozen runs do not redraw over one another.
    is_tty = bool(getattr(sys.stdout, "isatty", lambda: False)())
    display_mode = str(values["display"])
    if is_study or display_mode == "never":
        display = None
    else:
        display = ConsoleDisplay(
            color=not args.no_color,
            live=is_tty,
            carrying_capacity=int(values["carrying_capacity"]),
            final_only=not is_tty,
        )

    live = display is not None and display.live
    effective_delay = float(values["delay"]) if live else 0.0
    run_specs = _build_run_specs(resolved, shared_terrain)

    if args.no_save:
        output_dir = None
    else:
        output_dir = str(values["output_dir"])
        os.makedirs(output_dir, exist_ok=True)

    gc_was_enabled = gc.isenabled()
    gc.disable()
    exit_code = 0
    origin_records: list[dict[str, object]] = []
    try:
        for index, spec in enumerate(run_specs, start=1):
            if spec.seed is not None:
                random.seed(int(spec.seed))
            experiment, engine = _build_experiment(
                preset_name, resolved, spec, index, len(run_specs)
            )
            # Sweep/no-save runs need only the summary scalars: skip the
            # large per-day strain-history, relatedness and trait series
            # while retaining infection_ratio and final origin-study counts.
            if (
                args.no_save
                and not values["trend_csv"]
                and not values["trend_svg"]
            ):
                experiment.lean_diagnostics = True
            if display is None:
                _print_run_start(preset_name, spec, index, len(run_specs))

            world = World(width, height, spec.terrain)
            if args.no_migration_log:
                experiment.migration_patterns = _DiscardArray()
            engine.run(world, display=display, delay=effective_delay)

            if display is None:
                _print_run_finished(experiment, index, len(run_specs))

            if ta_origin != "none":
                origin_records.append(
                    _origin_run_record(
                        experiment,
                        spec.hypothesis,
                        spec.effect,
                        spec.seed,
                        spec.pair_id,
                    )
                )

            _write_run_outputs(
                values,
                experiment,
                index,
                len(run_specs),
                display,
                output_dir,
            )

        if ta_origin != "none" and origin_records:
            _write_origin_summary(origin_records, output_dir)
    except KeyboardInterrupt:
        exit_code = 130
        print("\nInterrupted.", file=sys.stderr)
    finally:
        if display is not None:
            display.close()
        if gc_was_enabled:
            gc.enable()
    return exit_code


class _DiscardArray:
    """Drop-in append sink used by --no-migration-log."""

    __slots__ = ()

    def append(self, value) -> None:  # noqa: D401 - trivial
        return None


if __name__ == "__main__":
    raise SystemExit(main())
