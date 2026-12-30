"""Static constants and defaults shared by the model, options and CLI.

The comments retain the paper and project-note references for each
biological parameter.
"""

from __future__ import annotations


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

# A female mosquito does not lay immediately after a blood meal: her eggs
# need a few days to develop fully.  Each successful blood meal schedules
# oviposition after a random integer delay in this inclusive range (uniformly
# 2, 3, 4 or 5 days), after which she seeks a water cell and lays the batch.
EGG_DEVELOPMENT_MIN_DAYS = 2
EGG_DEVELOPMENT_MAX_DAYS = 5

# By default the simulation stops as soon as fixation/near-fixation is
# detected.  A positive value keeps recording for this many days afterwards
# so CI loss/mutation can reveal post-fixation collapse or cycles, as asked
# in background/notes/2024-08-08.md and the 2026-08-04 short-term task.
DEFAULT_POST_FIXATION_DAYS = 0

# Probability of entering land at the maximum elevation of 1.0.  Traversal
# probability decreases linearly from 1.0 at elevation 0 to this value at
# elevation 1.  The default (0.25) preserves the historical mountain barrier.
DEFAULT_ELEVATION_MIN_TRAVERSAL_PROBABILITY = 0.25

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
