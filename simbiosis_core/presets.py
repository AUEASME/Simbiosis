"""Named parameter presets for the simulation scenarios."""

from __future__ import annotations

from .constants import HYPOMORPH_ACTIVITY_FACTOR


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
