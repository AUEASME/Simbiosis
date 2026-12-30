"""Recorded experiment state, time series and diagnostics."""

from __future__ import annotations

import math
from array import array
from datetime import datetime, timezone

from .helpers import _estimate_oscillation_period, _series_stats
from .lineage import _note_strain_id
from .wolbachia import Wolbachia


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
        "migration_distances",
        "migration_distance_sum",
        "migration_distance_count",
        "well_mixed",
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

        # Flat array of (initial x, initial y, final x, final y) per
        # mosquito life, plus the matching net Euclidean displacement in
        # cell units.  The aggregate is maintained separately so it remains
        # available when --no-migration-log discards the per-insect arrays.
        self.migration_patterns = array("H")
        self.migration_distances = array("d")
        self.migration_distance_sum = 0.0
        self.migration_distance_count = 0
        self.well_mixed = False
        self.simulation_length = 0
        self.stop_reason = ""
        self.lean_diagnostics = False
        self.final_complete_carriers = 0
        self.final_functional_ci_carriers = 0

    def record_migration(self, insect) -> None:
        """Record one mosquito's lifetime net displacement and coordinates.

        Called when an insect dies, is culled, or survives to the end of the
        simulation.  Distance is the Euclidean displacement from the cell
        where it was born/initialised to its final cell, in cell units.  In
        well-mixed mode positions are randomly redistributed each day, so
        there is no meaningful spatial migration record and the metric is
        left as not applicable.
        """
        if self.well_mixed:
            return
        dx = insect.x - insect.initial_x
        dy = insect.y - insect.initial_y
        distance = math.hypot(dx, dy)
        patterns = self.migration_patterns
        patterns.append(insect.initial_x)
        patterns.append(insect.initial_y)
        patterns.append(insect.x)
        patterns.append(insect.y)
        self.migration_distances.append(distance)
        self.migration_distance_sum += distance
        self.migration_distance_count += 1

    def mean_migration_distance(self) -> float | None:
        """Mean lifetime net displacement in cell units, or None if unset."""
        if self.migration_distance_count <= 0:
            return None
        return self.migration_distance_sum / self.migration_distance_count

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
            "meanMigrationDistance": self.mean_migration_distance(),
            "migrationDistanceObservations": self.migration_distance_count,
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
