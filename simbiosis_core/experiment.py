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
        "evolutionary_series",
        "spatial_diagnostics",
        "spatial_history",
        "final_cell_state",
        "introduction_events",
        "_day_eggs_laid",
        "_day_births",
        "_day_natural_deaths",
        "_day_culled",
        "_day_bottleneck_losses",
        "strain_pair_stats",
        "ci_loss_events",
        "lgt_events",
        "host_antidote_capture_events",
        "strain_module_transfer_events",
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
        # Carrier-weighted evolutionary and per-host repertoire diagnostics.
        # These are populated alongside the full (non-lean) daily statistics
        # so targeted drivers can analyze selection and multi-system
        # coexistence without reconstructing everything from strain logs.
        self.evolutionary_series: dict[str, list[float]] = {
            "ciKillRateP10": [],
            "ciKillRateP50": [],
            "ciKillRateP90": [],
            "ciKillRateMean": [],
            "effectiveCiKillRateP50": [],
            "effectiveCiKillRateMean": [],
            "toxinActivityP50": [],
            "metabolicCostP50": [],
            "meanModulesPerHost": [],
            "meanIntactModulesPerHost": [],
            "meanDistinctSystemsPerHost": [],
            "multiSystemHostFraction": [],
            "meanHostAntidoteAlleles": [],
            "multiAntidoteHostFraction": [],
        }
        # Optional spatial/population diagnostics are off by default so the
        # normal sweep and single-run outputs remain compact.
        self.spatial_diagnostics = False
        self.spatial_history: list[dict] = []
        self.final_cell_state: list[list[dict]] = []
        self.introduction_events: list[dict] = []
        self._day_eggs_laid = 0
        self._day_births = 0
        self._day_natural_deaths = 0
        self._day_culled = 0
        self._day_bottleneck_losses = 0
        self.strain_pair_stats: dict[str, list[float]] = {}
        self.ci_loss_events = 0
        self.lgt_events = 0
        self.host_antidote_capture_events = 0
        self.strain_module_transfer_events = 0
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

    @staticmethod
    def _quantile(values: list[float], fraction: float) -> float:
        """Linear-interpolated quantile for a non-empty list."""
        if not values:
            return 0.0
        ordered = sorted(values)
        if len(ordered) == 1:
            return float(ordered[0])
        position = (len(ordered) - 1) * max(0.0, min(1.0, fraction))
        lower = int(math.floor(position))
        upper = int(math.ceil(position))
        if lower == upper:
            return float(ordered[lower])
        weight = position - lower
        return float(
            ordered[lower] * (1.0 - weight) + ordered[upper] * weight
        )

    def note_births(self, eggs: int, surviving: int) -> None:
        """Accumulate eggs laid / surviving offspring for the current day."""
        self._day_eggs_laid += int(max(0, eggs))
        self._day_births += int(max(0, surviving))

    def note_natural_death(self) -> None:
        self._day_natural_deaths += 1

    def note_culled(self, count: int) -> None:
        self._day_culled += int(max(0, count))

    def note_bottleneck_losses(self, count: int) -> None:
        self._day_bottleneck_losses += int(max(0, count))

    def begin_day_metrics(self) -> None:
        """Reset per-day event counters before the daily activity pass."""
        self._day_eggs_laid = 0
        self._day_births = 0
        self._day_natural_deaths = 0
        self._day_culled = 0
        self._day_bottleneck_losses = 0

    def record_evolutionary_day(
        self,
        infected_insects: list,
        all_insects: list,
        params,
    ) -> None:
        """Append carrier-weighted trait and per-host repertoire statistics.

        Trait quantiles are weighted by infected host-strain associations, so
        a strain carried by many hosts contributes proportionally.  Per-host
        repertoire measures ask whether a single mosquito carries multiple
        distinct intact toxin-antitoxin modules (relevant to multi-system
        coexistence, rather than merely counting modules across lineages).
        Host-antidote metrics cover all living hosts, including uninfected
        ones, because chromosomal resistance can spread independently.
        """
        ci_values: list[float] = []
        effective_values: list[float] = []
        activity_values: list[float] = []
        cost_values: list[float] = []
        modules_per_host: list[float] = []
        intact_per_host: list[float] = []
        distinct_per_host: list[float] = []
        multi_host_count = 0
        antidote_counts: list[float] = []
        multi_antidote_count = 0
        # Host-antidote metrics cover every living host, including
        # uninfected hosts, because chromosomal resistance can spread
        # independently of the infection.
        for host in all_insects:
            antidote_count = len(host._antidotes)
            antidote_counts.append(float(antidote_count))
            if antidote_count >= 2:
                multi_antidote_count += 1
        for host in infected_insects:
            host_modules = 0
            intact_modules = 0
            signatures: set[tuple] = set()
            for strain in host._infections:
                ci_values.append(float(getattr(strain, "ci_kill_rate", 0.0)))
                effective_values.append(
                    float(strain.intrinsic_ci_strength(params))
                )
                activity_values.append(
                    float(getattr(strain, "toxin_enzymatic_activity", 1.0))
                )
                cost_values.append(
                    float(getattr(strain, "metabolic_cost", 0.0))
                )
                for module in strain.modules:
                    host_modules += 1
                    if (
                        module.toxin_state == "functional"
                        and module.antitoxin_state == "functional"
                    ):
                        intact_modules += 1
                        signatures.add(
                            (
                                tuple(module.toxin),
                                tuple(module.antitoxin),
                                module.cif_type,
                            )
                        )
            modules_per_host.append(float(host_modules))
            intact_per_host.append(float(intact_modules))
            distinct_per_host.append(float(len(signatures)))
            if len(signatures) >= 2:
                multi_host_count += 1

        host_count = len(infected_insects)
        all_host_count = len(all_insects)
        series = self.evolutionary_series
        series["ciKillRateP10"].append(self._quantile(ci_values, 0.10))
        series["ciKillRateP50"].append(self._quantile(ci_values, 0.50))
        series["ciKillRateP90"].append(self._quantile(ci_values, 0.90))
        series["ciKillRateMean"].append(
            sum(ci_values) / len(ci_values) if ci_values else 0.0
        )
        series["effectiveCiKillRateP50"].append(
            self._quantile(effective_values, 0.50)
        )
        series["effectiveCiKillRateMean"].append(
            sum(effective_values) / len(effective_values)
            if effective_values
            else 0.0
        )
        series["toxinActivityP50"].append(
            self._quantile(activity_values, 0.50)
        )
        series["metabolicCostP50"].append(self._quantile(cost_values, 0.50))
        series["meanModulesPerHost"].append(
            sum(modules_per_host) / host_count if host_count else 0.0
        )
        series["meanIntactModulesPerHost"].append(
            sum(intact_per_host) / host_count if host_count else 0.0
        )
        series["meanDistinctSystemsPerHost"].append(
            sum(distinct_per_host) / host_count if host_count else 0.0
        )
        series["multiSystemHostFraction"].append(
            multi_host_count / host_count if host_count else 0.0
        )
        series["meanHostAntidoteAlleles"].append(
            sum(antidote_counts) / all_host_count if all_host_count else 0.0
        )
        series["multiAntidoteHostFraction"].append(
            multi_antidote_count / all_host_count if all_host_count else 0.0
        )

    def record_spatial_day(
        self,
        world,
        day: int,
        carrying_capacity: int,
    ) -> None:
        """Append a compact spatial/population snapshot for one day."""
        if not self.spatial_diagnostics:
            return
        total_cells = 0
        census = 0
        occupied_cells = 0
        infected_cells = 0
        cell_censuses: list[float] = []
        cell_prevalences: list[float] = []
        infected_prevalences: list[float] = []
        for row in world.map:
            for cell in row:
                total_cells += 1
                count = len(cell.insects)
                if count <= 0:
                    continue
                infected = sum(
                    1 for insect in cell.insects if insect._infections
                )
                occupied_cells += 1
                infected_cells += 1 if infected else 0
                census += count
                cell_censuses.append(float(count))
                prevalence = infected / count
                cell_prevalences.append(prevalence)
                if infected:
                    infected_prevalences.append(prevalence)
        total_capacity = total_cells * max(1, int(carrying_capacity))
        self.spatial_history.append(
            {
                "day": int(day),
                "totalCells": total_cells,
                "census": census,
                "carryingCapacity": total_capacity,
                "occupiedCells": occupied_cells,
                "infectedCells": infected_cells,
                "emptyCells": max(0, total_cells - occupied_cells),
                "meanCellCensus": (
                    census / total_cells if total_cells else 0.0
                ),
                "cellCensusP50": self._quantile(cell_censuses, 0.50),
                "meanCellPrevalence": (
                    sum(cell_prevalences) / occupied_cells
                    if occupied_cells
                    else 0.0
                ),
                "cellPrevalenceP50": self._quantile(
                    cell_prevalences, 0.50
                ),
                "meanInfectedCellPrevalence": (
                    sum(infected_prevalences) / infected_cells
                    if infected_cells
                    else 0.0
                ),
                "eggsLaid": self._day_eggs_laid,
                "births": self._day_births,
                "naturalDeaths": self._day_natural_deaths,
                "culled": self._day_culled,
                "bottleneckLosses": self._day_bottleneck_losses,
            }
        )
        self.begin_day_metrics()

    def record_final_cell_state(self, world) -> None:
        """Store a compact final per-cell state when spatial diagnostics are on."""
        if not self.spatial_diagnostics:
            return
        state = []
        for row in world.map:
            state_row = []
            for cell in row:
                infected = sum(
                    1 for insect in cell.insects if insect._infections
                )
                strain_ids = sorted(
                    {
                        getattr(strain, "strain_id", 0)
                        for insect in cell.insects
                        for strain in insect._infections
                    }
                )
                state_row.append(
                    {
                        "x": cell.x,
                        "y": cell.y,
                        "terrain": cell.terrain_type,
                        "population": len(cell.insects),
                        "infected": infected,
                        "strainIds": strain_ids,
                    }
                )
            state.append(state_row)
        self.final_cell_state = state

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
            "evolutionarySeries": self.evolutionary_series,
            "localRelatednessOverTime": relatedness_series,
            "localRelatedness": relatedness_summary,
            "effectiveFemalePopulationSize": (
                self.effective_female_population_size()
            ),
            "ciLossEvents": self.ci_loss_events,
            "lgtEvents": self.lgt_events,
            "hostAntidoteCaptureEvents": self.host_antidote_capture_events,
            "strainModuleTransferEvents": self.strain_module_transfer_events,
            "horizontalTransferEvents": self.horizontal_transfer_events,
            "bottleneckEvents": self.bottleneck_events,
            "fixationReachedDay": self.fixation_reached_day,
            "finalPopulationSize": self.final_population_size,
            "meanMigrationDistance": self.mean_migration_distance(),
            "migrationDistanceObservations": self.migration_distance_count,
            "introductionEvents": self.introduction_events,
            "spatialDiagnostics": self.spatial_diagnostics,
            "spatialHistory": self.spatial_history,
            "finalCellState": self.final_cell_state,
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
