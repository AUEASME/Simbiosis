"""Simulation engine: daily lifecycle, population regulation and recording."""

from __future__ import annotations

import copy
import math
import random
import time

from . import helpers
from .constants import (
    DEFAULT_DAYS,
    DEFAULT_FIXATION_THRESHOLD,
    DEFAULT_FIXATION_WINDOW,
    MAX_MODULES,
)
from .experiment import Experiment
from .experiment_params import ExperimentParams
from .helpers import _clamp, _shuffle
from .insects import Insect
from .lineage import _next_strain_id, _note_strain_id, _reset_strain_ids
from .strain_seeding import StrainSeed
from .wolbachia import Wolbachia
from .world import World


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

    selected = [valid_males[int(helpers._rand() * len(valid_males))] for _ in range(k)]
    selected.sort(key=lambda male: male.baseline_fecundity, reverse=True)

    top_quality = selected[0].baseline_fecundity
    top_males = [
        male for male in selected if male.baseline_fecundity == top_quality
    ]
    if not top_males:
        return selected[0] or None
    return top_males[int(helpers._rand() * len(top_males))]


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
        experiment.well_mixed = bool(params.well_mixed)
        # Optional targeted multi-strain introductions.  Existing founder
        # logic is untouched when this list is empty.
        self.strain_seeds: list[StrainSeed] = []
        self._applied_seed_indices: set[int] = set()
        # Fixation definition: prevalence must stay at or above the threshold
        # for ``fixation_window`` consecutive simulated days.
        self.fixation_threshold = fixation_threshold
        self.fixation_window = fixation_window

    def add_strain_seed(self, seed: StrainSeed) -> None:
        """Register a targeted strain introduction before ``run`` starts."""
        if seed.sex not in ("both", "male", "female"):
            raise ValueError("StrainSeed.sex must be 'both', 'male' or 'female'.")
        if seed.target not in ("uninfected", "any"):
            raise ValueError(
                "StrainSeed.target must be 'uninfected' or 'any'."
            )
        if (seed.count is None) == (seed.fraction is None):
            raise ValueError(
                "StrainSeed requires exactly one of count or fraction."
            )
        if seed.day < 0:
            raise ValueError("StrainSeed.day must be non-negative.")
        self.strain_seeds.append(seed)

    def _seed_params(self, seed: StrainSeed) -> ExperimentParams:
        """Clone experiment params and apply strain-specific overrides."""
        custom = copy.copy(self.params)
        for name, value in seed.overrides.items():
            if not hasattr(custom, name):
                raise ValueError(
                    f"StrainSeed {seed.name!r}: unknown parameter {name!r}."
                )
            setattr(custom, name, value)
        return custom

    def _apply_due_strain_seeds(
        self,
        world: World,
        all_insects: list[Insect],
        day: int,
    ) -> None:
        """Apply scheduled targeted strain introductions for ``day``."""
        for index, seed in enumerate(self.strain_seeds):
            if index in self._applied_seed_indices or seed.day != day:
                continue
            self._applied_seed_indices.add(index)
            custom_params = self._seed_params(seed)
            template = Wolbachia(custom_params)
            self.experiment.register_strain(
                template, origin=f"introduction:{seed.name}"
            )
            if seed.sex == "male":
                candidates = [host for host in all_insects if host.sex == 1]
            elif seed.sex == "female":
                candidates = [host for host in all_insects if host.sex == 0]
            else:
                candidates = list(all_insects)
            if seed.target == "uninfected":
                candidates = [
                    host for host in candidates if not host._infections
                ]
            if seed.count is not None:
                requested = max(0, int(seed.count))
            else:
                requested = int(
                    round(len(candidates) * max(0.0, float(seed.fraction)))
                )
            count = min(requested, len(candidates))
            chosen = (
                random.sample(candidates, count) if count > 0 else []
            )
            infected_now = 0
            for host in chosen:
                before = len(host._infections)
                host.introduce_infection(
                    custom_params, template, allow_additional=True
                )
                if len(host._infections) > before:
                    infected_now += 1
            self.experiment.introduction_events.append(
                {
                    "day": int(day),
                    "name": seed.name,
                    "strainId": template.strain_id,
                    "requested": requested,
                    "infected": infected_now,
                    "eligibleHosts": len(candidates),
                    "sex": seed.sex,
                    "target": seed.target,
                    "overrides": dict(seed.overrides),
                }
            )

    def _select_mate(self, eligible_males: list[Insect]):
        """Pick one mature male according to the configured mating mode."""
        if not eligible_males:
            return None
        if self.mating_mode == "tournament":
            return k_tournament_with_replacement(eligible_males, 3)
        # Random mating as assumed in Fine (1978) and Turelli (1994).
        return eligible_males[int(helpers._rand() * len(eligible_males))]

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
        removed = cell_insects[self.carrying_capacity :]
        for insect in removed:
            self.experiment.record_migration(insect)
        self.experiment.note_culled(len(removed))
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
        params = self.params
        horizontal_rate = params.horizontal_transmission_rate
        lgt_rate = params.lgt_rate
        capture_rate = params.host_antidote_capture_rate
        transfer_rate = params.strain_module_transfer_rate
        if capture_rate < 0.0:
            capture_rate = lgt_rate
        if transfer_rate < 0.0:
            transfer_rate = lgt_rate
        if (
            horizontal_rate <= 0.0
            and capture_rate <= 0.0
            and transfer_rate <= 0.0
        ):
            return

        for row in world.map:
            for cell in row:
                insects = cell.insects
                if not insects:
                    continue
                if horizontal_rate > 0.0:
                    self._horizontal_transmission_cell(insects, horizontal_rate)
                if capture_rate > 0.0 or transfer_rate > 0.0:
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
            donor, transfer_rate = donors[int(helpers._rand() * len(donors))]
            if helpers._rand() < _clamp(transfer_rate * density, 0.0, 1.0):
                clone = donor.binary_fission(0.0)
                host._infections.append(clone)
                experiment.register_strain(clone)
                experiment.horizontal_transfer_events += 1

    def _capture_host_antidote(
        self, host: Insect, experiment: Experiment
    ) -> None:
        """Capture one donor toxin specificity as host chromosomal antidote."""
        infections = host._infections
        donor = infections[int(helpers._rand() * len(infections))]
        donor_module = next(
            (m for m in donor.modules if m.toxin_state == "functional"),
            None,
        )
        if donor_module is not None and host.capture_antidote(
            donor_module.toxin
        ):
            experiment.lgt_events += 1
            experiment.host_antidote_capture_events += 1

    def _transfer_intact_module(
        self, host: Insect, experiment: Experiment
    ) -> None:
        """Transfer one intact TA module between co-infecting strains."""
        infections = host._infections
        count = len(infections)
        donor_index = int(helpers._rand() * count)
        other_index = (
            donor_index + 1 + int(helpers._rand() * (count - 1))
        ) % count
        donor = infections[donor_index]
        recipient = infections[other_index]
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
            return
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
                int(helpers._rand() * len(transfer.modules))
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
        infections[other_index] = transfer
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
        experiment.strain_module_transfer_events += 1

    def _apply_lgt_cell(self, insects: list[Insect], lgt_rate: float) -> None:
        """Apply lateral transfer and host-antidote capture within one cell.

        The legacy behavior uses one shared LGT draw and applies both host
        antidote capture and intact-module transfer as before.  When either
        process has an explicit rate other than the -1 ``--lgt-rate``
        sentinel, the two processes are sampled independently so targeted
        experiments can isolate them.
        """
        experiment = self.experiment
        params = self.params
        capture_rate = params.host_antidote_capture_rate
        transfer_rate = params.strain_module_transfer_rate
        separate_controls = capture_rate >= 0.0 or transfer_rate >= 0.0
        if capture_rate < 0.0:
            capture_rate = lgt_rate
        if transfer_rate < 0.0:
            transfer_rate = lgt_rate
        for host in insects:
            if len(host._infections) < 2:
                continue
            if separate_controls:
                if (
                    capture_rate > 0.0
                    and helpers._rand() < capture_rate
                ):
                    self._capture_host_antidote(host, experiment)
                if (
                    transfer_rate > 0.0
                    and helpers._rand() < transfer_rate
                ):
                    self._transfer_intact_module(host, experiment)
                continue
            if helpers._rand() >= lgt_rate:
                continue
            count = len(host._infections)
            donor_index = int(helpers._rand() * count)
            other_index = (
                donor_index + 1 + int(helpers._rand() * (count - 1))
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
                experiment.host_antidote_capture_events += 1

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
                    int(helpers._rand() * len(transfer.modules))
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
            experiment.strain_module_transfer_events += 1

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
                    removed = insects[keep:]
                    for insect in removed:
                        self.experiment.record_migration(insect)
                    self.experiment.note_bottleneck_losses(len(removed))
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
            removed = all_insects[total_capacity:]
            for insect in removed:
                self.experiment.record_migration(insect)
            self.experiment.note_culled(len(removed))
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
        """Run one daily insect activity pass over the whole population.

        In the spatial model the order is:

        1. Randomise processing order and let every insect ``migrate``.  Only
           mature females move purposefully (toward land for a blood meal or
           toward water when gravid); males use density/random movement and
           never actively seek water.
        2. Index mature males by their post-movement cell.
        3. For each mature female on land, if she has not mated yet, choose a
           local mature male and store his sperm once (``receive_mate``).
           Mating never happens on water.
        4. For each female on water that is mated, blood-fed, past egg
           development and out of cooldown, lay one brood using the stored
           sperm (``reproduce``).
        5. Age every insect (which ticks down cooldowns and egg development)
           and then apply horizontal transfer/LGT.

        Well-mixed mode keeps a global mating pool with no spatial land/water
        or human-density constraints, but still enforces one lifetime mating
        with stored sperm and the 2-5 day egg-development delay.
        """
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
                if insect.sex == 0 and insect.age > 14:
                    # Females mate once; the global male pool represents the
                    # panmictic mating pool because there is no land/water
                    # spatial structure in this mode.
                    if insect.stored_mate is None:
                        eligible_males = [
                            male for male in all_males if male.age > 14
                        ]
                        mate = select_mate(eligible_males)
                        if mate is not None:
                            insect.receive_mate(mate)
                    # With no spatial map there is no human-density gradient
                    # or land/water seeking; assume a blood meal is available
                    # whenever the female is out of cooldown and not already
                    # carrying a batch.  The same 2-5 day development delay
                    # still applies before she can lay.
                    if insect.breeding_cooldown < 1 and insect.blood < 1:
                        insect.take_blood_meal()
                    if insect.ready_to_lay() and (
                        max_clutches <= 0 or insect.clutches < max_clutches
                    ):
                        reproduce(
                            insect,
                            insect.stored_mate,
                            world,
                            params,
                            experiment,
                            day,
                        )
                age_up(insect, world, experiment, params)
            self._apply_horizontal_and_lgt(world, day)
            return

        width = self.width
        height = self.height
        # Randomize processing order so early/late cells do not bias events.
        _shuffle(population)
        migration_rate = params.migration_rate
        for insect in population:
            migrate(insect, world, migration_rate)

        # Index mature males *after* movement: mating occurs over land in the
        # cell where the pair actually ends the movement phase, not in their
        # pre-migration cells.  Only land cells are used for mating below, so
        # a male that happens to be over water cannot mate there.
        males: list[list[list[Insect]]] = [
            [[] for _ in range(width)] for _ in range(height)
        ]
        for insect in population:
            if insect.sex == 1 and insect.age > 14:
                males[insect.y][insect.x].append(insect)

        for insect in population:
            if insect.sex == 0 and insect.age > 14:
                y = insect.y
                x = insect.x
                cell = world_map[y][x]
                # Mating over land, at most once per female.  The selected
                # male's strains, antidotes, host quality and age are frozen
                # in a StoredMate snapshot reused for all future broods.
                if cell.terrain_type != "water" and insect.stored_mate is None:
                    mate = select_mate(males[y][x])
                    if mate is not None:
                        insect.receive_mate(mate)
                # Oviposition: only a mated, blood-fed female whose eggs have
                # fully developed lays, and only on a water cell.  The stored
                # mate supplies the father's half of every brood; each brood
                # requires a new blood meal/development cycle and counts
                # toward --max-clutches.
                if (
                    cell.terrain_type == "water"
                    and insect.ready_to_lay()
                    and (max_clutches <= 0 or insect.clutches < max_clutches)
                ):
                    reproduce(
                        insect,
                        insect.stored_mate,
                        world,
                        params,
                        experiment,
                        day,
                    )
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
            if helpers._rand() < percent:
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
                if helpers._rand() < antidote_rate:
                    donor = founder_strains[int(helpers._rand() * len(founder_strains))]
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
        experiment.record_evolutionary_day(
            infected_insects, all_insects, params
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
        for insect in all_insects:
            experiment.record_migration(insect)
        experiment.record_final_cell_state(world)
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
        if experiment.spatial_diagnostics:
            experiment.record_spatial_day(world, 0, self.carrying_capacity)

        while True:
            # Apply any targeted strain introductions scheduled for this day
            # before counting infection status and recording daily totals.
            if self.strain_seeds:
                self._apply_due_strain_seeds(
                    world, all_insects, current_day
                )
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
            experiment.begin_day_metrics()
            self._insect_day(all_insects, world, current_day)

            if (
                bottleneck_period > 0
                and (current_day + 1) % bottleneck_period == 0
            ):
                self._apply_bottleneck(world)

            all_insects = self._regulate_population(world, all_insects)
            current_day += 1
            if experiment.spatial_diagnostics:
                experiment.record_spatial_day(
                    world, current_day, self.carrying_capacity
                )
            self._draw_frame(display, world, current_day, all_insects, delay)

            if fixation_reached and post_fixation_remaining > 0:
                post_fixation_remaining -= 1
                if post_fixation_remaining <= 0:
                    break

        return self._finalize_experiment(
            world, display, all_insects, stop_reason, current_day,
            fixation_reached_day,
        )
