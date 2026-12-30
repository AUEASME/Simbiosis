"""Mosquito host agent: movement, life history, reproduction and CI."""

from __future__ import annotations

import random

from . import helpers
from .constants import (
    DEFAULT_BINDING_AFFINITY,
    EGG_DEVELOPMENT_MAX_DAYS,
    EGG_DEVELOPMENT_MIN_DAYS,
    MAX_BINDING_AFFINITY,
    MAX_HOST_ANTIDOTES,
)
from .helpers import _bit_match_fraction, _clamp, _host_antidote_match
from .wolbachia import Wolbachia


# ---------------------------------------------------------------------------
# Stored sperm
# ---------------------------------------------------------------------------


class StoredMate:
    """Snapshot of the single male whose sperm a female stores for life.

    Female mosquitoes mate once and keep that male's sperm for every later
    brood.  Using the live male object at each oviposition would let later
    changes to him (death, ageing, horizontal transfer or newly captured host
    antidotes) leak into batches he did not sire.  This class therefore
    snapshots the father's genetic contribution and age at mating:

    * ``_infections`` -- the strains he carried at mating (the source of his
      CI toxins and the strains inherited paternally in the model), kept as
      references to the strain objects present then;
    * ``_antidotes`` -- copies of his chromosomal antidote repertoire;
    * ``baseline_fecundity`` -- his host-quality contribution to offspring;
    * ``age`` -- his age at mating, used if ``--ci-age-decay-rate`` evaluates
      the stored sperm's CI strength.

    ``source_male`` keeps a link to the original male so the diagnostics
    counting each parent's most recent brood (``breeding_successes``) continue
    to work, and ``breeding_successes`` is writable for that update.
    """

    __slots__ = (
        "age",
        "baseline_fecundity",
        "_antidotes",
        "_infections",
        "breeding_successes",
        "source_male",
    )

    def __init__(self, male: "Insect") -> None:
        self.age = male.age
        self.baseline_fecundity = male.baseline_fecundity
        self._antidotes = [list(allele) for allele in male._antidotes]
        self._infections = list(male._infections)
        self.breeding_successes = 0.0
        self.source_male = male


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

    Mating happens over land.  A female mates at most once: the chosen male's
    genetic contribution is stored in ``stored_mate`` (a ``StoredMate``
    snapshot) and reused for every later brood.  A female takes blood meals on
    land; each meal starts an egg-development countdown of
    ``EGG_DEVELOPMENT_MIN_DAYS``-``EGG_DEVELOPMENT_MAX_DAYS`` days
    (``egg_development``).  Once it reaches zero and she has stored sperm, she
    seeks a water cell to lay a brood.  Laying resets her blood/development
    state, starts the 4-day post-oviposition cooldown and counts one clutch;
    stored sperm remains available for later batches.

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
        "egg_development",
        "stored_mate",
        "breeding_successes",
    )

    def __init__(
        self,
        dad: "Insect | StoredMate | None" = None,
        mom: "Insect | None" = None,
        params: "ExperimentParams | None" = None,
    ) -> None:
        # 0 = female, 1 = male.
        rand = helpers._rand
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

        # Life-cycle state.  Mosquitoes mature after 14 days.  Females take a
        # blood meal on land, wait ``egg_development`` days for eggs to mature,
        # then lay in a water cell.  Mating occurs once over land; the father's
        # contribution is stored in ``stored_mate`` for all future broods.
        self.age = 0
        self.breeding_cooldown = 0
        self.clutches = 0
        self.blood = 0
        self.egg_development = 0
        self.stored_mate: StoredMate | None = None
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

    @property
    def mated(self) -> bool:
        """Whether this insect has mated (and stores that male's sperm)."""
        return self.stored_mate is not None

    def receive_mate(self, male: "Insect") -> bool:
        """Mate with ``male`` once and store a snapshot of his contribution.

        Female mosquitoes mate once in their lifetime and retain the sperm to
        fertilise all later egg batches.  A second call is ignored; the first
        male's ``StoredMate`` snapshot remains in ``stored_mate``.  Returns
        True when this call established the stored mating, False if the
        female was already mated.
        """
        if self.sex != 0 or self.stored_mate is not None:
            return False
        self.stored_mate = StoredMate(male)
        return True

    def take_blood_meal(self) -> None:
        """Record a blood meal and schedule egg development (2-5 days).

        ``egg_development`` is drawn uniformly from the inclusive integer
        range ``EGG_DEVELOPMENT_MIN_DAYS..EGG_DEVELOPMENT_MAX_DAYS`` (2..5).
        It is decremented at the end of each mature day in ``age_up``; while
        positive the female carries developing eggs, and once it reaches zero
        she seeks water to lay.  ``blood`` remains 1 until oviposition resets
        both fields.
        """
        self.blood = 1
        span = EGG_DEVELOPMENT_MAX_DAYS - EGG_DEVELOPMENT_MIN_DAYS + 1
        delay = EGG_DEVELOPMENT_MIN_DAYS + int(helpers._rand() * span)
        self.egg_development = min(EGG_DEVELOPMENT_MAX_DAYS, delay)

    def ready_to_lay(self) -> bool:
        """Whether the female has sperm, mature eggs and is out of cooldown.

        Spatial location is checked separately by the caller: eggs are laid
        only in a water cell.  A female must be mature (``age > 14``), have
        stored sperm from her single mating, have taken blood
        (``blood > 0``), have completed egg development
        (``egg_development <= 0``), and be past the post-oviposition cooldown.
        Clutch-count limits are enforced by ``reproduce`` and the engine.
        """
        return (
            self.sex == 0
            and self.age > 14
            and self.stored_mate is not None
            and self.blood > 0
            and self.egg_development <= 0
            and self.breeding_cooldown < 1
        )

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
        """Whether this insect may enter cell ``(x, y)``.

        Traversability is a continuous function of the destination cell's
        elevation (``MapCell.traversal_probability``): water and flat land are
        always passable, while progressively higher land is harder to enter.
        Legacy ``mountain`` maps are converted to elevation 1.0 by
        ``World``, so at the default minimum traversal probability of 0.25
        they retain the old 0.25 chance without a special case here.  This
        method and ``move_to_cell`` share the same cell helper and consume at
        most one random draw per attempted entry.
        """
        destination = world.map[y][x]
        probability = destination.traversal_probability(
            world.elevation_min_traversal_probability
        )
        if probability <= 0.0:
            return False
        if probability >= 1.0:
            return True
        return helpers._rand() < probability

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
        destination = world_map[y][x]
        probability = destination.traversal_probability(
            world.elevation_min_traversal_probability
        )
        # Maximum elevation can be configured as completely impassable.
        if probability <= 0.0:
            return False
        # Only elevated land consumes a random draw: flat land and water are
        # certain passages, and the configured minimum traversal probability
        # applies as elevation approaches 1.0.
        if probability < 1.0 and helpers._rand() >= probability:
            return False

        world_map[original_y][original_x].insects.remove(self)
        destination.insects.append(self)
        self.x = x
        self.y = y
        return True

    def migrate(self, world: "World", migration_rate: float = 1.0) -> None:
        """Move, feed and seek an oviposition site for one day.

        ``migration_rate`` is the probability an insect performs its normal
        daily movement pass; the default 1.0 leaves RNG consumption unchanged.
        Lower values model spatially structured or low-dispersal populations
        (Rankin et al. 2012; Turelli et al. 2022).

        Only mature females have reproductive movement priorities.  An unfed
        female outside her cooldown seeks land to take a blood meal; a mated
        female whose eggs have finished developing seeks water to lay.  Male
        and other insects use only the general density/random movement below,
        so males never actively seek water.  Mating itself occurs over land
        in the engine's daily mating step, not during this movement method.
        """
        rand = helpers._rand
        if migration_rate < 1.0 and rand() >= migration_rate:
            return
        original_x = self.x
        original_y = self.y
        x = original_x
        y = original_y
        grid = world.map
        terrain_type = grid[y][x].terrain_type
        move = self.move_to_cell

        # Only mature females take blood meals and seek oviposition sites.
        # Immature insects and males continue directly to general movement.
        if self.sex == 0 and self.age > 14:
            # 1. Blood feeding.  A female that is not in post-oviposition
            #    cooldown and has not yet taken a blood meal must be on land.
            #    If she is on water, move one step toward the nearest land;
            #    once on land, her chance of finding a human host is the
            #    cell's population-dependent blood-meal probability.  A
            #    successful feed records blood=1 and starts the 2-5 day egg
            #    development countdown, so she does not immediately head for
            #    water on the same day.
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
                    probability = grid[y][x].blood_meal_probability()
                    if probability >= 1.0 or rand() < probability:
                        self.take_blood_meal()

            # 2. Oviposition movement.  Only a mated female with a blood meal
            #    whose egg_development counter has reached zero is gravid.
            #    On land she moves toward the nearest water; if already on
            #    water she stays put so the engine can lay the brood after
            #    movement completes.  Unmated or still-developing females
            #    simply use general movement below.
            if (
                self.breeding_cooldown < 1
                and self.blood > 0
                and self.egg_development <= 0
                and self.stored_mate is not None
            ):
                if terrain_type == "water":
                    return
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
        """Advance age/cooldown/egg development and apply age-specific mortality.

        For mature insects this also ticks down ``breeding_cooldown`` (the
        4-day post-oviposition refractory period) and ``egg_development``
        (the 2-5 day delay after a blood meal before eggs are ready to lay).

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
        if age > 14:
            if self.breeding_cooldown > 0:
                self.breeding_cooldown -= 1
            # Eggs develop for 2-5 days after a blood meal.  Decrement at the
            # end of each mature day, so a meal taken on day D with delay N
            # yields a gravid, ready-to-lay female on day D + N.
            if self.egg_development > 0:
                self.egg_development -= 1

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

        if helpers._rand() < (1.0 - daily_survival):
            self._die(world, experiment)

    def _die(self, world: "World", experiment: "Experiment") -> None:
        world.map[self.y][self.x].insects.remove(self)
        experiment.record_migration(self)
        experiment.note_natural_death()

    def reproduce(
        self,
        mate: "Insect | StoredMate",
        world: "World",
        params: "ExperimentParams",
        experiment: "Experiment | None" = None,
        day: int = 0,
    ) -> None:
        """Lay one brood using ``mate`` (an actual male or stored sperm).

        In the engine this is called only after a mature female has mated
        over land (``stored_mate`` holds a ``StoredMate`` snapshot), taken a
        blood meal, completed the 2-5 day egg-development period, and reached
        a water cell.  The same stored male is reused for every subsequent
        brood until her clutch cap; a new blood meal and development cycle is
        required for each batch.  Direct callers (tests) may still pass an
        explicit male object.  Laying resets ``blood`` and
        ``egg_development`` and starts the 4-day cooldown.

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
            cooldown = max(1, cooldown + int((2.0 * helpers._rand() - 1.0) * jitter))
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
            surviving = helpers._binomial(count, hatch)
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
            experiment.note_births(eggs, surviving_total)

        self.breeding_successes = float(surviving_total)
        mate.breeding_successes = float(surviving_total)
        # A stored-sperm snapshot keeps a link to the original father so
        # daily reproductive-success diagnostics still see his contribution
        # when he is alive; the snapshot itself stays frozen at mating time.
        source_male = getattr(mate, "source_male", None)
        if source_male is not None:
            source_male.breeding_successes = float(surviving_total)
        # Oviposition completes the current reproductive cycle: the female
        # must feed again and develop a new batch before her next clutch.
        # Stored sperm remains available for that next batch.
        self.blood = 0
        self.egg_development = 0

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
            count = helpers._binomial(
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
                count = helpers._binomial(eggs, strain.effective_transmission(params))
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
        dad: "Insect | StoredMate",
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
        dad: "Insect | StoredMate",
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
                    if curing_rate > 0.0 and helpers._rand() < curing_rate:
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
                    and helpers._rand() < paternal_rate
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
