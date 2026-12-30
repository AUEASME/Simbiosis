"""Spatial world, cells, terrain generation/loading and human population layers."""

from __future__ import annotations

import json
import math
from dataclasses import dataclass

from . import helpers
from .constants import DEFAULT_ELEVATION_MIN_TRAVERSAL_PROBABILITY
from .insects import Insect


# ---------------------------------------------------------------------------
# Map-generation defaults
# ---------------------------------------------------------------------------

# The historical calibration expects about one sixteenth of the cells to be
# water.  The Perlin threshold is computed from the actual noise values so the
# generated map hits this fraction as closely as integer cell counts allow.
DEFAULT_WATER_FRACTION = 0.0625

# Default probability of entering maximum-elevation land.  Kept as a module
# alias for backward compatibility; experiments can override it with
# --elevation-min-traversal-probability.
ELEVATION_MIN_TRAVERSAL_PROBABILITY = (
    DEFAULT_ELEVATION_MIN_TRAVERSAL_PROBABILITY
)

# Low-human cells are not completely sterile either: even sparsely populated
# land has some chance of providing a blood meal.  The highest-human cells
# always succeed; legacy terrain maps use human_population = 1.0 everywhere on
# land, preserving the previous immediate-blood-meal behaviour.
BLOOD_MEAL_MIN_PROBABILITY = 0.05

# Perlin-noise parameters for the generated terrain and human-population
# layers.  A low frequency (three noise cells across the smaller map
# dimension) makes smooth, large lakes and population patches instead of
# per-cell speckle; two octaves add a little coastline/neighbourhood detail.
_TERRAIN_NOISE_OCTAVES = 2
_TERRAIN_NOISE_PERSISTENCE = 0.5
_TERRAIN_NOISE_SCALE_DIVISOR = 3.0
_MIN_NOISE_CELL_SCALE = 3.0


@dataclass
class TerrainMap:
    """Three aligned cell layers describing a generated or loaded map.

    ``terrain`` contains only the passable/water classification
    (``"grass"`` or ``"water"``).  ``elevation`` holds a normalized
    ``[0, 1]`` land height or ``None`` on water; higher values make a cell
    progressively harder to enter.  ``human_population`` is a normalized
    ``[0, 1]`` human-density layer with ``0.0`` on every water cell, because
    people do not live on water.  Keeping the three layers separate preserves
    the simple string terrain matrix used by nearest-water/land lookup,
    display, and legacy ``--terrain-file`` input while giving the movement and
    blood-meal code access to the continuous fields.
    """

    terrain: list[list[str]]
    elevation: list[list[float | None]]
    human_population: list[list[float]]

    @property
    def width(self) -> int:
        return len(self.terrain[0]) if self.terrain else 0

    @property
    def height(self) -> int:
        return len(self.terrain)


# ---------------------------------------------------------------------------
# World
# ---------------------------------------------------------------------------


class MapCell:
    __slots__ = (
        "x",
        "y",
        "terrain_type",
        "elevation",
        "elevation_min_traversal_probability",
        "human_population",
        "nitrogen_in_environment",
        "amino_acids_to_analogues_ratio",
        "insects",
    )

    def __init__(self) -> None:
        self.x = 0
        self.y = 0
        self.terrain_type = "grass"
        # Continuous map layers.  The defaults preserve the old flat, fully
        # populated map behaviour for cells constructed directly in tests or by
        # older callers; World overwrites them from its TerrainMap and
        # experiment elevation parameter.
        self.elevation: float | None = 0.0
        self.elevation_min_traversal_probability = (
            ELEVATION_MIN_TRAVERSAL_PROBABILITY
        )
        self.human_population = 1.0
        # Resource fields used by condition-dependent biotin provisioning
        # and thermal microclimate.
        self.nitrogen_in_environment = helpers._rand()
        self.amino_acids_to_analogues_ratio = helpers._rand()
        self.insects: list[Insect] = []

    def traversal_probability(
        self,
        min_traversal_probability: float | None = None,
    ) -> float:
        """Probability that an insect can enter this cell.

        Water is always passable (insects can fly over it), while land is
        progressively harder to enter as ``elevation`` rises from 0 to 1.
        ``min_traversal_probability`` is the probability of entering maximum
        elevation (1.0); it is configurable per world/experiment.  Water and
        flat land return exactly 1.0, allowing callers to skip an RNG draw;
        only elevated land consumes one random number per attempted move.
        """
        if self.terrain_type == "water":
            return 1.0
        elevation = self.elevation
        if elevation is None:
            elevation = 0.0
        elevation = max(0.0, min(1.0, elevation))
        if min_traversal_probability is None:
            min_traversal_probability = (
                self.elevation_min_traversal_probability
            )
        p_min = max(0.0, min(1.0, float(min_traversal_probability)))
        return 1.0 - elevation * (1.0 - p_min)

    def blood_meal_probability(self) -> float:
        """Probability a blood-seeking female finds a meal in this cell per day.

        Humans live only on land, so water returns 0.0.  On land the chance
        increases linearly with ``human_population`` from
        ``BLOOD_MEAL_MIN_PROBABILITY`` at zero density to exactly 1.0 at the
        highest density.  A legacy map (uniform density 1.0) therefore keeps
        the original immediate-blood-meal behaviour without consuming an extra
        random draw.
        """
        if self.terrain_type == "water":
            return 0.0
        human_population = max(0.0, min(1.0, self.human_population))
        if human_population >= 1.0:
            return 1.0
        if human_population <= 0.0:
            return BLOOD_MEAL_MIN_PROBABILITY
        return BLOOD_MEAL_MIN_PROBABILITY + (
            1.0 - BLOOD_MEAL_MIN_PROBABILITY
        ) * human_population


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


def _flat_terrain_map(width: int, height: int) -> TerrainMap:
    """Return the neutral all-grass map used when no terrain is supplied."""
    return TerrainMap(
        terrain=[["grass"] * width for _ in range(height)],
        elevation=[[0.0] * width for _ in range(height)],
        human_population=[[1.0] * width for _ in range(height)],
    )


def _terrain_map_from_legacy(terrain: list[list[str]]) -> TerrainMap:
    """Convert an old-style string terrain matrix into a TerrainMap.

    Legacy maps only distinguished ``grass``, ``water`` and ``mountain``.
    They had no continuous elevation or human-density layers, so the conversion
    deliberately preserves their old behaviour:

    * ``water`` stays water with no elevation and no humans.
    * ``mountain`` becomes land at maximum elevation (probability 0.25 of
      entering at the default elevation parameter, preserving the old mountain
      rule) with the legacy uniform human density.
    * ``grass`` (and any unrecognised legacy value, as before) becomes
      lowland with elevation 0.0 and uniform human population 1.0, which makes
      every land cell immediately yield a blood meal just as before.

    ``World`` and ``load_terrain`` both use this helper so explicit maps from
    ``--terrain-file`` remain a backwards-compatible legacy mode.
    """
    height = len(terrain)
    width = len(terrain[0]) if height else 0
    normalized_terrain: list[list[str]] = []
    elevation: list[list[float | None]] = []
    human_population: list[list[float]] = []
    for y in range(height):
        terrain_row = terrain[y]
        normalized_terrain_row: list[str] = []
        elevation_row: list[float | None] = []
        human_row: list[float] = []
        for x in range(width):
            value = terrain_row[x]
            if value == "water":
                normalized_terrain_row.append("water")
                elevation_row.append(None)
                human_row.append(0.0)
            elif value == "mountain":
                normalized_terrain_row.append("grass")
                elevation_row.append(1.0)
                human_row.append(1.0)
            else:
                # ``grass`` and unknown values both mean ordinary flat land.
                normalized_terrain_row.append("grass")
                elevation_row.append(0.0)
                human_row.append(1.0)
        normalized_terrain.append(normalized_terrain_row)
        elevation.append(elevation_row)
        human_population.append(human_row)
    return TerrainMap(
        terrain=normalized_terrain,
        elevation=elevation,
        human_population=human_population,
    )


def _validate_terrain_dimensions(
    terrain_map: TerrainMap, width: int, height: int
) -> None:
    """Raise a clear error when a TerrainMap does not match the world size."""
    if len(terrain_map.terrain) != height or any(
        len(row) != width for row in terrain_map.terrain
    ):
        raise ValueError(
            f"Terrain map must be {height}x{width}, got "
            f"{terrain_map.height}x{terrain_map.width}."
        )
    for name, matrix in (
        ("elevation", terrain_map.elevation),
        ("human_population", terrain_map.human_population),
    ):
        if len(matrix) != height or any(len(row) != width for row in matrix):
            raise ValueError(
                f"Terrain map {name} layer must be {height}x{width}."
            )


class World:
    def __init__(
        self,
        width: int,
        height: int,
        terrain: TerrainMap | list[list[str]] | None = None,
        elevation_min_traversal_probability: float = (
            ELEVATION_MIN_TRAVERSAL_PROBABILITY
        ),
    ) -> None:
        if not 0.0 <= elevation_min_traversal_probability <= 1.0:
            raise ValueError(
                "elevation_min_traversal_probability must be between 0 and 1."
            )
        self.width = width
        self.height = height
        self.elevation_min_traversal_probability = float(
            elevation_min_traversal_probability
        )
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

        if terrain is None:
            terrain_map = _flat_terrain_map(width, height)
        elif isinstance(terrain, TerrainMap):
            _validate_terrain_dimensions(terrain, width, height)
            terrain_map = terrain
        else:
            # Accept the pre-Perlin string matrix for tests, callers and
            # --terrain-file maps.  Conversion happens once here; all movement
            # and display code can then rely on the continuous layers.
            terrain_map = _terrain_map_from_legacy(terrain)
            _validate_terrain_dimensions(terrain_map, width, height)

        self.terrain_map = terrain_map
        self.terrain = terrain_map.terrain
        self.elevation = terrain_map.elevation
        self.human_population = terrain_map.human_population
        for y in range(height):
            row = self.map[y]
            for x in range(width):
                cell = row[x]
                cell.terrain_type = self.terrain[y][x]
                cell.elevation = self.elevation[y][x]
                cell.elevation_min_traversal_probability = (
                    self.elevation_min_traversal_probability
                )
                cell.human_population = self.human_population[y][x]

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
                    insect.age = int(helpers._rand() * 14)
                    insect.breeding_cooldown = int(helpers._rand() * 4)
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
# Perlin-noise helpers
# ---------------------------------------------------------------------------

# Eight unit-ish gradient directions hashed at each integer lattice corner.
# Cardinal and diagonal directions keep the field isotropic enough for round
# lake and settlement shapes without needing a large random gradient table.
_GRADIENTS = (
    (1.0, 1.0),
    (-1.0, 1.0),
    (1.0, -1.0),
    (-1.0, -1.0),
    (1.0, 0.0),
    (-1.0, 0.0),
    (0.0, 1.0),
    (0.0, -1.0),
)


def _fade(t: float) -> float:
    """Ken Perlin's quintic fade curve for smooth first/second derivatives."""
    return t * t * t * (t * (t * 6.0 - 15.0) + 10.0)


def _lerp(a: float, b: float, t: float) -> float:
    """Linear interpolation from ``a`` to ``b`` by fraction ``t``."""
    return a + t * (b - a)


def _gradient_dot(hash_value: int, x: float, y: float) -> float:
    """Dot product of a lattice gradient (chosen by hash) with a vector."""
    dx, dy = _GRADIENTS[hash_value & 7]
    return dx * x + dy * y


def _perlin_permutation() -> tuple[int, ...]:
    """Build a seeded 256-entry permutation table, doubled for wrapping.

    ``helpers._shuffle`` draws from the same seeded stdlib RNG as the rest of
    the simulation, so ``--seed`` makes the generated map reproducible.  The
    table is duplicated to 512 entries so ``perm[perm[xi] + yi + 1]`` never
    needs a modulo in the noise inner loop.
    """
    table = list(range(256))
    helpers._shuffle(table)
    return tuple(table) * 2


def _perlin_2d(
    x: float, y: float, permutation: tuple[int, ...]
) -> float:
    """Return classic 2D gradient (Perlin) noise at continuous ``(x, y)``.

    The field is deterministic for a given permutation table and has no RNG
    draws of its own; all randomness is fixed once the permutation is built.
    Values returned are approximately in [-1, 1].
    """
    x0 = math.floor(x)
    y0 = math.floor(y)
    xf = x - x0
    yf = y - y0
    xi = int(x0) & 255
    yi = int(y0) & 255

    # Hash the four lattice corners through two permutation lookups.  The
    # doubled permutation table makes the +1 neighbour lookups wrap safely.
    aa = permutation[permutation[xi] + yi]
    ab = permutation[permutation[xi] + yi + 1]
    ba = permutation[permutation[xi + 1] + yi]
    bb = permutation[permutation[xi + 1] + yi + 1]

    n00 = _gradient_dot(aa, xf, yf)
    n10 = _gradient_dot(ba, xf - 1.0, yf)
    n01 = _gradient_dot(ab, xf, yf - 1.0)
    n11 = _gradient_dot(bb, xf - 1.0, yf - 1.0)

    u = _fade(xf)
    v = _fade(yf)
    return _lerp(_lerp(n00, n10, u), _lerp(n01, n11, u), v)


def _fractal_noise(
    width: int,
    height: int,
    permutation: tuple[int, ...],
    cell_scale: float,
) -> list[list[float]]:
    """Sample two-octave Perlin noise over a ``width`` x ``height`` grid.

    ``cell_scale`` is the approximate size of one noise feature in cells.  A
    large value makes few broad lakes/settlements instead of noisy per-cell
    speckle.  The second octave adds half the amplitude at twice the
    frequency for slight coastline/neighbourhood detail.  The raw field is
    left unnormalised because callers may normalise over land only (after
    removing water cells).
    """
    if width <= 0 or height <= 0:
        return []
    frequency = 1.0 / max(1e-9, cell_scale)
    amplitude = 1.0
    total_amplitude = 0.0
    values = [[0.0] * width for _ in range(height)]
    for _octave in range(max(1, _TERRAIN_NOISE_OCTAVES)):
        for y in range(height):
            row = values[y]
            for x in range(width):
                row[x] += amplitude * _perlin_2d(
                    x * frequency, y * frequency, permutation
                )
        total_amplitude += amplitude
        amplitude *= _TERRAIN_NOISE_PERSISTENCE
        frequency *= 2.0
    if total_amplitude > 0.0 and total_amplitude != 1.0:
        inverse = 1.0 / total_amplitude
        for row in values:
            for x in range(width):
                row[x] *= inverse
    return values


def _terrain_cell_scale(width: int, height: int) -> float:
    """Choose the Perlin feature size (cells per noise cell) for a map size.

    Three noise cells across the smaller dimension produce a few large
    coherent lakes and human population patches on typical 18x18-36x36 maps,
    while the minimum keeps tiny maps from degenerating to one flat value.
    """
    return max(
        _MIN_NOISE_CELL_SCALE,
        min(width, height) / _TERRAIN_NOISE_SCALE_DIVISOR,
    )


def _select_water_cells(
    noise: list[list[float]], width: int, height: int
) -> list[list[bool]]:
    """Select the highest-noise cells as water, targeting 6.25% exactly.

    A fixed Perlin threshold would give a different water fraction for every
    seed and map size.  Ranking the cell values on the fly and choosing the
    closest integer number of cells to ``DEFAULT_WATER_FRACTION * area``
    produces the requested percentage as closely as cell granularity allows
    (for example 81/1296 cells on a 36x36 map).  Ties at the cut-off are
    resolved in row-major ``(y, x)`` order so the result is deterministic.
    """
    total_cells = width * height
    target = int(
        math.floor(DEFAULT_WATER_FRACTION * total_cells + 0.5)
    )
    target = max(0, min(total_cells, target))
    ranked = sorted(
        (
            (noise[y][x], y, x)
            for y in range(height)
            for x in range(width)
        ),
        key=lambda item: (-item[0], item[1], item[2]),
    )
    water = [[False] * width for _ in range(height)]
    for _value, y, x in ranked[:target]:
        water[y][x] = True
    return water


def _elevation_from_noise(
    noise: list[list[float]], water: list[list[bool]]
) -> list[list[float | None]]:
    """Use non-water first-field noise values as normalized land elevation.

    The same Perlin field that defines lakes also defines hills: every cell
    that did not cross the water threshold keeps its noise value, rescaled to
    [0, 1] over the land cells of this map so the highest land always reaches
    maximum traversal cost and the lowest land is always freely passable.
    Water cells get ``None`` because elevation is meaningless there.
    """
    height = len(water)
    width = len(water[0]) if height else 0
    land_values = [
        noise[y][x]
        for y in range(height)
        for x in range(width)
        if not water[y][x]
    ]
    if not land_values:
        return [[None] * width for _ in range(height)]
    low = min(land_values)
    high = max(land_values)
    span = high - low
    elevation: list[list[float | None]] = []
    for y in range(height):
        row: list[float | None] = []
        for x in range(width):
            if water[y][x]:
                row.append(None)
            elif span <= 1e-12:
                row.append(0.0)
            else:
                value = (noise[y][x] - low) / span
                row.append(max(0.0, min(1.0, value)))
        elevation.append(row)
    return elevation


def _human_population_from_noise(
    noise: list[list[float]], water: list[list[bool]]
) -> list[list[float]]:
    """Turn the second Perlin field into normalized human density on land.

    Water cells are forced to exactly 0.0 so no humans live on water.  Land
    values are normalized to [0, 1] over the map's land cells; a degenerate
    flat field uses 0.5 as a neutral moderate density.
    """
    height = len(water)
    width = len(water[0]) if height else 0
    land_values = [
        noise[y][x]
        for y in range(height)
        for x in range(width)
        if not water[y][x]
    ]
    if land_values:
        low = min(land_values)
        high = max(land_values)
        span = high - low
    else:
        low = high = span = 0.0
    human_population: list[list[float]] = []
    for y in range(height):
        row: list[float] = []
        for x in range(width):
            if water[y][x]:
                row.append(0.0)
            elif span <= 1e-12:
                row.append(0.5)
            else:
                value = (noise[y][x] - low) / span
                row.append(max(0.0, min(1.0, value)))
        human_population.append(row)
    return human_population


# ---------------------------------------------------------------------------
# Terrain generation
# ---------------------------------------------------------------------------


def generate_terrain(width: int = 36, height: int = 36) -> TerrainMap:
    """Generate a seeded Perlin-noise terrain, elevation and human map.

    Two independent noise fields are sampled with the current seeded RNG
    (the CLI applies ``--seed`` before this call):

    1. The terrain field supplies both the water mask and, on non-water cells,
       elevation.  The largest 6.25% of values become water using an on-the-fly
       threshold, producing a few large lakes instead of scattered wet cells.
    2. A second field, with its own permutation table, supplies the human
       population density on land; it is zeroed on every water cell.
    """
    if width <= 0 or height <= 0:
        return TerrainMap([], [], [])
    # Build both permutation tables up front so the two layers are independent
    # yet entirely determined by the seeded RNG state.
    terrain_permutation = _perlin_permutation()
    human_permutation = _perlin_permutation()
    cell_scale = _terrain_cell_scale(width, height)

    terrain_noise = _fractal_noise(
        width, height, terrain_permutation, cell_scale
    )
    water = _select_water_cells(terrain_noise, width, height)
    terrain = [
        ["water" if water[y][x] else "grass" for x in range(width)]
        for y in range(height)
    ]
    elevation = _elevation_from_noise(terrain_noise, water)

    human_noise = _fractal_noise(
        width, height, human_permutation, cell_scale
    )
    human_population = _human_population_from_noise(human_noise, water)
    return TerrainMap(
        terrain=terrain,
        elevation=elevation,
        human_population=human_population,
    )


_COLOR_TO_TERRAIN = {
    "ForestGreen": "grass",
    "DarkTurquoise": "water",
    "SaddleBrown": "mountain",
    "forestgreen": "grass",
    "darkturquoise": "water",
    "saddlebrown": "mountain",
}


def load_terrain(path: str, width: int, height: int) -> TerrainMap:
    """Load a legacy string/colour terrain matrix as a ``TerrainMap``.

    Existing terrain files can still use ``"grass"``, ``"water"``,
    ``"mountain"`` or the old colour names.  Since explicit files carry no
    elevation or human-density data, legacy semantics are preserved:
    ``mountain`` becomes maximum-elevation land, ordinary land is flat and
    fully populated (so blood meals are still immediate), and water has no
    humans.  Generated Perlin maps are the richer default.
    """
    with open(path, "r", encoding="utf-8") as handle:
        data = json.load(handle)
    if not isinstance(data, list) or len(data) != height or not all(
        isinstance(row, list) and len(row) == width for row in data
    ):
        raise ValueError(
            f"Terrain file must be a {height}x{width} JSON matrix "
            "with one terrain entry per cell."
        )
    legacy_terrain: list[list[str]] = []
    for row in data:
        converted_row = []
        for value in row:
            if value in ("grass", "water", "mountain"):
                converted_row.append(value)
            else:
                converted_row.append(_COLOR_TO_TERRAIN.get(value, "grass"))
        legacy_terrain.append(converted_row)
    return _terrain_map_from_legacy(legacy_terrain)
