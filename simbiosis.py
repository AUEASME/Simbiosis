"""Simbiosis: agent-based *Wolbachia*/mosquito simulation.

This module is the public CLI entry point and compatibility façade.  The
implementation lives in :mod:`simbiosis_core`; running ``python simbiosis.py``
or ``python -m simbiosis`` launches the same CLI as before.
"""

from __future__ import annotations

import random

from simbiosis_core.constants import (
    DEFAULT_WIDTH,
    DEFAULT_HEIGHT,
    DEFAULT_CARRYING_CAPACITY,
    DEFAULT_DAYS,
    DEFAULT_FIXATION_THRESHOLD,
    DEFAULT_FIXATION_WINDOW,
    DEFAULT_MUTATION_RATE,
    MAX_RELATIVE_FECUNDITY,
    MAX_RELATIVE_SURVIVAL,
    DEFAULT_LOCK_KEY_BITS,
    MAX_LOCK_KEY_BITS,
    DEFAULT_TOXIN_PAIRS,
    MAX_TOXIN_PAIRS,
    DEFAULT_BINDING_AFFINITY,
    MAX_BINDING_AFFINITY,
    CIF_TYPES,
    _CIF_TYPE_MECHANISMS,
    HYPOMORPH_ACTIVITY_FACTOR,
    DEFAULT_MAX_CLUTCHES,
    DEFAULT_COOLDOWN_JITTER,
    DEFAULT_HOST_INHERITANCE_NOISE,
    DEFAULT_HOST_SURVIVAL_COUPLING,
    EGG_DEVELOPMENT_MAX_DAYS,
    EGG_DEVELOPMENT_MIN_DAYS,
    DEFAULT_POST_FIXATION_DAYS,
    DEFAULT_ELEVATION_MIN_TRAVERSAL_PROBABILITY,
    MAX_MODULE_COPIES,
    MAX_MODULES,
    MAX_HOST_ANTIDOTES,
    MIN_DENSITY,
    MAX_DENSITY,
    LOCALIZATION_MUTATION_WEIGHT,
    ENZYMATIC_MUTATION_WEIGHT,
)

from simbiosis_core.options import (
    _Opt,
    NATURE_OPTIONS,
    SCALAR_OPTIONS,
    _CORE_MUTABLE_TRAITS,
    _SIMULATION_MUTABLE_TRAITS,
    _parse_cif_type_list,
    _parse_module_activities,
)

from simbiosis_core.presets import (
    PRESETS,
    PRESET_SECONDARY_STRAINS,
    DEFAULT_PRESET,
)

from simbiosis_core.helpers import (
    _rand,
    _shuffle,
    _randbit,
    _clamp,
    _trait_mutation,
    _environment_temperature,
    _host_antidote_match,
    _bit_match_fraction,
    _series_stats,
    _estimate_oscillation_period,
    _binomial,
)

from simbiosis_core.lineage import (
    _STRAIN_ID_COUNTER,
    _reset_strain_ids,
    _next_strain_id,
    _note_strain_id,
)

from simbiosis_core.analytics import (
    fine_next_generation,
    turelli_mean_fitness,
    turelli_next_generation,
    turelli_equilibria,
    turelli_regime,
    _binomial_distribution,
    _solve_linear_system,
    turelli_establishment_probability,
    rankin_ta_invades,
    rankin_host_resistance_invades,
    rankin_antitoxin_first_invades,
    rankin_rock_paper_scissors_condition,
)

from simbiosis_core.cif import (
    CifModule,
)

from simbiosis_core.wolbachia import (
    Wolbachia,
)

from simbiosis_core.insects import (
    Insect,
    StoredMate,
)

from simbiosis_core.strain_seeding import (
    StrainSeed,
)

from simbiosis_core.world import (
    BLOOD_MEAL_MIN_PROBABILITY,
    DEFAULT_WATER_FRACTION,
    ELEVATION_MIN_TRAVERSAL_PROBABILITY,
    MapCell,
    TerrainMap,
    _TERRAIN_CACHE,
    _nearest_lists,
    World,
    generate_terrain,
    _COLOR_TO_TERRAIN,
    load_terrain,
)

from simbiosis_core.experiment_params import (
    ExperimentParams,
)

from simbiosis_core.experiment import (
    Experiment,
)

from simbiosis_core.outputs import (
    _iter_migration_json,
    write_experiment_json,
    write_trend_csv,
    write_trend_svg,
    _trend_output_path,
    _utc_timestamp,
    _unique_output_path,
)

from simbiosis_core.engine import (
    k_tournament_with_replacement,
    SimulationEngine,
)

from simbiosis_core.console import (
    _RESET,
    _CLEAR_TO_EOL,
    _CLEAR_BELOW,
    _HOME,
    _CLEAR_SCREEN,
    _ENTER_ALT_SCREEN,
    _EXIT_ALT_SCREEN,
    _HIDE_CURSOR,
    _SHOW_CURSOR,
    _TERRAIN_COLORS,
    _TERRAIN_SYMBOLS,
    _enable_ansi_on_windows,
    ConsoleDisplay,
)

from simbiosis_core.origin import (
    _origin_run_record,
    _wilson_interval,
    _mcnemar_exact_p,
    _summarize_origin_records,
    _format_origin_summary,
)

from simbiosis_core.cli_args import (
    _camel,
    _parse_float_list,
    _parse_int_list,
    _validate_range,
    ResolvedParameters,
    _resolve_cli_options,
    _validate_parameters,
    _resolve_parameters,
    _opt_kind,
    build_argument_parser,
)

from simbiosis_core.cli import (
    RunSpec,
    _build_run_specs,
    _build_experiment,
    _print_run_start,
    _print_run_finished,
    _write_run_outputs,
    _write_origin_summary,
    _ensure_utf8_stdout,
    main,
    _DiscardArray,
)


if __name__ == "__main__":
    raise SystemExit(main())
