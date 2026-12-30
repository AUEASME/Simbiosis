"""CLI orchestration: build runs, execute experiments, write outputs and summarise."""

from __future__ import annotations

import gc
import itertools
import json
import os
import random
import sys
from array import array
from typing import NamedTuple

from .analytics import turelli_equilibria
from .cli_args import (
    ResolvedParameters,
    _camel,
    _resolve_parameters,
    build_argument_parser,
)
from .console import ConsoleDisplay
from .engine import SimulationEngine
from .experiment import Experiment
from .experiment_params import ExperimentParams
from .options import SCALAR_OPTIONS
from .origin import (
    _format_origin_summary,
    _origin_run_record,
    _summarize_origin_records,
)
from .outputs import (
    _trend_output_path,
    _unique_output_path,
    _utc_timestamp,
    write_experiment_json,
    write_trend_csv,
    write_trend_svg,
)
from .presets import PRESET_SECONDARY_STRAINS, PRESETS
from .world import TerrainMap, World, generate_terrain, load_terrain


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
    terrain: TerrainMap


def _build_run_specs(
    resolved: ResolvedParameters,
    shared_terrain: TerrainMap | None,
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
        spec.terrain.terrain,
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
    mean_distance = experiment.mean_migration_distance()
    distance_text = "n/a" if mean_distance is None else f"{mean_distance:.4f}"
    print(
        f"[{index}/{total}] Finished ({experiment.stop_reason}) "
        f"on day {experiment.simulation_length}; "
        f"final infection ratio: "
        f"{'n/a' if final_infected is None else f'{final_infected:.4f}'}; "
        f"mean migration distance: {distance_text} cells; "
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
            experiment.migration_distances = array("d")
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
    shared_terrain: TerrainMap | None = None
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
            experiment.spatial_diagnostics = bool(
                getattr(args, "spatial_diagnostics", False)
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

            world = World(
                width,
                height,
                spec.terrain,
                elevation_min_traversal_probability=(
                    engine.params.elevation_min_traversal_probability
                ),
            )
            if args.no_migration_log:
                experiment.migration_patterns = _DiscardArray()
                experiment.migration_distances = _DiscardArray()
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
