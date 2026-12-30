"""Command-line argument parsing, validation and preset resolution."""

from __future__ import annotations

import argparse
from typing import NamedTuple

from .constants import (
    DEFAULT_BINDING_AFFINITY,
    DEFAULT_LOCK_KEY_BITS,
    DEFAULT_MUTATION_RATE,
    MAX_BINDING_AFFINITY,
    MAX_LOCK_KEY_BITS,
    MAX_RELATIVE_FECUNDITY,
    MAX_RELATIVE_SURVIVAL,
)
from .options import (
    SCALAR_OPTIONS,
    _Opt,
    _parse_cif_type_list,
    _parse_module_activities,
)
from .presets import DEFAULT_PRESET, PRESETS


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
    parser.add_argument(
        "--spatial-diagnostics",
        action="store_true",
        help=(
            "Record per-day spatial population summaries and a final "
            "cell-level map in the experiment JSON."
        ),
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
