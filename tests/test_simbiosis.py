"""Tests for the Python Simbiosis CLI port (simbiosis.py)."""

from __future__ import annotations

import glob
import json
import math
import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import simbiosis  # noqa: E402
import ta_origin_sweep  # noqa: E402


def test_generate_terrain_has_expected_shape_and_values():
    simbiosis.random.seed(123)
    terrain = simbiosis.generate_terrain(20, 12)
    assert len(terrain) == 12
    assert all(len(row) == 20 for row in terrain)
    assert {cell for row in terrain for cell in row} <= {"grass", "water", "mountain"}
    # The generator paints water patches and a mountain line.
    flat = [cell for row in terrain for cell in row]
    assert "water" in flat
    assert "mountain" in flat


def test_nearest_water_and_land_match_the_js_scan():
    terrain = [
        ["grass", "water", "grass"],
        ["grass", "grass", "water"],
        ["water", "grass", "grass"],
    ]
    world = simbiosis.World(3, 3, terrain)
    # (1, 1) is distance 1 from both (1, 0) and (2, 1); row-major order is kept.
    assert world.nearest_water[1][1] == [(1, 0), (2, 1)]
    # (1, 0) is water; its nearest land cells are all at distance 1.
    assert world.nearest_land[0][1] == [(0, 0), (2, 0), (1, 1)]


@pytest.fixture
def deterministic_binomial(monkeypatch):
    """Make brood counts deterministic (rounded expected values) for unit tests."""
    monkeypatch.setattr(simbiosis, "_binomial", lambda n, p: round(n * p))


def _make_params(
    ci_kill_rate=1.0,
    ci_rescue_rate=1.0,
    relative_fecundity=1.0,
    maternal_transmission_rate=1.0,
    relative_survival=1.0,
    mutation_rate=0.0,
    **kwargs,
):
    """Create a straightforward single-strain parameter set for model tests."""
    return simbiosis.ExperimentParams(
        ci_kill_rate=ci_kill_rate,
        ci_rescue_rate=ci_rescue_rate,
        relative_fecundity=relative_fecundity,
        maternal_transmission_rate=maternal_transmission_rate,
        relative_survival=relative_survival,
        mutation_rate=mutation_rate,
        **kwargs,
    )


def _make_strain(
    toxin=(0, 0, 0, 0),
    antitoxin=None,
    relative_fecundity=1.0,
    maternal_transmission_rate=1.0,
    ci_kill_rate=1.0,
    ci_rescue_rate=1.0,
    relative_survival=1.0,
    **kwargs,
):
    """Build a ``Wolbachia`` without consuming randomness.

    ``antitoxin`` defaults to a copy of ``toxin``, matching the cognate
    lock-and-key pair created by ``Wolbachia.__init__``.  Optional keyword
    arguments set the real-world extension traits (states, provisioning,
    tropisms, strain id).
    """
    strain = simbiosis.Wolbachia.__new__(simbiosis.Wolbachia)
    strain.toxin = list(toxin)
    strain.antitoxin = list(toxin if antitoxin is None else antitoxin)
    strain.relative_fecundity = relative_fecundity
    strain.maternal_transmission_rate = maternal_transmission_rate
    strain.ci_kill_rate = ci_kill_rate
    strain.ci_rescue_rate = ci_rescue_rate
    strain.relative_survival = relative_survival
    strain.toxin_state = "functional"
    strain.antitoxin_state = "functional"
    strain.biotin_provisioning = 0.0
    strain.metabolic_cost = 0.0
    strain.ovarian_tropism = 1.0
    strain.somatic_tropism = 1.0
    strain.additional_pairs = []
    strain.binding_affinity = 1.0
    strain.strain_id = 0
    strain.parent_strain_id = None
    for name, value in kwargs.items():
        setattr(strain, name, value)
    return strain


def _make_experiment():
    """Minimal Experiment used when reproduce()/age_up() record diagnostics."""
    return simbiosis.Experiment(0.25, 0.25, 1.0, 1.0, 1.0, 1.0, 1.0)


def _run_reproduction(
    mom_strain,
    dad_strain,
    params=None,
    mom_quality=0.5,
    dad_quality=0.5,
):
    """Run one mating in a 1x1 water world and return resulting insects."""
    params = params or _make_params()
    experiment = _make_experiment()
    world = simbiosis.World(1, 1, [["water"]])
    cell_insects = world.map[0][0].insects
    mom = simbiosis.Insect()
    mom.sex = 0
    mom.baseline_fecundity = mom_quality
    if isinstance(mom_strain, (list, tuple)):
        mom._infections = list(mom_strain)
    else:
        mom.strains = mom_strain
    dad = simbiosis.Insect()
    dad.sex = 1
    dad.baseline_fecundity = dad_quality
    if isinstance(dad_strain, (list, tuple)):
        dad._infections = list(dad_strain)
    else:
        dad.strains = dad_strain
    cell_insects.extend([mom, dad])
    mom.reproduce(dad, world, params, experiment)
    children = [insect for insect in cell_insects if insect is not mom and insect is not dad]
    return mom, dad, children, experiment


def test_match_lock_and_key():
    # Toxin of one strain against antitoxin of another.
    strain = _make_strain([0, 0, 0, 0], [1, 1, 1, 1])
    other = _make_strain([1, 1, 1, 1], [0, 0, 0, 1])
    assert strain.match_lock_and_key(other) == 0.75
    assert other.match_lock_and_key(strain) == 1.0


def test_wolbachia_constructor_creates_cognate_self_compatible_pair():
    params = _make_params()
    simbiosis.random.seed(42)
    strain = simbiosis.Wolbachia(params)
    assert strain.antitoxin == strain.toxin
    # Male toxin vs the female antitoxin of the same clonal strain must match.
    assert strain.match_lock_and_key(strain) == 1.0
    # Configured traits are copied directly rather than randomized.
    assert strain.relative_fecundity == params.relative_fecundity
    assert strain.maternal_transmission_rate == params.maternal_transmission_rate
    assert strain.relative_survival == params.relative_survival


def test_binary_fission_clones_without_mutating_parent(monkeypatch):
    strain = _make_strain(
        [0, 1, 0, 1],
        [1, 0, 1, 0],
        relative_fecundity=0.95,
        maternal_transmission_rate=0.96,
        ci_kill_rate=0.45,
        relative_survival=0.9,
    )
    # Default mutation_rate=0 must return a clone without drawing randomness.
    monkeypatch.setattr(
        simbiosis,
        "_rand",
        lambda: (_ for _ in ()).throw(AssertionError("unexpected RNG call")),
    )
    clone = strain.binary_fission()
    assert clone is not strain
    assert clone.toxin == strain.toxin and clone.toxin is not strain.toxin
    assert clone.antitoxin == strain.antitoxin and clone.antitoxin is not strain.antitoxin
    assert clone.relative_fecundity == strain.relative_fecundity
    assert clone.maternal_transmission_rate == strain.maternal_transmission_rate
    assert clone.ci_kill_rate == strain.ci_kill_rate
    assert clone.ci_rescue_rate == strain.ci_rescue_rate
    assert clone.relative_survival == strain.relative_survival


def test_binary_fission_mutation_flips_cognate_bit_and_traits(monkeypatch):
    strain = _make_strain(
        [0, 0, 0, 0],
        [0, 0, 0, 0],
        relative_fecundity=0.5,
        maternal_transmission_rate=0.5,
        ci_kill_rate=0.5,
        ci_rescue_rate=0.5,
        relative_survival=0.5,
    )
    # Mutation sequence with mutation_rate=1.0:
    # specificity gate, bit index 0, then for each of 5 traits:
    # gate, direction (>0.5 => +), magnitude 0.5*step.
    rolls = iter([0.0, 0.0] + [0.6, 0.6, 0.5] * 5)
    monkeypatch.setattr(simbiosis, "_rand", lambda: next(rolls))
    clone = strain.binary_fission(mutation_rate=1.0)
    # Both toxin and antitoxin flip the same bit, keeping self-compatibility.
    assert clone.toxin == [1, 0, 0, 0]
    assert clone.antitoxin == [1, 0, 0, 0]
    assert clone.match_lock_and_key(clone) == 1.0
    # Quantitative traits drift by +0.5*0.05 = +0.025.
    assert clone.relative_fecundity == pytest.approx(0.525)
    assert clone.maternal_transmission_rate == pytest.approx(0.525)
    assert clone.ci_kill_rate == pytest.approx(0.525)
    assert clone.ci_rescue_rate == pytest.approx(0.525)
    assert clone.relative_survival == pytest.approx(0.525)
    # Parent remains untouched.
    assert strain.toxin == [0, 0, 0, 0]
    assert strain.relative_fecundity == 0.5


def test_fine_analytical_recursion_matches_published_examples():
    # Fine (1978) Figure 3: alpha=beta=1, d=0.9, w=0.5.
    # The unstable threshold is ~0.26 and stable equilibrium ~0.85.
    assert simbiosis.fine_next_generation(0.25, 1.0, 1.0, 0.9, 0.5) == pytest.approx(
        0.249135, abs=1e-5
    )
    below = 0.25
    above = 0.30
    for _ in range(200):
        below = simbiosis.fine_next_generation(below, 1.0, 1.0, 0.9, 0.5)
        above = simbiosis.fine_next_generation(above, 1.0, 1.0, 0.9, 0.5)
    assert below < 0.001
    assert above == pytest.approx(0.84953, abs=1e-4)

    # Fine Figure 4C: alpha=1, beta=0.9, d=0.999, w=0.95.
    # Threshold ~0.106; starting at 0.20 must spread toward ~0.99994, while
    # 0.05 goes extinct.
    low = 0.05
    high = 0.20
    for _ in range(500):
        low = simbiosis.fine_next_generation(low, 1.0, 0.9, 0.999, 0.95)
        high = simbiosis.fine_next_generation(high, 1.0, 0.9, 0.999, 0.95)
    assert low < 1e-6
    assert high == pytest.approx(0.999941, abs=1e-5)


def test_turelli_analytical_helpers_match_paper_examples():
    # Turelli's natural D. simulans example: F=0.95, mu=0.04, H=0.55.
    p_u, p_s = simbiosis.turelli_equilibria(0.95, 0.04, 0.55)
    assert p_u == pytest.approx(0.2166, abs=1e-4)
    assert p_s == pytest.approx(0.9384, abs=1e-4)
    # Starting above the unstable threshold must grow; below it must decline.
    assert simbiosis.turelli_next_generation(0.25, 0.95, 0.04, 0.55) > 0.25
    assert simbiosis.turelli_next_generation(0.20, 0.95, 0.04, 0.55) < 0.20

    # Fine Figure 4C: alpha=1, beta=0.9, d=0.999, w=0.95.
    # Beta enters as effective F = alpha*beta = 0.9; H = 1-w = 0.05.
    fine_u, fine_s = simbiosis.turelli_equilibria(0.9, 0.001, 0.05)
    assert fine_u == pytest.approx(0.1063, abs=1e-3)
    assert fine_s == pytest.approx(0.99994, abs=1e-4)

    # Perfect CI and transmission: p_u=0 and p_s=1.
    perfect_u, perfect_s = simbiosis.turelli_equilibria(1.0, 0.0, 0.0)
    assert perfect_u == pytest.approx(0.0, abs=1e-12)
    assert perfect_s == pytest.approx(1.0, abs=1e-12)

    # No CI cannot maintain the infection when F <= 1.
    assert simbiosis.turelli_equilibria(1.0, 0.0, 1.0) == (None, None)


def test_reproduction_uninfected_female_by_infected_male_ci(deterministic_binomial):
    # Complete CI: infected male x uninfected female -> no surviving eggs.
    dad = _make_strain(ci_kill_rate=1.0)
    mom, _, children, experiment = _run_reproduction(None, dad)
    assert mom.breeding_successes == 0
    assert children == []
    assert experiment.cross_type_stats["UI"] == [50.0, 0.0]

    # Partial CI: hatch rate H = 1 - ci_kill_rate = 0.55.
    dad = _make_strain(ci_kill_rate=0.45)
    mom, _, children, experiment = _run_reproduction(None, dad)
    assert mom.breeding_successes == round(50 * 0.55)
    assert children and all(child.strains is None for child in children)
    assert experiment.cross_type_stats["UI"] == [50.0, round(50 * 0.55)]


def test_reproduction_infected_pair_is_rescued_not_sterilized(deterministic_binomial):
    # Critical regression test for the original bug: with kill=rescue=1 a
    # clonal infected pair must be fully compatible (Turelli H_ii = 1).
    strain = _make_strain(ci_kill_rate=1.0, ci_rescue_rate=1.0)
    mom, dad, children, experiment = _run_reproduction(strain, strain)
    assert mom.breeding_successes == 50
    assert len(children) == 50
    assert all(child.strains is not None for child in children)
    assert all(child.strains.match_lock_and_key(strain) == 1.0 for child in children)
    assert experiment.cross_type_stats["II"] == [50.0, 50.0]


def test_reproduction_maternal_leakage_eggs_lack_rescue(deterministic_binomial):
    # d = 0.5 => 25 infected eggs (rescued, hatch 1) and 25 uninfected eggs.
    # With ci_kill_rate=0.6, H=0.4, so 10 of the uninfected eggs hatch.
    strain = _make_strain(
        ci_kill_rate=0.6,
        ci_rescue_rate=1.0,
        maternal_transmission_rate=0.5,
    )
    mom, dad, children, experiment = _run_reproduction(strain, strain)
    infected_children = [c for c in children if c.strains is not None]
    uninfected_children = [c for c in children if c.strains is None]
    assert len(infected_children) == 25
    assert len(uninfected_children) == round(25 * 0.4)
    assert mom.breeding_successes == 35
    assert experiment.cross_type_stats["II"] == [50.0, 35.0]


def test_reproduction_relative_fecundity_and_partial_compatibility(deterministic_binomial):
    # Infected female F=0.5 => 25 eggs; uninfected father => all survive.
    strain = _make_strain(relative_fecundity=0.5, maternal_transmission_rate=1.0)
    mom, _, children, _ = _run_reproduction(strain, None)
    assert mom.breeding_successes == 25
    assert len(children) == 25

    # Partial compatibility: father toxin matches 2 of 4 maternal antitoxin
    # bits.  Rescue = rescue_rate * compatibility = 1 * 0.5; with kill=1
    # hatch = 1 - 1*(1 - 0.5) = 0.5.
    mom_strain = _make_strain(toxin=[0, 0, 0, 0], antitoxin=[0, 0, 0, 0])
    dad_strain = _make_strain(
        toxin=[1, 1, 0, 0], antitoxin=[1, 1, 0, 0], ci_kill_rate=1.0
    )
    assert dad_strain.match_lock_and_key(mom_strain) == 0.5
    mom, _, children, _ = _run_reproduction(mom_strain, dad_strain)
    assert mom.breeding_successes == 25
    assert len(children) == 25

    # Without rescue even a clonal pair suffers the full CI hatch reduction.
    strain = _make_strain(ci_kill_rate=1.0, ci_rescue_rate=0.0)
    mom, _, children, _ = _run_reproduction(strain, strain)
    assert mom.breeding_successes == 0
    assert children == []


def test_uninfected_insects_experience_baseline_mortality(monkeypatch):
    world = simbiosis.World(1, 1, [["water"]])
    experiment = _make_experiment()
    insect = simbiosis.Insect()
    insect.sex = 1
    insect.age = 14  # age_up increments to 15, so adult mortality applies
    world.map[0][0].insects.append(insect)

    # With a draw of 0.0, baseline male mortality probability 0.25 kills it.
    monkeypatch.setattr(simbiosis, "_rand", lambda: 0.0)
    insect.age_up(world, experiment)
    assert world.map[0][0].insects == []
    assert len(experiment.migration_patterns) == 4


def test_relative_survival_scales_infected_daily_mortality(monkeypatch):
    # Male baseline mortality = 0.25; with beta=0.9 the infected daily
    # survival is 0.75 * 0.9**0.25, i.e. mortality ~0.2695.  A random draw of
    # 0.26 kills the infected male but not an uninfected one.
    monkeypatch.setattr(simbiosis, "_rand", lambda: 0.26)
    world = simbiosis.World(1, 1, [["water"]])
    experiment = _make_experiment()
    cell = world.map[0][0].insects

    uninfected = simbiosis.Insect()
    uninfected.sex = 1
    uninfected.age = 14
    cell.append(uninfected)
    uninfected.age_up(world, experiment)
    assert uninfected in cell

    infected = simbiosis.Insect()
    infected.sex = 1
    infected.age = 14
    infected.strains = _make_strain(relative_survival=0.9)
    cell.append(infected)
    infected.age_up(world, experiment)
    assert infected not in cell


def test_fitness_population_control_keeps_highest_quality_hosts():
    params = _make_params()
    experiment = _make_experiment()
    terrain = [["grass"]]
    engine = simbiosis.SimulationEngine(
        terrain,
        carrying_capacity=2,
        experiment=experiment,
        params=params,
        population_control="fitness",
    )
    insects = [simbiosis.Insect() for _ in range(3)]
    insects[0].baseline_fecundity = 0.1
    insects[1].baseline_fecundity = 0.9
    insects[2].baseline_fecundity = 0.5
    engine._trim_cell(insects)
    assert len(insects) == 2
    assert {round(i.baseline_fecundity, 1) for i in insects} == {0.9, 0.5}


def test_random_mating_mode_selects_from_cell_males():
    params = _make_params()
    experiment = _make_experiment()
    engine = simbiosis.SimulationEngine(
        [["grass"]], carrying_capacity=2, experiment=experiment, params=params
    )
    males = [simbiosis.Insect(), simbiosis.Insect()]
    chosen = engine._select_mate(males)
    assert chosen in males


def test_cli_renders_colored_grid_and_writes_json(tmp_path, capsys):
    rc = simbiosis.main(
        [
            "--preset",
            "fine-commensal",
            "--width",
            "5",
            "--height",
            "4",
            "--carrying-capacity",
            "2",
            "--days",
            "2",
            "--seed",
            "2",
            "--output-dir",
            str(tmp_path),
        ]
    )
    captured = capsys.readouterr()
    assert rc == 0
    assert "■" in captured.out
    assert "\x1b[38;2;" in captured.out  # ANSI truecolor foreground sequences

    files = glob.glob(os.path.join(str(tmp_path), "experiment_*.json"))
    assert len(files) == 1
    with open(files[0], "r", encoding="utf-8") as handle:
        data = json.load(handle)
    assert data["simulationLength"] == 2
    assert data["stopReason"] == "day_limit"
    assert len(data["infectionRatio"]) == 2
    assert len(data["maleInfectionRatio"]) == 2
    assert len(data["femaleInfectionRatio"]) == 2
    assert "averageRelativeFecundityOverTime" in data
    assert "averageMaternalTransmissionOverTime" in data
    assert set(data["crossTypeStats"]) == {"UU", "UI", "IU", "II"}
    assert "migrationPatterns" in data
    if data["migrationPatterns"]:
        assert set(data["migrationPatterns"][0]) == {
            "initialLocation",
            "finalLocation",
        }


def test_live_display_redraws_in_place_using_alternate_screen():
    import io

    world = simbiosis.World(3, 2, [["grass"] * 3 for _ in range(2)])
    world.populate(2)
    stream = io.StringIO()
    display = simbiosis.ConsoleDisplay(
        stream=stream, color=False, live=True, carrying_capacity=2
    )
    display.begin_experiment("test")
    display.draw(world, 0, 0, 4)
    display.draw(world, 1, 1, 4)
    display.end_experiment("day_limit", 1, 1, 4)
    display.close()
    text = stream.getvalue()

    assert text.startswith(simbiosis._ENTER_ALT_SCREEN)
    assert simbiosis._HIDE_CURSOR in text
    # Each redraw homes the cursor instead of emitting a fresh scrollback page.
    assert text.count(simbiosis._HOME) >= 3  # initial clear + two frames
    assert text.count(simbiosis._CLEAR_SCREEN) == 1
    # Leaving the alternate screen happens once, before the durable summary.
    assert text.count(simbiosis._EXIT_ALT_SCREEN) == 1
    assert text.index(simbiosis._EXIT_ALT_SCREEN) < text.index("Finished")
    assert text.endswith("\n")


def test_cli_redirected_always_mode_prints_one_snapshot(tmp_path, capsys):
    rc = simbiosis.main(
        [
            "--preset",
            "fine-commensal",
            "--width",
            "4",
            "--height",
            "3",
            "--carrying-capacity",
            "2",
            "--days",
            "3",
            "--seed",
            "7",
            "--display",
            "always",
            "--no-color",
            "--no-save",
        ]
    )
    out = capsys.readouterr().out
    assert rc == 0
    # One final infection grid, not one per simulated day. In --no-color mode
    # the environment map uses symbols instead of ■.
    assert out.count("■") == 4 * 3


def test_console_display_shows_environment_map_beside_infection_map():
    import io

    terrain = [["grass", "water"], ["mountain", "grass"]]
    world = simbiosis.World(2, 2, terrain)
    world.populate(1)
    stream = io.StringIO()
    display = simbiosis.ConsoleDisplay(
        stream=stream, color=False, live=False, final_only=True, carrying_capacity=1
    )
    display.draw(world, 0, 0, 4)
    lines = stream.getvalue().splitlines()
    assert lines[1] == "Mosquito infection  Environment"
    assert lines[2] == "■■  .~"
    assert lines[3] == "■■  ^."
    assert "Environment: cyan=water, green=grass, brown=mountain." in lines
    assert "No color: . = grass, ~ = water, ^ = mountain." in lines


def test_console_display_colors_environment_map_like_web_canvas():
    import io

    terrain = [["grass", "water", "mountain"]]
    world = simbiosis.World(3, 1, terrain)
    stream = io.StringIO()
    display = simbiosis.ConsoleDisplay(
        stream=stream, color=True, live=False, final_only=True, carrying_capacity=1
    )
    display.draw(world, 0, 0, 0)
    out = stream.getvalue()
    assert "\x1b[38;2;34;139;34m■" in out  # grass (ForestGreen)
    assert "\x1b[38;2;0;206;209m■" in out  # water (DarkTurquoise)
    assert "\x1b[38;2;139;69;19m■" in out  # mountain (SaddleBrown)


def test_cli_is_reproducible_with_seed(tmp_path, capsys):
    outputs = []
    for run in range(2):
        out_dir = tmp_path / f"run{run}"
        rc = simbiosis.main(
            [
                "--preset",
                "fine-commensal",
                "--width",
                "6",
                "--height",
                "6",
                "--carrying-capacity",
                "4",
                "--days",
                "4",
                "--seed",
                "99",
                "--display",
                "never",
                "--output-dir",
                str(out_dir),
            ]
        )
        assert rc == 0
        capsys.readouterr()
        path = glob.glob(os.path.join(str(out_dir), "experiment_*.json"))[0]
        with open(path, "r", encoding="utf-8") as handle:
            data = json.load(handle)
        data.pop("startTime")
        outputs.append(data)
    assert outputs[0] == outputs[1]


def test_cli_preset_writes_turelli_diagnostics(tmp_path, capsys):
    rc = simbiosis.main(
        [
            "--preset",
            "turelli-simulans",
            "--width",
            "4",
            "--height",
            "4",
            "--carrying-capacity",
            "2",
            "--days",
            "1",
            "--seed",
            "3",
            "--display",
            "never",
            "--output-dir",
            str(tmp_path),
        ]
    )
    capsys.readouterr()
    assert rc == 0
    path = glob.glob(os.path.join(str(tmp_path), "experiment_*.json"))[0]
    with open(path, "r", encoding="utf-8") as handle:
        data = json.load(handle)
    # Turelli's D. simulans example: F=0.95, mu=0.04 -> d=0.96, H=0.55 -> s_h=0.45.
    assert data["relativeFecundity"] == pytest.approx(0.95)
    assert data["maternalTransmissionRate"] == pytest.approx(0.96)
    assert data["maternalLeakage"] == pytest.approx(0.04)
    assert data["ciKillRate"] == pytest.approx(0.45)
    assert data["incompatibleHatchRate"] == pytest.approx(0.55)
    assert data["predictedThreshold"] == pytest.approx(0.2166, abs=1e-4)
    assert data["predictedEquilibrium"] == pytest.approx(0.9384, abs=1e-4)


def test_cli_caspari_watson_preset_reaches_fixation(tmp_path, capsys):
    # With perfect CI, perfect maternal transmission and no survival cost,
    # the Fine/Caspari-Watson model predicts fixation from any positive
    # prevalence (p_u=0, p_s=1).  The agent-based grid must reproduce that
    # qualitative result rather than losing the infection.
    rc = simbiosis.main(
        [
            "--preset",
            "caspari-watson",
            "--width",
            "12",
            "--height",
            "12",
            "--carrying-capacity",
            "16",
            "--days",
            "500",
            "--seed",
            "1",
            "--display",
            "never",
            "--output-dir",
            str(tmp_path),
        ]
    )
    capsys.readouterr()
    assert rc == 0
    path = glob.glob(os.path.join(str(tmp_path), "experiment_*.json"))[0]
    with open(path, "r", encoding="utf-8") as handle:
        data = json.load(handle)
    assert data["stopReason"] in {"fixation", "near_fixation"}
    assert data["infectionRatio"][-1] > 0.99


def test_cli_default_preset_spreads_infection(tmp_path, capsys):
    # End-to-end regression for Next Step 2: the calibrated fine-commensal
    # preset starts at 25% infection, above its predicted threshold (~0.106),
    # and must spread substantially instead of declining toward eradication.
    rc = simbiosis.main(
        [
            "--preset",
            "fine-commensal",
            "--width",
            "12",
            "--height",
            "12",
            "--carrying-capacity",
            "16",
            "--days",
            "200",
            "--seed",
            "1",
            "--display",
            "never",
            "--output-dir",
            str(tmp_path),
        ]
    )
    capsys.readouterr()
    assert rc == 0
    path = glob.glob(os.path.join(str(tmp_path), "experiment_*.json"))[0]
    with open(path, "r", encoding="utf-8") as handle:
        data = json.load(handle)
    assert data["stopReason"] != "eradicated"
    assert data["infectionRatio"][-1] > 0.5
    # Clonal infected pairs are almost fully rescued (only rare leaked eggs
    # suffer CI); uninfected-egg x infected-sperm crosses show the expected
    # partial CI hatch reduction (H = 0.05); UU crosses hatch fully.
    # Exact equality is not expected because of binomial sampling noise.
    assert data["crossTypeStats"]["II"]["hatchRate"] > 0.99
    assert data["crossTypeStats"]["UI"]["hatchRate"] == pytest.approx(0.05, abs=0.01)
    assert data["crossTypeStats"]["UU"]["hatchRate"] == pytest.approx(1.0, abs=1e-9)


def test_turelli_2022_mutualist_and_positive_f_regimes():
    # No CI + F(1 - mu) > 1: Turelli et al. (2022) Eq. 3 gives
    # p_s = (1.2 * 0.9 - 1) / (1.2 - 1) = 0.4 and spread from rare.
    p_unstable, p_stable = simbiosis.turelli_equilibria(1.2, 0.1, 1.0)
    assert p_unstable == 0.0
    assert p_stable == pytest.approx(0.4)
    assert simbiosis.turelli_regime(1.2, 0.1, 1.0) == "mutualist_spread"
    assert simbiosis.turelli_next_generation(0.1, 1.2, 0.1, 1.0) > 0.1
    assert simbiosis.turelli_next_generation(0.6, 1.2, 0.1, 1.0) < 0.6

    # Positive F with CI: a single positive stable root exists and zero is
    # unstable, so the infection spreads from rare (Turelli 2022 Eq. 2).
    p_unstable, p_stable = simbiosis.turelli_equilibria(1.2, 0.1, 0.8)
    assert p_unstable == 0.0
    assert 0.6 < p_stable < 0.8
    assert simbiosis.turelli_regime(1.2, 0.1, 0.8) == "mutualist_spread"

    assert simbiosis.turelli_regime(0.95, 0.04, 0.55) == "bistable"
    assert simbiosis.turelli_regime(1.0, 0.0, 0.0) == "fixation"
    assert simbiosis.turelli_regime(1.0, 0.0, 1.0) == "eradicated"


def test_turelli_establishment_probability_finite_n():
    # Exact Wright-Fisher chain (Turelli et al. 2022 Eqs. 6-7).
    low = simbiosis.turelli_establishment_probability(30, 0.05, 0.95, 0.04, 0.55)
    high = simbiosis.turelli_establishment_probability(30, 0.30, 0.95, 0.04, 0.55)
    assert 0.0 <= low <= high <= 1.0
    assert high > low

    mutualist = simbiosis.turelli_establishment_probability(30, 0.05, 1.2, 0.1, 1.0)
    deleterious = simbiosis.turelli_establishment_probability(30, 0.05, 0.95, 0.1, 1.0)
    assert mutualist > deleterious

    # Large-N diffusion approximation stays bounded and monotonic.
    large_low = simbiosis.turelli_establishment_probability(200, 0.05, 1.2, 0.1, 1.0)
    large_high = simbiosis.turelli_establishment_probability(200, 0.5, 1.2, 0.1, 1.0)
    assert 0.0 <= large_low <= large_high <= 1.0


def test_rankin_invasion_conditions():
    # Rankin et al. (2012): r > c / (a s), a s (1 - r) > y_c, z > y.
    assert simbiosis.rankin_ta_invades(0.6, 0.1, 0.5, 0.5)
    assert not simbiosis.rankin_ta_invades(0.3, 0.1, 0.5, 0.5)
    assert simbiosis.rankin_host_resistance_invades(0.5, 0.5, 0.5, 0.1)
    assert not simbiosis.rankin_host_resistance_invades(0.8, 0.5, 0.5, 0.1)
    assert simbiosis.rankin_antitoxin_first_invades(0.2, 0.1)
    assert not simbiosis.rankin_antitoxin_first_invades(0.1, 0.1)
    assert simbiosis.rankin_rock_paper_scissors_condition(0.5, 0.05, 0.5, 0.5, 0.05)


def test_coinfection_transmits_independently_and_rescues_multi_strain_ci(
    deterministic_binomial,
):
    strain_a = _make_strain(toxin=[0, 0, 0, 0], antitoxin=[0, 0, 0, 0], strain_id=1)
    strain_b = _make_strain(toxin=[1, 1, 1, 1], antitoxin=[1, 1, 1, 1], strain_id=2)

    # A co-infected mother x B male: every egg carries both strains, so B's
    # toxin is rescued and all 50 eggs hatch.
    _, _, children, experiment = _run_reproduction([strain_a, strain_b], strain_b)
    assert len(children) == 50
    assert all(len(child._infections) == 2 for child in children)
    assert experiment.cross_type_stats["II"] == [50.0, 50.0]

    # A-only mother x B male: B's toxin has no matching rescue -> full CI.
    _, _, children, experiment = _run_reproduction(strain_a, strain_b)
    assert children == []
    assert experiment.cross_type_stats["II"] == [50.0, 0.0]

    # Independent maternal transmission: A at d=1, B at d=0.5 -> 25 A-only
    # eggs and 25 A+B eggs.
    strain_b_half = _make_strain(
        toxin=[1, 1, 1, 1],
        antitoxin=[1, 1, 1, 1],
        strain_id=2,
        maternal_transmission_rate=0.5,
    )
    _, _, children, _ = _run_reproduction([strain_a, strain_b_half], None)
    assert len(children) == 50
    assert sum(1 for child in children if len(child._infections) == 2) == 25
    assert all(
        any(strain.strain_id == 1 for strain in child._infections)
        for child in children
    )


def test_ci_loss_creates_non_ci_descendant(deterministic_binomial, monkeypatch):
    simbiosis._reset_strain_ids()
    strain = _make_strain(
        toxin=[1, 1, 1, 1],
        antitoxin=[1, 1, 1, 1],
        ci_kill_rate=1.0,
        strain_id=7,
    )
    with monkeypatch.context() as patch:
        patch.setattr(simbiosis, "_rand", lambda: 0.0)
        clone = strain.binary_fission(ci_loss_rate=1.0)
    assert clone.toxin_state == "degraded"
    assert clone.ci_kill_rate == 0.0
    assert clone.antitoxin_state == "functional"
    assert clone.strain_id != strain.strain_id
    assert clone.parent_strain_id == strain.strain_id

    # The non-CI male no longer sterilises uninfected females.
    _, _, children, _ = _run_reproduction(None, clone)
    assert len(children) == 50


def test_host_antidote_rescues_ci_is_inherited_and_has_cost(
    deterministic_binomial,
):
    dad_strain = _make_strain(
        toxin=[1, 1, 1, 1], antitoxin=[1, 1, 1, 1], ci_kill_rate=1.0
    )
    _, _, children, _ = _run_reproduction(None, dad_strain)
    assert children == []

    world = simbiosis.World(1, 1, [["water"]])
    cell = world.map[0][0].insects
    mom = simbiosis.Insect()
    mom.sex = 0
    mom.baseline_fecundity = 0.5
    mom.host_antidote = [1, 1, 1, 1]
    dad = simbiosis.Insect()
    dad.sex = 1
    dad.baseline_fecundity = 0.5
    dad._infections = [dad_strain]
    cell.extend([mom, dad])
    experiment = _make_experiment()
    params = _make_params(host_antidote_cost=0.5)
    mom.reproduce(dad, world, params, experiment)
    children = [child for child in cell if child is not mom and child is not dad]
    # 50 baseline eggs * (1 - 0.5 cost); full host antidote rescue.
    assert len(children) == 25
    assert all(child.host_antidote == [1, 1, 1, 1] for child in children)
    assert experiment.cross_type_stats["UI"] == [25.0, 25.0]


def test_condition_dependent_fecundity_and_fluctuating_factor():
    params = _make_params()
    strain = _make_strain(
        relative_fecundity=0.9, biotin_provisioning=0.4, metabolic_cost=0.05
    )
    low = simbiosis.MapCell()
    low.nitrogen_in_environment = 0.0
    low.amino_acids_to_analogues_ratio = 0.0
    high = simbiosis.MapCell()
    high.nitrogen_in_environment = 1.0
    high.amino_acids_to_analogues_ratio = 1.0
    assert strain.effective_relative_fecundity(low, params) == pytest.approx(1.25)
    assert strain.effective_relative_fecundity(high, params) == pytest.approx(0.85)
    assert strain.effective_relative_fecundity(
        low, params, fitness_factor=1.5
    ) == pytest.approx(1.875)

    experiment = _make_experiment()
    fluctuating = simbiosis.SimulationEngine(
        [["water"]], 2, experiment, _make_params(fitness_cv=0.4)
    )
    simbiosis.random.seed(3)
    factors = [fluctuating._fitness_factor(day) for day in range(10)]
    assert len({round(factor, 6) for factor in factors}) > 1
    assert all(factor > 0.0 for factor in factors)
    static = simbiosis.SimulationEngine(
        [["water"]], 2, experiment, _make_params()
    )
    assert static._fitness_factor(5) == 1.0


def test_horizontal_transfer_and_lgt_restore_ci_and_capture_host_antidote(
    monkeypatch,
):
    simbiosis._reset_strain_ids()
    params = _make_params(horizontal_transmission_rate=1.0, lgt_rate=1.0)
    experiment = _make_experiment()
    world = simbiosis.World(1, 1, [["water"]])
    functional = _make_strain(
        toxin=[1, 1, 1, 1],
        antitoxin=[1, 1, 1, 1],
        strain_id=1,
        toxin_state="functional",
        somatic_tropism=1.0,
    )
    degraded = _make_strain(
        toxin=[0, 0, 0, 0],
        antitoxin=[0, 0, 0, 0],
        strain_id=2,
        toxin_state="degraded",
        ci_kill_rate=0.0,
    )
    host = simbiosis.Insect()
    host.sex = 0
    host._infections = [functional, degraded]
    recipient = simbiosis.Insect()
    recipient.sex = 1
    world.map[0][0].insects.extend([host, recipient])
    engine = simbiosis.SimulationEngine(
        [["water"]], carrying_capacity=2, experiment=experiment, params=params
    )
    monkeypatch.setattr(simbiosis, "_rand", lambda: 0.0)
    engine._apply_horizontal_and_lgt(world, 0)

    assert len(recipient._infections) == 1
    assert experiment.horizontal_transfer_events == 1
    assert host.host_antidote == [1, 1, 1, 1]
    assert experiment.lgt_events == 2
    assert host._infections[1].toxin_state == "functional"
    assert host._infections[1].toxin == [1, 1, 1, 1]
    assert host._infections[1].ci_kill_rate == 1.0


def test_migration_bottleneck_and_well_mixed():
    terrain = [["grass", "water"], ["water", "grass"]]
    world = simbiosis.World(2, 2, terrain)
    insect = simbiosis.Insect()
    insect.x = 0
    insect.y = 0
    insect.initial_x = 0
    insect.initial_y = 0
    world.map[0][0].insects.append(insect)
    insect.migrate(world, migration_rate=0.0)
    assert (insect.x, insect.y) == (0, 0)
    assert insect in world.map[0][0].insects

    experiment = _make_experiment()
    bottleneck_params = _make_params(bottleneck_period=1, bottleneck_survival=0.5)
    bottleneck_engine = simbiosis.SimulationEngine(
        [["water"]], 10, experiment, bottleneck_params
    )
    bottleneck_world = simbiosis.World(1, 1, [["water"]])
    bottleneck_world.map[0][0].insects.extend(
        simbiosis.Insect() for _ in range(10)
    )
    bottleneck_engine._apply_bottleneck(bottleneck_world)
    assert len(bottleneck_world.map[0][0].insects) == 5
    assert experiment.bottleneck_events == 1

    well_mixed_params = _make_params(well_mixed=True)
    well_mixed_experiment = _make_experiment()
    well_mixed_engine = simbiosis.SimulationEngine(
        [["water", "water"]], 2, well_mixed_experiment, well_mixed_params
    )
    mixed_world = simbiosis.World(2, 1, [["water", "water"]])
    insects = [simbiosis.Insect() for _ in range(6)]
    result = well_mixed_engine._well_mixed_regulate(mixed_world, insects)
    assert len(result) == 4  # total capacity 2 cells * 2 per cell
    assert sum(len(cell.insects) for cell in mixed_world.map[0]) == 4


def test_local_relatedness_reports_strain_sharing():
    engine = simbiosis.SimulationEngine(
        [["water"]], 2, _make_experiment(), _make_params()
    )
    world = simbiosis.World(1, 1, [["water"]])
    strain_a = _make_strain(strain_id=1)
    strain_b = _make_strain(strain_id=2)
    host_a = simbiosis.Insect()
    host_a._infections = [strain_a]
    host_b = simbiosis.Insect()
    host_b._infections = [strain_a]
    world.map[0][0].insects = [host_a, host_b]
    assert engine._local_relatedness(world) == 1.0
    host_b._infections = [strain_b]
    assert engine._local_relatedness(world) == 0.0


def test_cli_coinfection_preset_reports_extended_diagnostics(tmp_path, capsys):
    rc = simbiosis.main(
        [
            "--preset",
            "coinfection",
            "--width",
            "4",
            "--height",
            "4",
            "--carrying-capacity",
            "4",
            "--days",
            "2",
            "--seed",
            "1",
            "--display",
            "never",
            "--no-migration-log",
            "--output-dir",
            str(tmp_path),
        ]
    )
    capsys.readouterr()
    assert rc == 0
    path = glob.glob(os.path.join(str(tmp_path), "experiment_*.json"))[0]
    with open(path, "r", encoding="utf-8") as handle:
        data = json.load(handle)
    assert data["preset"] == "coinfection"
    assert len(data["strainMetadata"]) >= 2
    assert len(data["strainFrequencyOverTime"]) == 2
    assert len(data["strainFrequencyOverTime"][-1]) >= 2
    assert data["coinfectionFrequencyOverTime"][0] > 0.0
    assert data["hostAntidoteFrequencyOverTime"][0] == 0.0
    assert data["effectiveFemalePopulationSize"] > 0.0
    assert data["localRelatedness"] is not None
    assert "strainCrossTypeStats" in data
    assert data["scenarioParameters"]["founderStrainCount"] == 2


def test_cli_colony_ci_preset_persists(tmp_path, capsys):
    # Driscoll et al. (2020): a wCfeJ-like CI strain persists under
    # laboratory-colony bottlenecks thanks to vertical transmission, somatic
    # CI and occasional horizontal transfer.
    rc = simbiosis.main(
        [
            "--preset",
            "colony-ci",
            "--width",
            "8",
            "--height",
            "8",
            "--carrying-capacity",
            "8",
            "--days",
            "150",
            "--seed",
            "1",
            "--display",
            "never",
            "--no-migration-log",
            "--output-dir",
            str(tmp_path),
        ]
    )
    capsys.readouterr()
    assert rc == 0
    path = glob.glob(os.path.join(str(tmp_path), "experiment_*.json"))[0]
    with open(path, "r", encoding="utf-8") as handle:
        data = json.load(handle)
    assert data["stopReason"] in {"fixation", "near_fixation"}
    assert data["infectionRatio"][-1] > 0.9


def test_cli_wild_mutualist_spreads_without_ci(tmp_path, capsys):
    # Driscoll et al. (2020) wCfeT-like biotin mutualist + Turelli et al.
    # (2022): with no toxin and average F(1 - mu) > 1, infection spreads
    # without CI.
    rc = simbiosis.main(
        [
            "--preset",
            "wild-mutualist",
            "--width",
            "8",
            "--height",
            "8",
            "--carrying-capacity",
            "8",
            "--days",
            "150",
            "--seed",
            "1",
            "--display",
            "never",
            "--no-migration-log",
            "--output-dir",
            str(tmp_path),
        ]
    )
    capsys.readouterr()
    assert rc == 0
    path = glob.glob(os.path.join(str(tmp_path), "experiment_*.json"))[0]
    with open(path, "r", encoding="utf-8") as handle:
        data = json.load(handle)
    assert data["stopReason"] != "eradicated"
    assert data["infectionRatio"][-1] > 0.35
    assert data["crossTypeStats"]["UI"]["hatchRate"] == pytest.approx(
        1.0, abs=1e-9
    )


def test_cli_post_fixation_days_and_trend_exports(tmp_path, capsys):
    csv_path = tmp_path / "trend.csv"
    svg_path = tmp_path / "trend.svg"
    rc = simbiosis.main(
        [
            "--preset",
            "caspari-watson",
            "--width",
            "12",
            "--height",
            "12",
            "--carrying-capacity",
            "16",
            "--days",
            "500",
            "--post-fixation-days",
            "5",
            "--seed",
            "1",
            "--display",
            "never",
            "--no-migration-log",
            "--output-dir",
            str(tmp_path),
            "--trend-csv",
            str(csv_path),
            "--trend-svg",
            str(svg_path),
        ]
    )
    capsys.readouterr()
    assert rc == 0
    path = glob.glob(os.path.join(str(tmp_path), "experiment_*.json"))[0]
    with open(path, "r", encoding="utf-8") as handle:
        data = json.load(handle)
    assert data["stopReason"] in {"fixation", "near_fixation"}
    assert data["fixationReachedDay"] is not None
    assert data["simulationLength"] > data["fixationReachedDay"]
    assert data["trendSummary"]["daysRecorded"] == len(data["infectionRatio"])
    assert data["trendSummary"]["prevalenceFinal"] == pytest.approx(
        data["infectionRatio"][-1]
    )
    for key in ("lineageTree", "strainSummary", "traitSummary", "trendSummary"):
        assert key in data
    csv_text = csv_path.read_text(encoding="utf-8")
    assert csv_text.startswith("day,infection_ratio,")
    assert len(csv_text.splitlines()) == len(data["infectionRatio"]) + 1
    svg_text = svg_path.read_text(encoding="utf-8")
    assert svg_text.startswith("<svg")
    assert "<polyline" in svg_text


def test_oscillation_period_and_series_stats():
    oscillating = [
        0.5 + 0.3 * math.sin(2.0 * math.pi * index / 10.0)
        for index in range(80)
    ]
    assert simbiosis._estimate_oscillation_period(oscillating) == pytest.approx(
        10.0, abs=1.0
    )
    assert simbiosis._estimate_oscillation_period([0.5] * 20) is None
    stats = simbiosis._series_stats([1.0, 2.0, 3.0])
    assert stats["mean"] == pytest.approx(2.0)
    assert stats["std"] == pytest.approx(math.sqrt(2.0 / 3.0))
    assert stats["final"] == 3.0


def test_lock_key_bits_toxin_pairs_and_binding_affinity():
    simbiosis.random.seed(4)
    params = _make_params(
        lock_key_bits=6, toxin_pairs=2, binding_affinity=0.75
    )
    strain = simbiosis.Wolbachia(params)
    assert len(strain.toxin) == 6
    assert len(strain.antitoxin) == 6
    assert strain.module_count() == 2
    assert len(strain.additional_pairs) == 1
    extra_toxin, extra_antitoxin = strain.additional_pairs[0]
    assert len(extra_toxin) == 6
    assert extra_toxin == extra_antitoxin
    assert strain.binding_affinity == pytest.approx(0.75)
    assert strain.match_lock_and_key(strain) == 1.0


def test_multiple_toxin_pairs_combine_ci(deterministic_binomial):
    mom_primary_only = _make_strain(
        toxin=[0, 0, 0, 0],
        antitoxin=[0, 0, 0, 0],
        ci_kill_rate=1.0,
        ci_rescue_rate=1.0,
        strain_id=1,
    )
    dad_two_pairs = _make_strain(
        toxin=[0, 0, 0, 0],
        antitoxin=[0, 0, 0, 0],
        additional_pairs=[([1, 1, 1, 1], [1, 1, 1, 1])],
        ci_kill_rate=1.0,
        ci_rescue_rate=1.0,
        strain_id=2,
    )
    # The mother's only antitoxin rescues the shared primary module but not
    # the father's extra module, so hatch probability is 0.
    _, _, children, _ = _run_reproduction(mom_primary_only, dad_two_pairs)
    assert children == []

    mom_two_pairs = _make_strain(
        toxin=[0, 0, 0, 0],
        antitoxin=[0, 0, 0, 0],
        additional_pairs=[([1, 1, 1, 1], [1, 1, 1, 1])],
        ci_kill_rate=1.0,
        ci_rescue_rate=1.0,
        strain_id=1,
    )
    _, _, children, _ = _run_reproduction(mom_two_pairs, dad_two_pairs)
    assert len(children) == 50


def test_binding_affinity_scales_rescue_and_mutates(
    deterministic_binomial, monkeypatch
):
    strain = _make_strain(
        toxin=[1, 1, 1, 1],
        antitoxin=[1, 1, 1, 1],
        ci_kill_rate=1.0,
        ci_rescue_rate=1.0,
        binding_affinity=0.5,
        strain_id=1,
    )
    mom, _, children, _ = _run_reproduction(strain, strain)
    # 50 eggs; rescue = 0.5; hatch = 0.5 -> 25 surviving offspring.
    assert mom.breeding_successes == 25
    assert len(children) == 25

    simbiosis._reset_strain_ids()
    experiment = _make_experiment()
    parent = _make_strain(
        toxin=[0, 0, 0, 0],
        antitoxin=[0, 0, 0, 0],
        binding_affinity=0.5,
        strain_id=1,
    )
    experiment.register_strain(parent, origin="founder")
    monkeypatch.setattr(simbiosis, "_rand", lambda: 0.5)
    clone = parent.binary_fission(mutation_rate=1.0, experiment=experiment)
    assert clone.binding_affinity == pytest.approx(0.525)
    assert experiment.lineage_events[-1]["event"] == "mutation"


def test_lineage_tree_and_strain_summary_track_ci_loss(monkeypatch):
    simbiosis._reset_strain_ids()
    experiment = _make_experiment()
    founder = _make_strain(
        toxin=[1, 1, 1, 1],
        antitoxin=[1, 1, 1, 1],
        ci_kill_rate=1.0,
        strain_id=1,
    )
    experiment.register_strain(founder, origin="founder")
    with monkeypatch.context() as patch:
        patch.setattr(simbiosis, "_rand", lambda: 0.0)
        child = founder.binary_fission(ci_loss_rate=1.0, experiment=experiment)
    assert child.parent_strain_id == 1
    assert child.strain_id != 1
    assert experiment.lineage_events[-1]["event"] == "ci_loss"

    tree = experiment.lineage_tree_json()
    assert len(tree) == 1
    assert tree[0]["strainId"] == 1
    assert tree[0]["children"][0]["strainId"] == child.strain_id
    assert tree[0]["children"][0]["origin"] == "ci_loss"

    experiment.final_population_size = 5
    experiment.final_strain_counts = {1: 4, child.strain_id: 1}
    experiment.strain_frequency_over_time = [
        {"strain-1": 0.8, f"strain-{child.strain_id}": 0.0},
        {"strain-1": 0.6, f"strain-{child.strain_id}": 0.2},
    ]
    summary = experiment.strain_summary_json()
    assert summary["strain-1"]["origin"] == "founder"
    assert summary["strain-1"]["finalFrequency"] == pytest.approx(0.8)
    assert summary[f"strain-{child.strain_id}"]["finalFrequency"] == pytest.approx(
        0.2
    )
    assert summary[f"strain-{child.strain_id}"][
        "meanFrequencyOverTime"
    ] == pytest.approx(0.1)


def test_clutch_cap_cooldown_jitter_and_host_genetics(monkeypatch):
    simbiosis.random.seed(1)
    params = _make_params(max_clutches=2, cooldown_jitter=0)
    world = simbiosis.World(1, 1, [["water"]])
    cell = world.map[0][0].insects
    mom = simbiosis.Insect()
    mom.sex = 0
    mom.baseline_fecundity = 0.5
    mom.strains = _make_strain(strain_id=1)
    dad = simbiosis.Insect()
    dad.sex = 1
    dad.baseline_fecundity = 0.5
    cell.extend([mom, dad])
    experiment = _make_experiment()
    for _ in range(3):
        mom.breeding_cooldown = 0
        mom.reproduce(dad, world, params, experiment)
    assert mom.clutches == 2

    # Cooldown jitter: with baseline 0 fecundity no children are made, so the
    # only RNG draw is the jitter itself; _rand()=0 gives 4 - 2 = 2.
    mom2 = simbiosis.Insect()
    mom2.sex = 0
    mom2.baseline_fecundity = 0.0
    dad2 = simbiosis.Insect()
    dad2.sex = 1
    dad2.baseline_fecundity = 0.0
    world2 = simbiosis.World(1, 1, [["water"]])
    world2.map[0][0].insects.extend([mom2, dad2])
    jitter_params = _make_params(max_clutches=0, cooldown_jitter=2)
    with monkeypatch.context() as patch:
        patch.setattr(simbiosis, "_rand", lambda: 0.0)
        mom2.reproduce(dad2, world2, jitter_params, _make_experiment())
    assert mom2.breeding_cooldown == 2

    # Host inheritance noise: midparent 0.5 plus (2*0 - 1)*0.2 = 0.3.
    noise_params = _make_params(host_inheritance_noise=0.2)
    rolls = iter([0.0, 0.5, 0.0])  # sex, baseline draw, noise draw
    with monkeypatch.context() as patch:
        patch.setattr(simbiosis, "_rand", lambda: next(rolls))
        child = simbiosis.Insect(dad, mom, noise_params)
    assert child.baseline_fecundity == pytest.approx(0.3)


def test_host_quality_survival_coupling(monkeypatch):
    params = _make_params(host_survival_coupling=1.0)
    experiment = _make_experiment()
    world = simbiosis.World(1, 1, [["water"]])
    cell = world.map[0][0].insects
    high = simbiosis.Insect()
    high.sex = 1
    high.age = 14
    high.baseline_fecundity = 0.9
    low = simbiosis.Insect()
    low.sex = 1
    low.age = 14
    low.baseline_fecundity = 0.1
    cell.extend([high, low])
    monkeypatch.setattr(simbiosis, "_rand", lambda: 0.2)
    high.age_up(world, experiment, params)
    low.age_up(world, experiment, params)
    assert high in cell
    assert low not in cell


def test_cli_sweeps_mutation_binding_and_lock_key_bits(tmp_path, capsys):
    rc = simbiosis.main(
        [
            "--preset",
            "caspari-watson",
            "--width",
            "3",
            "--height",
            "3",
            "--carrying-capacity",
            "2",
            "--days",
            "1",
            "--seed",
            "2",
            "--display",
            "never",
            "--no-migration-log",
            "--output-dir",
            str(tmp_path),
            "--mutation-rate",
            "0,0.1",
            "--binding-affinity",
            "1.0,0.5",
            "--lock-key-bits",
            "4,6",
        ]
    )
    capsys.readouterr()
    assert rc == 0
    files = glob.glob(os.path.join(str(tmp_path), "experiment_*.json"))
    assert len(files) == 8
    configs = set()
    for path in files:
        with open(path, "r", encoding="utf-8") as handle:
            data = json.load(handle)
        scenario = data["scenarioParameters"]
        configs.add(
            (
                scenario["mutationRate"],
                scenario["bindingAffinity"],
                scenario["lockKeyBits"],
            )
        )
    assert configs == {
        (0.0, 1.0, 4),
        (0.0, 1.0, 6),
        (0.0, 0.5, 4),
        (0.0, 0.5, 6),
        (0.1, 1.0, 4),
        (0.1, 1.0, 6),
        (0.1, 0.5, 4),
        (0.1, 0.5, 6),
    }


def test_cif_modules_are_tandems_with_family_copies_and_primary_views():
    simbiosis.random.seed(5)
    params = _make_params(toxin_pairs=3, cin_modules=1, module_copies=2)
    strain = simbiosis.Wolbachia(params)
    assert [m.family for m in strain.modules] == ["cid", "cid", "cin"]
    # Amplified cid tandems, monomorphic single-copy cin tandem (2024).
    assert [m.copies for m in strain.modules] == [2, 2, 1]
    assert all(m.toxin == m.antitoxin for m in strain.modules)
    assert strain.module_count() == 3 and strain.total_copies() == 5
    # Primary-module views keep single-pair code working.
    assert strain.toxin is strain.modules[0].toxin
    strain.toxin_state = "degraded"
    assert all(m.toxin_state == "degraded" for m in strain.modules)
    assert not strain.has_functional_toxin() and strain.has_functional_antitoxin()


def test_toxin_copy_number_raises_dosage_with_saturating_returns(deterministic_binomial):
    one_copy = _make_strain(ci_kill_rate=0.6)
    _, _, children, _ = _run_reproduction(None, one_copy)
    assert len(children) == 20  # hatch 1 - 0.6
    two_copies = _make_strain(ci_kill_rate=0.6)
    two_copies.modules[0].copies = 2
    _, _, children, _ = _run_reproduction(None, two_copies)
    assert len(children) == 8  # module kill 1 - 0.4**2 = 0.84 -> hatch 0.16


def test_antitoxin_repertoire_breadth_and_2x1_gating(deterministic_binomial):
    dad = _make_strain(toxin=[1, 1, 1, 1], ci_kill_rate=1.0, strain_id=2)
    narrow = _make_strain(toxin=[0, 0, 0, 0], strain_id=1)
    broad = _make_strain(
        toxin=[0, 0, 0, 0],
        additional_pairs=[([1, 1, 1, 1], [1, 1, 1, 1])],
        strain_id=3,
    )
    assert _run_reproduction(narrow, dad)[2] == []
    # A broader antitoxin repertoire rescues the wider range of toxins (2024).
    assert len(_run_reproduction(broad, dad)[2]) == 50

    # TA model: a toxin acts even without its own antitoxin; 2x1 model: a
    # tandem without a working antitoxin is inert (Beckmann et al. 2023).
    no_cifa = _make_strain(toxin=[1, 1, 1, 1], ci_kill_rate=1.0, antitoxin_state="degraded")
    assert _run_reproduction(None, no_cifa)[2] == []
    _, _, children, _ = _run_reproduction(
        None, no_cifa, params=_make_params(ci_model="2x1")
    )
    assert len(children) == 50


def test_antitoxin_loss_requires_inert_toxin_or_redundant_rescue(monkeypatch):
    strain = _make_strain(
        toxin=[1, 1, 1, 1],
        additional_pairs=[([0, 0, 0, 0], [0, 0, 0, 0])],
        strain_id=1,
    )
    first = strain.modules[0]
    # Active toxin with no other antitoxin matching it: losing cifA would be
    # self-incompatible, so it is not allowed (2024 Discussion).
    assert not strain.antitoxin_loss_allowed(first)
    strain.modules[1].antitoxin = [1, 1, 1, 1]  # redundant rescue appears
    assert strain.antitoxin_loss_allowed(first)
    strain.modules[1].antitoxin = [0, 0, 0, 0]
    first.toxin_state = "degraded"  # toxin lost first -> antitoxin is free to go
    assert strain.antitoxin_loss_allowed(first)

    experiment = _make_experiment()
    params = _make_params(antitoxin_loss_rate=1.0)
    with monkeypatch.context() as patch:
        patch.setattr(simbiosis, "_rand", lambda: 0.0)
        child = strain.binary_fission(params=params, experiment=experiment)
    assert child.modules[0].antitoxin_state == "degraded"
    assert child.modules[1].antitoxin_state == "functional"
    assert experiment.repertoire_events["antitoxin_loss"] == 1
    assert experiment.lineage_events[-1]["event"] == "antitoxin_loss"


def test_orphan_toxin_costs_fecundity_except_in_2x1_model():
    strain = _make_strain(toxin=[1, 1, 1, 1], antitoxin_state="degraded")
    assert strain.orphan_toxin_load() == 1.0
    assert strain.orphan_toxin_load("2x1") == 0.0
    cell = simbiosis.MapCell()
    assert strain.effective_relative_fecundity(cell, _make_params()) == pytest.approx(0.5)
    assert strain.effective_relative_fecundity(
        cell, _make_params(ci_model="2x1")
    ) == pytest.approx(1.0)
    cognate = _make_strain(toxin=[1, 1, 1, 1])
    assert cognate.orphan_toxin_load() == 0.0


def test_recombination_creates_chimeric_interface_and_new_lineage(monkeypatch):
    simbiosis._reset_strain_ids()
    strain = _make_strain(
        toxin=[0, 0, 0, 0],
        additional_pairs=[([1, 1, 1, 1], [1, 1, 1, 1])],
        strain_id=1,
    )
    experiment = _make_experiment()
    params = _make_params(cif_recombination_rate=1.0)
    # gate, recipient=0, donor=1, antitoxin interface (0.9 >= 0.5), cut=2.
    rolls = iter([0.0, 0.0, 0.0, 0.9, 0.5])
    with monkeypatch.context() as patch:
        patch.setattr(simbiosis, "_rand", lambda: next(rolls))
        child = strain.binary_fission(params=params, experiment=experiment)
    # Only the antitoxin interface recombined: a new rescue specificity.
    assert child.modules[0].antitoxin == [0, 0, 1, 1]
    assert child.modules[0].toxin == [0, 0, 0, 0]
    assert child.parent_strain_id == 1 and child.strain_id != 1
    assert experiment.repertoire_events["recombination"] == 1
    assert strain.modules[0].antitoxin == [0, 0, 0, 0]  # parent untouched


def test_cif_types_metadata_and_same_type_recombination_gate(monkeypatch):
    simbiosis._reset_strain_ids()
    strain = simbiosis.Wolbachia(
        _make_params(toxin_pairs=2, module_types=("I", "V"))
    )
    assert [m.cif_type for m in strain.modules] == ["I", "V"]
    assert [m.mechanism for m in strain.modules] == [
        "deubiquitinase", "diverse"
    ]
    assert strain.modules[0].describe()["type"] == "I"

    experiment = _make_experiment()
    with monkeypatch.context() as patch:
        patch.setattr(simbiosis, "_rand", lambda: 0.5)
        child = strain.binary_fission(
            params=_make_params(cif_recombination_rate=1.0),
            experiment=experiment,
        )
    assert experiment.repertoire_events["recombination"] == 0
    assert child.modules[0].antitoxin == strain.modules[0].antitoxin


def test_ci_loss_is_per_locus_and_records_cifb_first_order(monkeypatch):
    simbiosis._reset_strain_ids()
    strain = _make_strain(
        toxin=[1, 1, 1, 1],
        additional_pairs=[([0, 0, 0, 0], [0, 0, 0, 0])],
        ci_kill_rate=1.0,
        strain_id=3,
    )
    experiment = _make_experiment()
    rolls = iter([0.0, 1.0])
    with monkeypatch.context() as patch:
        patch.setattr(simbiosis, "_rand", lambda: next(rolls))
        child = strain.binary_fission(
            ci_loss_rate=1.0, experiment=experiment
        )
    assert child.modules[0].toxin_state == "degraded"
    assert child.modules[1].toxin_state == "functional"
    assert child.ci_kill_rate == 1.0
    assert experiment.ci_loss_events == 1
    assert experiment.cif_loss_order["cifB_first"] == 1


def test_antitoxin_loss_blocked_when_another_toxin_depends_on_it():
    strain = _make_strain(
        toxin=[0, 0, 0, 0],
        additional_pairs=[([0, 0, 0, 0], [1, 1, 1, 1])],
        strain_id=1,
    )
    first, second = strain.modules
    first.toxin_state = "degraded"
    # first's antitoxin [0,0,0,0] rescues second's toxin [0,0,0,0] fully
    # while second's own antitoxin [1,1,1,1] does not.
    assert not strain.antitoxin_loss_allowed(first)
    second.toxin_state = "degraded"
    assert strain.antitoxin_loss_allowed(first)


def test_pseudogene_excision_removes_degraded_module_only(monkeypatch):
    simbiosis._reset_strain_ids()
    strain = _make_strain(
        toxin=[1, 1, 1, 1],
        additional_pairs=[([0, 0, 0, 0], [0, 0, 0, 0])],
        strain_id=1,
    )
    strain.modules[1].toxin_state = "degraded"
    strain.modules[1].antitoxin_state = "degraded"
    experiment = _make_experiment()
    with monkeypatch.context() as patch:
        patch.setattr(simbiosis, "_rand", lambda: 0.0)
        child = strain.binary_fission(
            params=_make_params(pseudogene_excision_rate=1.0),
            experiment=experiment,
        )
    assert len(child.modules) == 1
    assert child.modules[0].toxin_state == "functional"
    assert experiment.repertoire_events["excision"] == 1

    single = _make_strain(toxin=[1, 1, 1, 1], strain_id=2)
    single.modules[0].toxin_state = "degraded"
    kept = single.binary_fission(
        params=_make_params(pseudogene_excision_rate=1.0)
    )
    assert len(kept.modules) == 1


def test_lgt_only_transfers_intact_pairs(monkeypatch):
    simbiosis._reset_strain_ids()
    donor = _make_strain(
        toxin=[1, 1, 1, 1], toxin_state="degraded", ci_kill_rate=0.0, strain_id=1
    )
    recipient = _make_strain(
        toxin=[0, 0, 0, 0], toxin_state="degraded", ci_kill_rate=0.0, strain_id=2
    )
    host = simbiosis.Insect()
    host.sex = 0
    host._infections = [donor, recipient]
    world = simbiosis.World(1, 1, [["water"]])
    world.map[0][0].insects.append(host)
    experiment = _make_experiment()
    engine = simbiosis.SimulationEngine(
        [["water"]],
        carrying_capacity=1,
        experiment=experiment,
        params=_make_params(lgt_rate=1.0),
    )
    with monkeypatch.context() as patch:
        patch.setattr(simbiosis, "_rand", lambda: 0.0)
        engine._apply_horizontal_and_lgt(world, 0)
    assert experiment.lgt_events == 0
    assert host._infections[1].strain_id == 2


def test_functional_ci_frequency_excludes_pseudogenized_complex(monkeypatch):
    simbiosis._reset_strain_ids()
    experiment = _make_experiment()
    founder = _make_strain(
        toxin=[1, 1, 1, 1],
        antitoxin=[1, 1, 1, 1],
        ci_kill_rate=1.0,
        strain_id=1,
    )
    founder.ta_phase = "complex"
    experiment.register_strain(founder, origin="founder")
    with monkeypatch.context() as patch:
        patch.setattr(simbiosis, "_rand", lambda: 0.0)
        degraded = founder.binary_fission(
            ci_loss_rate=1.0, experiment=experiment
        )
    experiment.final_population_size = 10
    experiment.final_strain_counts = {1: 4, degraded.strain_id: 6}
    assert experiment.final_ci_functional_frequency() == pytest.approx(0.4)
    record = simbiosis._origin_run_record(
        experiment, "toxin-first", 0.2, 1, 1
    )
    assert record["completeFinalFrequency"] == pytest.approx(1.0)
    assert record["functionalCiFinalFrequency"] == pytest.approx(0.4)
    other = dict(
        record, hypothesis="antitoxin-first", pairId=1, fixed=False
    )
    summary = simbiosis._summarize_origin_records([record, other])
    assert summary["hypotheses"]["toxin-first"][
        "meanFunctionalCiFinalFrequency"
    ] == pytest.approx(0.4)
    assert summary["hypotheses"]["antitoxin-first"][
        "meanFunctionalCiFinalFrequency"
    ] == pytest.approx(0.4)


def test_amplification_deletion_split_and_cin_modules_are_protected(monkeypatch):
    simbiosis._reset_strain_ids()
    strain = _make_strain(toxin=[0, 0, 0, 0], strain_id=1)
    experiment = _make_experiment()
    with monkeypatch.context() as patch:
        patch.setattr(simbiosis, "_rand", lambda: 0.0)
        amplified = strain.binary_fission(
            params=_make_params(module_duplication_rate=1.0), experiment=experiment
        )
        assert amplified.modules[0].copies == 2
        reduced = amplified.binary_fission(
            params=_make_params(module_deletion_rate=1.0), experiment=experiment
        )
        assert reduced.modules[0].copies == 1
        # The last tandem is never deleted.
        kept = reduced.binary_fission(
            params=_make_params(module_deletion_rate=1.0), experiment=experiment
        )
        assert len(kept.modules) == 1
    assert experiment.repertoire_events["duplication"] == 1
    assert experiment.repertoire_events["deletion"] == 1

    # Mutating one copy of an amplified tandem splits off a diverging variant.
    amplified.modules[0].copies = 2
    with monkeypatch.context() as patch:
        patch.setattr(simbiosis, "_rand", lambda: 0.5)
        split = amplified.binary_fission(mutation_rate=1.0)
    assert len(split.modules) == 2
    assert sum(m.copies for m in split.modules) == 2
    assert split.modules[0].toxin != split.modules[1].toxin

    # cin-like (monomorphic) modules never mutate, recombine or amplify.
    cin = _make_strain(toxin=[0, 0, 0, 0], strain_id=2)
    cin.modules[0].family = "cin"
    with monkeypatch.context() as patch:
        patch.setattr(simbiosis, "_rand", lambda: 0.0)
        same = cin.binary_fission(
            mutation_rate=1.0, params=_make_params(module_duplication_rate=1.0)
        )
    assert same.modules[0].toxin == [0, 0, 0, 0] and same.modules[0].copies == 1


def test_host_antidote_repertoire_capture_rescue_cost_and_inheritance(
    deterministic_binomial,
):
    host = simbiosis.Insect()
    assert host.capture_antidote([1, 1, 1, 1])
    assert not host.capture_antidote([1, 1, 1, 1])  # duplicate variant
    assert host.capture_antidote([0, 0, 0, 0])
    assert host.host_antidote == [1, 1, 1, 1] and len(host._antidotes) == 2
    for bits in ([1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0]):
        host.capture_antidote(bits)
    assert len(host._antidotes) == simbiosis.MAX_HOST_ANTIDOTES

    dad_strain = _make_strain(toxin=[0, 0, 0, 0], ci_kill_rate=1.0, strain_id=1)
    world = simbiosis.World(1, 1, [["water"]])
    cell = world.map[0][0].insects
    mom = simbiosis.Insect()
    mom.sex = 0
    mom.baseline_fecundity = 0.5
    mom._antidotes = [[1, 1, 1, 1], [0, 0, 0, 0]]  # second variant rescues
    dad = simbiosis.Insect()
    dad.sex = 1
    dad._infections = [dad_strain]
    cell.extend([mom, dad])
    params = _make_params(host_antidote_cost=0.5)
    mom.reproduce(dad, world, params, _make_experiment())
    children = [c for c in cell if c is not mom and c is not dad]
    # 50 eggs * (1 - 0.5)**2 antidotes = 12 (round-half-even of 12.5).
    assert len(children) == 12
    assert all(c._antidotes == mom._antidotes for c in children)
    assert children[0]._antidotes[0] is not mom._antidotes[0]


def test_density_modulates_ci_fecundity_transmission_and_autophagy_effects():
    cell = simbiosis.MapCell()
    cell.nitrogen_in_environment = 1.0
    cell.amino_acids_to_analogues_ratio = 1.0
    neutral = _make_params()
    strain = _make_strain(
        relative_fecundity=0.8, maternal_transmission_rate=0.9, ci_kill_rate=0.8
    )
    assert strain.tissue_density(1, neutral) == 1.0
    assert strain.effective_transmission(neutral) == pytest.approx(0.9)

    # Lower density -> weaker CI, smaller fecundity cost (Turelli 1994).
    strain.density = 0.5
    assert strain.effective_ci_kill_rate(None, 0, cell, neutral) == pytest.approx(0.4)
    assert strain.effective_relative_fecundity(cell, neutral) == pytest.approx(0.9)
    # Higher density -> leakage shrinks.
    strain.density = 2.0
    assert strain.effective_transmission(neutral) == pytest.approx(0.95)

    # Autophagy represses hub density, CifB counters it, and it raises
    # female-germline density (2021 autophagy paper); wMelCS-like strains
    # (sensitivity 0) are unaffected.
    strain.density = 1.0
    params = _make_params(
        host_autophagy=2.0,
        autophagy_male_effect=1.0,
        autophagy_female_effect=1.0,
        cifb_autophagy_evasion=1.0,
    )
    assert strain.tissue_density(1, params) == pytest.approx(1.0)  # CifB evades
    assert strain.tissue_density(0, params) == pytest.approx(2.0)
    strain.modules[0].toxin_state = "degraded"
    assert strain.tissue_density(1, params) == pytest.approx(0.5)
    strain.autophagy_sensitivity = 0.0
    assert strain.tissue_density(1, params) == pytest.approx(1.0)
    assert strain.tissue_density(0, params) == pytest.approx(1.0)


def test_toxin_efficiency_traits_scale_ci_and_mutate_at_different_speeds(monkeypatch):
    cell = simbiosis.MapCell()
    strain = _make_strain(ci_kill_rate=0.8)
    strain.toxin_localization = 0.5
    strain.toxin_enzymatic_activity = 0.5
    assert strain.effective_ci_kill_rate(None, 0, cell, _make_params()) == pytest.approx(0.2)
    # Localisation signals mutate fastest, enzymatic activity slowest
    # (Beckmann et al. 2023): at mutation_rate 0.3 a draw of 0.5 passes the
    # localisation gate (0.3*4 -> 1.0) but not the enzymatic one (0.3*0.25).
    assert simbiosis.LOCALIZATION_MUTATION_WEIGHT > 1.0 > simbiosis.ENZYMATIC_MUTATION_WEIGHT
    simbiosis._reset_strain_ids()
    experiment = _make_experiment()
    experiment.register_strain(strain, origin="founder")
    monkeypatch.setattr(simbiosis, "_rand", lambda: 0.5)
    clone = strain.binary_fission(mutation_rate=0.3, experiment=experiment)
    assert clone.toxin_localization != 0.5
    assert clone.toxin_enzymatic_activity == 0.5


def test_module_activity_scales_ci_and_overexpression_compensates_hypomorph(
    deterministic_binomial,
):
    wild = _make_strain(ci_kill_rate=0.56)
    _, _, wild_children, _ = _run_reproduction(None, wild)
    assert len(wild_children) == 22  # 50 eggs * 0.44 hatch

    hypo = _make_strain(ci_kill_rate=0.56)
    hypo.modules[0].activity = simbiosis.HYPOMORPH_ACTIVITY_FACTOR
    _, _, hypo_children, _ = _run_reproduction(None, hypo)
    assert len(hypo_children) == 38  # ~76.7% hatch, the V875L phenotype

    boosted = _make_strain(ci_kill_rate=0.56)
    boosted.modules[0].activity = simbiosis.HYPOMORPH_ACTIVITY_FACTOR
    boosted.modules[0].copies = 4
    _, _, boosted_children, _ = _run_reproduction(None, boosted)
    assert len(boosted_children) < len(hypo_children)

    null = _make_strain(ci_kill_rate=0.56, toxin_state="degraded")
    null.modules[0].copies = 8
    _, _, null_children, _ = _run_reproduction(None, null)
    assert len(null_children) == 50  # truncation/null cannot be compensated

    rescuer = _make_strain(ci_kill_rate=0.56)
    rescuer.modules[0].activity = 0.0
    father = _make_strain(ci_kill_rate=1.0)
    _, _, rescued_children, _ = _run_reproduction(rescuer, father)
    assert len(rescued_children) == 50  # antitoxin rescue is unaffected


def test_hypomorph_mutation_records_event_and_preserves_rescue(monkeypatch):
    simbiosis._reset_strain_ids()
    strain = _make_strain(
        toxin=[1, 1, 1, 1], ci_kill_rate=1.0, strain_id=5
    )
    experiment = _make_experiment()
    with monkeypatch.context() as patch:
        patch.setattr(simbiosis, "_rand", lambda: 0.0)
        child = strain.binary_fission(
            params=_make_params(hypomorph_rate=1.0), experiment=experiment
        )
    assert child.modules[0].activity == pytest.approx(
        simbiosis.HYPOMORPH_ACTIVITY_FACTOR
    )
    assert child.modules[0].toxin_state == "functional"
    assert child.modules[0].antitoxin_state == "functional"
    assert child.ci_kill_rate == 1.0
    assert experiment.repertoire_events["hypomorph"] == 1
    assert experiment.lineage_events[-1]["event"] == "hypomorph"

    params = _make_params(
        toxin_pairs=2,
        module_types=("I", "IV"),
        module_activities=(simbiosis.HYPOMORPH_ACTIVITY_FACTOR, 0.0),
    )
    strain = simbiosis.Wolbachia(params)
    assert [m.activity for m in strain.modules] == pytest.approx(
        [simbiosis.HYPOMORPH_ACTIVITY_FACTOR, 0.0]
    )
    assert strain.modules[0].describe()["activity"] == pytest.approx(
        simbiosis.HYPOMORPH_ACTIVITY_FACTOR
    )


def test_intrinsic_ci_strength_tracks_hypomorph_and_dosage():
    params = _make_params(ci_kill_rate=0.56)
    wild = _make_strain(ci_kill_rate=0.56)
    hypo = _make_strain(ci_kill_rate=0.56)
    hypo.modules[0].activity = simbiosis.HYPOMORPH_ACTIVITY_FACTOR
    boosted = _make_strain(ci_kill_rate=0.56)
    boosted.modules[0].activity = simbiosis.HYPOMORPH_ACTIVITY_FACTOR
    boosted.modules[0].copies = 4
    assert wild.intrinsic_ci_strength(params) == pytest.approx(0.56)
    assert hypo.intrinsic_ci_strength(params) == pytest.approx(
        0.56 * simbiosis.HYPOMORPH_ACTIVITY_FACTOR
    )
    assert boosted.intrinsic_ci_strength(params) > hypo.intrinsic_ci_strength(
        params
    )


def test_cli_wyak_hypomorph_preset_reports_activities_and_effective_ci(
    tmp_path, capsys
):
    rc = simbiosis.main(
        [
            "--preset", "wyak-hypomorph",
            "--width", "4", "--height", "4", "--carrying-capacity", "4",
            "--days", "2", "--seed", "1", "--display", "never",
            "--no-migration-log", "--output-dir", str(tmp_path),
        ]
    )
    capsys.readouterr()
    assert rc == 0
    path = glob.glob(os.path.join(str(tmp_path), "experiment_*.json"))[0]
    with open(path, "r", encoding="utf-8") as handle:
        data = json.load(handle)
    assert data["scenarioParameters"]["moduleActivities"] == pytest.approx(
        [simbiosis.HYPOMORPH_ACTIVITY_FACTOR, 0.0]
    )
    assert data["strainMetadata"]["strain-1"]["modules"][0]["activity"] == pytest.approx(
        simbiosis.HYPOMORPH_ACTIVITY_FACTOR
    )
    assert len(data["averageEffectiveCiKillRateOverTime"]) == len(
        data["infectionRatio"]
    )
    assert data["repertoireOverTime"]["meanToxinActivity"][0] == pytest.approx(
        simbiosis.HYPOMORPH_ACTIVITY_FACTOR / 2.0
    )
    assert "effectiveCiKillRate" in data["traitSummary"]
    assert data["trendSummary"]["effectiveCiKillFinal"] is not None


def test_rankin_context_dependent_toxin_and_antitoxin_effects():
    params = _make_params(
        toxin_environment_effect=0.5, antitoxin_environment_benefit=0.2
    )
    strain = _make_strain()
    amino_rich = simbiosis.MapCell()
    amino_rich.amino_acids_to_analogues_ratio = 1.0
    analogue_rich = simbiosis.MapCell()
    analogue_rich.amino_acids_to_analogues_ratio = 0.0
    # Toxin-first: helps where amino acids dominate; antitoxin-first: helps
    # where toxic analogues dominate (Rankin et al. 2012, Discussion).
    assert strain.effective_relative_fecundity(amino_rich, params) == pytest.approx(1.5)
    assert strain.effective_relative_fecundity(analogue_rich, params) == pytest.approx(0.7)


def test_developmental_curing_and_laboratory_paternal_transmission(deterministic_binomial):
    mom_strain = _make_strain(ci_kill_rate=0.0, strain_id=1)
    _, _, children, _ = _run_reproduction(
        mom_strain, None, params=_make_params(developmental_curing_rate=1.0)
    )
    assert len(children) == 50 and all(not c._infections for c in children)

    dad_strain = _make_strain(ci_kill_rate=0.0, strain_id=7)
    _, _, children, _ = _run_reproduction(None, dad_strain)
    assert all(not c._infections for c in children)  # natural: no paternal route
    _, _, children, _ = _run_reproduction(
        None, dad_strain, params=_make_params(paternal_transmission_rate=1.0)
    )
    assert len(children) == 50
    assert all(c.has_strain(7) for c in children)


def test_isolation_barrier_blocks_crossing_until_contact():
    world = simbiosis.World(4, 1, [["grass"] * 4])
    insect = simbiosis.Insect()
    insect.x = 1
    world.map[0][1].insects.append(insect)
    world.barrier_x = 2
    world.barrier_active = True
    assert not insect.move_to_cell(2, 0, 1, 0, world)  # west -> east blocked
    assert insect.move_to_cell(0, 0, 1, 0, world)  # moves within the west half
    world.barrier_active = False
    insect.x = 0
    assert insect.move_to_cell(1, 0, 0, 0, world)
    insect.x = 1
    assert insect.move_to_cell(2, 0, 1, 0, world)  # after contact it crosses


def test_cli_wpip_repertoire_preset_reports_repertoire_diagnostics(tmp_path, capsys):
    rc = simbiosis.main(
        [
            "--preset", "wpip-repertoire",
            "--width", "6", "--height", "6", "--carrying-capacity", "8",
            "--days", "12", "--isolation-days", "5", "--seed", "1",
            "--display", "never", "--no-migration-log",
            "--output-dir", str(tmp_path),
        ]
    )
    capsys.readouterr()
    assert rc == 0
    path = glob.glob(os.path.join(str(tmp_path), "experiment_*.json"))[0]
    with open(path, "r", encoding="utf-8") as handle:
        data = json.load(handle)
    founder = data["strainMetadata"]["strain-1"]
    assert [m["family"] for m in founder["modules"]] == ["cid", "cid", "cid", "cin"]
    assert [m["copies"] for m in founder["modules"]] == [2, 2, 2, 1]
    assert [m["type"] for m in founder["modules"]] == ["I", "I", "I", "IV"]
    assert set(data["repertoireEvents"]) == {
        "recombination", "duplication", "deletion", "antitoxin_loss", "excision",
        "hypomorph",
    }
    assert all("activity" in m for m in founder["modules"])
    series = data["repertoireOverTime"]
    assert len(series["meanModulesPerStrain"]) == len(data["infectionRatio"])
    assert series["meanModulesPerStrain"][0] == pytest.approx(4.0)
    assert series["meanCopiesPerStrain"][0] == pytest.approx(7.0)
    assert data["secondaryContactDay"] == 5
    assert data["scenarioParameters"]["cinModules"] == 1
    assert data["scenarioParameters"]["ciModel"] == "ta"


def test_cli_rejects_invalid_repertoire_options():
    for bad in (
        ["--ci-model", "bogus"],
        ["--cin-modules", "2"],  # exceeds the default single toxin pair
        ["--module-types", "VI"],
        ["--module-types", "I,II", "--toxin-pairs", "1"],
        ["--module-activities", "1.5"],
        ["--module-activities", "0.5,0.5", "--toxin-pairs", "1"],
        ["--isolation-days", "5", "--well-mixed"],
        ["--wolbachia-density", "9"],
    ):
        with pytest.raises(SystemExit):
            simbiosis.main(bad + ["--display", "never", "--no-save", "--days", "1"])


def test_origin_founders_are_solo_and_do_not_induce_or_self_harm(
    deterministic_binomial,
):
    amino_rich = simbiosis.MapCell()
    amino_rich.amino_acids_to_analogues_ratio = 1.0
    analogue_rich = simbiosis.MapCell()
    analogue_rich.amino_acids_to_analogues_ratio = 0.0

    toxin_params = _make_params(
        ci_kill_rate=1.0,
        metabolic_cost=0.05,
        toxin_environment_effect=0.5,
        ta_origin_hypothesis="toxin-first",
    )
    simbiosis._reset_strain_ids()
    toxin_only = simbiosis.Wolbachia(toxin_params)
    assert toxin_only.ta_phase == "toxin-only"
    assert toxin_only.has_functional_toxin()
    assert not toxin_only.has_functional_antitoxin()
    # Direct environmental benefit remains, but none of the CI/orphan costs
    # of a mature toxin-antitoxin pair apply before partner recruitment.
    assert toxin_only.effective_relative_fecundity(
        amino_rich, toxin_params
    ) == pytest.approx(1.45)
    assert toxin_only.effective_relative_fecundity(
        analogue_rich, toxin_params
    ) == pytest.approx(0.45)
    assert toxin_only.orphan_toxin_load() == 0.0
    assert (
        toxin_only.effective_ci_kill_rate(None, 0, amino_rich, toxin_params)
        == 0.0
    )
    # Even a lethal mature CI toxin does not sterilise uninfected eggs until
    # the solo toxin has recruited its partner.
    _, _, children, _ = _run_reproduction(
        None, toxin_only, params=toxin_params
    )
    assert len(children) == 50

    # An antitoxin-first founder has no toxin/CI and gets its direct benefit
    # in analogue-rich cells (Rankin et al. 2012).
    antitoxin_params = _make_params(
        metabolic_cost=0.05,
        antitoxin_environment_benefit=0.3,
        ta_origin_hypothesis="antitoxin-first",
    )
    antitoxin_only = simbiosis.Wolbachia(antitoxin_params)
    assert antitoxin_only.ta_phase == "antitoxin-only"
    assert antitoxin_only.has_functional_antitoxin()
    assert not antitoxin_only.has_functional_toxin()
    assert antitoxin_only.effective_relative_fecundity(
        analogue_rich, antitoxin_params
    ) == pytest.approx(1.25)
    assert antitoxin_only.effective_relative_fecundity(
        amino_rich, antitoxin_params
    ) == pytest.approx(0.95)
    assert antitoxin_only.effective_ci_kill_rate(
        None, 0, analogue_rich, antitoxin_params
    ) == 0.0


def test_recruitment_completes_solo_lineage_and_records_event(monkeypatch):
    simbiosis._reset_strain_ids()
    experiment = _make_experiment()
    params = _make_params(
        ta_recruit_rate=1.0, ta_origin_hypothesis="toxin-first"
    )
    parent = simbiosis.Wolbachia(params)
    experiment.register_strain(parent, origin="founder")
    monkeypatch.setattr(simbiosis, "_rand", lambda: 0.0)
    child = parent.binary_fission(
        experiment=experiment, params=params, day=7
    )
    assert parent.ta_phase == "toxin-only"
    assert child.ta_phase == "complex"
    assert child.antitoxin_state == "functional"
    assert child.antitoxin == child.toxin
    assert experiment.recruitment_events == 1
    assert experiment.recruitment_day == 7
    assert child.parent_strain_id == parent.strain_id
    assert any(
        event["event"] == "recruit_antitoxin"
        for event in experiment.lineage_events
    )

    # The mirror path recruits a cognate toxin for an antitoxin-first gene.
    antitoxin_parent = simbiosis.Wolbachia(
        _make_params(ta_origin_hypothesis="antitoxin-first")
    )
    second = antitoxin_parent.binary_fission(
        experiment=experiment, params=params, day=9
    )
    assert second.ta_phase == "complex"
    assert second.toxin_state == "functional"
    assert second.toxin == second.antitoxin
    assert experiment.recruitment_events == 2
    assert experiment.recruitment_day == 7


def test_origin_summary_picks_more_frequent_fixer_and_reports_ties():
    def row(hypothesis, seed, fixed, effect=0.2):
        return {
            "hypothesis": hypothesis,
            "effect": effect,
            "seed": seed,
            "pairId": seed,
            "fixed": fixed,
            "exactFixation": False,
            "nearFixation": fixed,
            "stopReason": "near_fixation" if fixed else "day_limit",
            "fixationDay": 100 if fixed else None,
            "finalPrevalence": 0.99 if fixed else 0.4,
            "recruited": True,
            "recruitmentDay": 5,
            "completeFinalFrequency": 0.9 if fixed else 0.2,
        }

    records = [
        row("toxin-first", 1, True),
        row("antitoxin-first", 1, False),
        row("toxin-first", 2, True),
        row("antitoxin-first", 2, False),
        row("toxin-first", 3, False),
        row("antitoxin-first", 3, True),
    ]
    summary = simbiosis._summarize_origin_records(records)
    assert summary["winner"] == "toxin-first"
    assert summary["hypotheses"]["toxin-first"]["fixed"] == 2
    assert summary["hypotheses"]["antitoxin-first"]["fixed"] == 1
    assert summary["paired"] == {
        "toxinFirstOnly": 2,
        "antitoxinFirstOnly": 1,
        "bothFixed": 0,
        "neitherFixed": 0,
    }
    assert "More frequent fixation: toxin-first" in simbiosis._format_origin_summary(summary)

    tie = simbiosis._summarize_origin_records(records[:4])
    assert tie["winner"] == "toxin-first"
    tied = simbiosis._summarize_origin_records(
        [row("toxin-first", 1, True), row("antitoxin-first", 1, True)]
    )
    assert tied["winner"] == "tie"
    assert "More frequent fixation: tie" in simbiosis._format_origin_summary(tied)


def test_ta_origin_sweep_jobs_are_paired_and_complete():
    jobs = ta_origin_sweep.build_jobs(seed_count=2, days=1600)
    # The auto design uses one-at-a-time optional profiles for the broad grid.
    assert len(jobs) == 38880  # 9720 combinations x 2 seeds x 2 origins
    assert len({job[0] for job in jobs}) == 9720
    assert {job[10] for job in jobs} == set(ta_origin_sweep.CI_LOSS_RATES)
    assert {job[11] for job in jobs} == set(
        ta_origin_sweep.ANTITOXIN_LOSS_RATES
    )
    assert {job[12] for job in jobs} == set(ta_origin_sweep.LGT_RATES)
    assert {job[13] for job in jobs} == set(
        ta_origin_sweep.RECOMBINATION_RATES
    )
    assert {job[14] for job in jobs} == set(ta_origin_sweep.CI_MODELS)
    assert {job[15] for job in jobs} == set(
        ta_origin_sweep.TOXIN_ENZYMATIC_ACTIVITIES
    )
    assert {job[16] for job in jobs} == set(ta_origin_sweep.HYPOMORPH_RATES)
    assert {job[17] for job in jobs} == set(
        ta_origin_sweep.MUTATION_RATES
    )
    assert {job[18] for job in jobs} == {"one-at-a-time"}
    assert "" in {job[19] for job in jobs}
    assert set(ta_origin_sweep._OPTIONAL_PARAMETER_KEYS) <= {
        job[19] for job in jobs
    }
    pairs: dict[tuple[int, int], list[tuple]] = {}
    for job in jobs:
        pairs.setdefault((job[0], job[8]), []).append(job)
    assert len(pairs) == 19440
    for pair in pairs.values():
        assert len(pair) == 2
        assert {pair[0][1], pair[1][1]} == {
            "toxin-first", "antitoxin-first"
        }
        # Same combo/seed/parameters/days; only the origin differs.
        for index in range(2, len(pair[0])):
            assert pair[0][index] == pair[1][index]
    assert {
        "combo_id", "hypothesis", "seed", "benefit", "cost", "recruit_rate",
        "migration", "p0", "fixed", "recruited", "complete_final_frequency",
        "ci_loss_rate", "antitoxin_loss_rate", "lgt_rate",
        "recombination_rate", "ci_model", "functional_ci_final_frequency",
        "toxin_enzymatic_activity", "hypomorph_rate", "mutation_rate",
        "sweep_design", "sweep_axis", "error", "traceback",
    } <= set(ta_origin_sweep.CSV_FIELDS)

    small = ta_origin_sweep.build_jobs(
        seed_count=1,
        days=10,
        benefits=(0.2,),
        costs=(0.0,),
        recruits=(0.02,),
        migrations=(1.0,),
        prevalences=(0.1,),
        ci_loss_rates=(0.0, 0.01),
        antitoxin_loss_rates=(0.0,),
        lgt_rates=(0.0,),
        recombination_rates=(0.0,),
        ci_models=("ta", "2x1"),
        toxin_enzymatic_activities=(1.0, 0.42),
        hypomorph_rates=(0.0, 0.01),
        mutation_rates=(0.0, 0.02),
    )
    assert len(small) == 64  # 2 rates x 2 models x 2 activities x 2 hypomorph rates x 2 mutation rates x 2 origins
    assert {job[10] for job in small} == {0.0, 0.01}
    assert {job[14] for job in small} == {"ta", "2x1"}
    assert {job[15] for job in small} == {1.0, 0.42}
    assert {job[16] for job in small} == {0.0, 0.01}
    assert {job[17] for job in small} == {0.0, 0.02}
    assert {job[18] for job in small} == {"full"}
    assert {job[19] for job in small} == {""}


def test_ta_origin_sweep_resolves_auto_full_factorial_limit():
    resolve = ta_origin_sweep._resolve_sweep_design
    limit = ta_origin_sweep.AUTO_FULL_FACTORIAL_LIMIT
    assert resolve("auto", limit) == "full"
    assert resolve("auto", limit + 1) == "one-at-a-time"
    assert resolve("full", limit + 1) == "full"
    assert resolve("one-at-a-time", 1) == "one-at-a-time"
    with pytest.raises(ValueError):
        resolve("unknown", 1)


def test_ta_origin_sweep_run_job_returns_csv_record():
    import simbiosis_optimized

    assert ta_origin_sweep.simbiosis is simbiosis_optimized
    job = ta_origin_sweep.build_jobs(seed_count=1, days=2)[0]
    row = ta_origin_sweep.run_job(job)
    assert row["error"] == ""
    assert row["traceback"] == ""
    assert row["hypothesis"] == "toxin-first"
    assert row["combo_id"] == 0
    assert row["sim_day"] == 2
    assert row["fixed"] in (0, 1)
    assert set(row) >= set(ta_origin_sweep.CSV_FIELDS) - {"rc"}


def test_ta_origin_sweep_run_job_records_traceback(monkeypatch):
    def exploding_main(args):
        raise RuntimeError("boom")

    monkeypatch.setattr(ta_origin_sweep.simbiosis, "main", exploding_main)
    job = ta_origin_sweep.build_jobs(seed_count=1, days=2)[0]
    row = ta_origin_sweep.run_job(job)
    assert row["rc"] == 1
    assert row["error"] == "RuntimeError('boom')"
    assert "Traceback (most recent call last):" in row["traceback"]
    assert "RuntimeError: boom" in row["traceback"]


def test_ta_origin_sweep_recycles_workers_and_logs_traceback(
    monkeypatch, tmp_path, capsys
):
    seen_kwargs: dict[str, object] = {}

    class InlineExecutor:
        def __init__(self, **kwargs):
            seen_kwargs.update(kwargs)

        def __enter__(self):
            return self

        def __exit__(self, exc_type, exc, tb):
            return False

        def submit(self, function, job):
            future = ta_origin_sweep.concurrent.futures.Future()
            future.set_result(function(job))
            return future

    def exploding_main(args):
        raise RuntimeError("worker boom")

    monkeypatch.setattr(
        ta_origin_sweep.concurrent.futures,
        "ProcessPoolExecutor",
        InlineExecutor,
    )
    monkeypatch.setattr(ta_origin_sweep.simbiosis, "main", exploding_main)
    output = tmp_path / "sweep.csv"
    summary = tmp_path / "sweep.md"
    rc = ta_origin_sweep.main(
        [
            "--workers", "2",
            "--max-tasks-per-child", "1",
            "--limit", "1",
            "--days", "1",
            "--benefits", "0.2",
            "--costs", "0",
            "--mutation-rates", "0",
            "--recruits", "0.02",
            "--migrations", "1",
            "--prevalences", "0.25",
            "--seeds", "1",
            "--output", str(output),
            "--summary", str(summary),
        ]
    )
    stderr = capsys.readouterr().err
    assert rc == 1
    assert seen_kwargs == {"max_workers": 2, "max_tasks_per_child": 1}
    assert "ERROR: combo 0" in stderr
    assert "RuntimeError: worker boom" in stderr
    csv_text = output.read_text(encoding="utf-8")
    assert "Traceback (most recent call last):" in csv_text
    assert "RuntimeError: worker boom" in csv_text
    assert summary.exists()
    parser = ta_origin_sweep.build_argument_parser()
    assert (
        parser.parse_args([]).max_tasks_per_child
        == ta_origin_sweep.DEFAULT_MAX_TASKS_PER_CHILD
        == 1
    )
    assert (
        parser.parse_args(["--max-tasks-per-child", "5"]).max_tasks_per_child
        == 5
    )


def test_origin_summary_reports_wilson_ci_and_mcnemar_p_value():
    low, high = simbiosis._wilson_interval(0, 2)
    assert low == pytest.approx(0.0)
    assert high == pytest.approx(0.6576, abs=0.002)
    assert simbiosis._wilson_interval(0, 0) == (None, None)
    assert simbiosis._mcnemar_exact_p(27, 47) == pytest.approx(
        0.02651683, rel=1e-5
    )
    assert simbiosis._mcnemar_exact_p(0, 0) == 1.0

    record = {
        "hypothesis": "toxin-first",
        "effect": 0.2,
        "seed": 1,
        "pairId": 1,
        "fixed": True,
        "exactFixation": False,
        "nearFixation": True,
        "stopReason": "near_fixation",
        "fixationDay": 10,
        "finalPrevalence": 0.9,
        "recruited": True,
        "recruitmentDay": 2,
        "completeFinalFrequency": 0.8,
    }
    other = dict(record, hypothesis="antitoxin-first", pairId=1, fixed=False,
                 stopReason="day_limit", fixationDay=None, finalPrevalence=0.3)
    summary = simbiosis._summarize_origin_records([record, other])
    stats = summary["hypotheses"]["toxin-first"]
    assert stats["fixationRate"] == 1.0
    assert stats["fixationRateCI95"][0] > 0.0
    assert stats["fixationRateCI95"][1] == 1.0
    assert summary["pairedTrials"] == 1
    assert summary["mcnemarExactP"] == 1.0


def test_ta_origin_sweep_run_job_passes_configured_repeats(monkeypatch):
    captured: dict[str, list[str]] = {}

    def fake_main(args):
        captured["args"] = list(args)
        print(
            "[1/1] Finished (day_limit) on day 2; "
            "final infection ratio: 0.5000; predicted threshold=n/a"
        )
        print("Toxin-first vs antitoxin-first origin summary")
        print(
            "Toxin-first          1      0      0     0          0"
            "       n/a             0.500          0.000          0.500"
        )
        return 0

    monkeypatch.setattr(ta_origin_sweep.simbiosis, "main", fake_main)
    job = ta_origin_sweep.build_jobs(seed_count=1, days=2)[0]
    row = ta_origin_sweep.run_job(job)
    assert row["error"] == ""
    assert row["functional_ci_final_frequency"] == 0.5
    args = captured["args"]
    assert args[args.index("--repeats") + 1] == str(
        ta_origin_sweep.REPEATS_PER_JOB
    )
    assert args[args.index("--ci-loss-rate") + 1] == "0.0"
    assert args[args.index("--ci-model") + 1] == "ta"
    assert args[args.index("--toxin-enzymatic-activity") + 1] == "1.0"
    assert args[args.index("--hypomorph-rate") + 1] == "0.0"
    assert args[args.index("--mutation-rate") + 1] == "0.0"

    captured.clear()
    mutation_job = ta_origin_sweep.build_jobs(
        seed_count=1,
        days=2,
        benefits=(0.2,),
        costs=(0.0,),
        recruits=(0.02,),
        migrations=(1.0,),
        prevalences=(0.25,),
        mutation_rates=(0.0125,),
    )[0]
    ta_origin_sweep.run_job(mutation_job)
    mutation_args = captured["args"]
    assert mutation_args[mutation_args.index("--mutation-rate") + 1] == "0.0125"


def test_ta_origin_sweep_one_at_a_time_summary_uses_matched_baseline():
    def sweep_row(combo_id, axis, ci_loss, lgt, hypothesis):
        return {
            "combo_id": combo_id,
            "hypothesis": hypothesis,
            "seed": 1000 + combo_id,
            "seed_index": 0,
            "benefit": 0.2,
            "cost": 0.0,
            "recruit_rate": 0.02,
            "migration": 1.0,
            "p0": 0.25,
            "rc": 0,
            "stop_reason": "near_fixation",
            "sim_day": 100,
            "final_prevalence": 0.99,
            "fixed": 1,
            "exact_fixation": 0,
            "near_fixation": 1,
            "recruited": 1,
            "mean_fixation_day": 80.0,
            "mean_final_prevalence": 0.99,
            "complete_final_frequency": 0.8,
            "ci_loss_rate": ci_loss,
            "antitoxin_loss_rate": 0.0,
            "lgt_rate": lgt,
            "recombination_rate": 0.0,
            "ci_model": "ta",
            "toxin_enzymatic_activity": 1.0,
            "hypomorph_rate": 0.0,
            "mutation_rate": 0.0,
            "sweep_design": "one-at-a-time",
            "sweep_axis": axis,
            "seconds": 0.1,
            "error": "",
            "traceback": "",
        }

    rows = [
        sweep_row(0, "", 0.0, 0.0, "toxin-first"),
        sweep_row(0, "", 0.0, 0.0, "antitoxin-first"),
        sweep_row(1, "ci_loss_rate", 0.01, 0.0, "toxin-first"),
        sweep_row(1, "ci_loss_rate", 0.01, 0.0, "antitoxin-first"),
        sweep_row(2, "lgt_rate", 0.0, 0.01, "toxin-first"),
        sweep_row(2, "lgt_rate", 0.0, 0.01, "antitoxin-first"),
    ]
    summary = ta_origin_sweep.summarize_sweep_rows(rows)
    assert summary["sweepDesign"] == "one-at-a-time"
    ci_entries = {
        entry["value"]: entry["summary"]
        for entry in summary["byParameter"]["ci_loss_rate"]
    }
    assert ci_entries[0.0]["hypotheses"]["toxin-first"]["runs"] == 1
    assert ci_entries[0.01]["hypotheses"]["toxin-first"]["runs"] == 1
    lgt_entries = {
        entry["value"]: entry["summary"]
        for entry in summary["byParameter"]["lgt_rate"]
    }
    assert lgt_entries[0.0]["hypotheses"]["toxin-first"]["runs"] == 1
    assert lgt_entries[0.01]["hypotheses"]["toxin-first"]["runs"] == 1
    benefit_entries = summary["byParameter"]["benefit"]
    assert benefit_entries[0]["summary"]["hypotheses"]["toxin-first"]["runs"] == 3


def test_ta_origin_sweep_repeats_each_combination_and_writes_summary(tmp_path):
    jobs = ta_origin_sweep.build_jobs(
        seed_count=3,
        days=10,
        benefits=(0.2,),
        costs=(0.0,),
        recruits=(0.02,),
        migrations=(1.0,),
        prevalences=(0.25,),
        mutation_rates=(0.0,),
        ci_loss_rates=(0.0,),
        antitoxin_loss_rates=(0.0,),
        lgt_rates=(0.0,),
        recombination_rates=(0.0,),
        ci_models=("ta",),
        toxin_enzymatic_activities=(1.0,),
        hypomorph_rates=(0.0,),
    )
    assert len(jobs) == 6  # one combination x 3 paired trials x 2 origins
    assert len({job[0] for job in jobs}) == 1
    assert len({job[8] for job in jobs}) == 3  # distinct seed_index values
    assert len({job[2] for job in jobs}) == 3  # distinct seeds
    assert ta_origin_sweep.build_argument_parser().parse_args(
        ["--repeats", "4"]
    ).seeds == 4
    plan = ta_origin_sweep.format_run_plan(
        job_count=864,
        combinations=216,
        paired_trials=2,
        repeats_per_job=3,
        workers=16,
    )
    assert plan.startswith("Running 2592 simulations")
    assert "2 paired trials per combination x 2 origins x 3 repeats per job" in plan
    assert "= 864 jobs" in plan

    def sweep_row(
        combo_id,
        hypothesis,
        seed_index,
        benefit,
        fixed,
        error="",
    ):
        return {
            "combo_id": combo_id,
            "hypothesis": hypothesis,
            "seed": 1000 + combo_id * 10 + seed_index,
            "seed_index": seed_index,
            "benefit": benefit,
            "cost": 0.0,
            "recruit_rate": 0.02,
            "migration": 1.0,
            "p0": 0.25,
            "rc": 0,
            "stop_reason": "near_fixation" if fixed else "day_limit",
            "sim_day": 100 if fixed else 50,
            "final_prevalence": 0.99 if fixed else 0.4,
            "fixed": int(fixed),
            "exact_fixation": 0,
            "near_fixation": int(fixed),
            "recruited": 1,
            "mean_fixation_day": 80.0 if fixed else None,
            "mean_final_prevalence": 0.99 if fixed else 0.4,
            "complete_final_frequency": 0.8 if fixed else 0.2,
            "mutation_rate": 0.0,
            "seconds": 0.1,
            "error": error,
        }

    rows = [
        sweep_row(0, "toxin-first", 0, 0.1, True),
        sweep_row(0, "antitoxin-first", 0, 0.1, True),
        sweep_row(0, "toxin-first", 1, 0.1, True),
        sweep_row(0, "antitoxin-first", 1, 0.1, False),
        sweep_row(1, "toxin-first", 0, 0.2, False),
        sweep_row(1, "antitoxin-first", 0, 0.2, True),
        sweep_row(1, "toxin-first", 1, 0.2, False),
        sweep_row(1, "antitoxin-first", 1, 0.2, False),
        sweep_row(1, "toxin-first", 2, 0.2, False, error="boom"),
    ]
    summary = ta_origin_sweep.summarize_sweep_rows(rows)
    assert summary["simulations"] == 9
    assert summary["validSimulations"] == 8
    assert summary["errors"] == 1
    assert summary["combinationCount"] == 2
    assert summary["pairedTrials"] == 4
    assert summary["overall"]["hypotheses"]["toxin-first"]["fixed"] == 2
    assert summary["overall"]["hypotheses"]["antitoxin-first"]["fixed"] == 2
    assert summary["overall"]["paired"] == {
        "toxinFirstOnly": 1,
        "antitoxinFirstOnly": 1,
        "bothFixed": 1,
        "neitherFixed": 1,
    }
    assert summary["combinationsWithBothFixation"] == 1
    assert summary["combinationsWithToxinFixation"] == 1
    assert summary["combinationsWithAntitoxinFixation"] == 2
    benefit_values = [
        entry["value"] for entry in summary["byParameter"]["benefit"]
    ]
    assert benefit_values == [0.1, 0.2]
    assert summary["byParameter"]["mutation_rate"][0]["value"] == 0.0
    assert summary["combinationSummaries"][0]["comboId"] == 0
    assert summary["combinationSummaries"][0]["mutation_rate"] == 0.0

    path = ta_origin_sweep.write_sweep_summary(
        summary, tmp_path / "summary.md"
    )
    text = path.read_text(encoding="utf-8")
    assert "## Overall results" in text
    assert "Fixation rate (95% Wilson CI)" in text
    assert "## By benefit" in text
    assert "## By mutation rate" in text
    assert "| Mutation |" in text
    assert "## Per-combination results" in text
    assert "1/2" in text


def test_optimized_simulator_matches_reference_seeded_output(tmp_path):
    import simbiosis_optimized

    base_args = [
        "--preset", "wpip-repertoire",
        "--days", "10",
        "--width", "6",
        "--height", "6",
        "--carrying-capacity", "6",
        "--seed", "7",
        "--display", "never",
        "--no-migration-log",
        "--mutation-rate", "0.01",
        "--ci-loss-rate", "0.01",
        "--hypomorph-rate", "0.01",
        "--cif-recombination-rate", "0.01",
        "--module-duplication-rate", "0.01",
        "--antitoxin-loss-rate", "0.01",
    ]
    outputs = {}
    for label, module in (
        ("reference", simbiosis),
        ("optimized", simbiosis_optimized),
    ):
        output_dir = tmp_path / label
        output_dir.mkdir()
        rc = module.main(base_args + ["--output-dir", str(output_dir)])
        assert rc == 0
        files = sorted(output_dir.glob("experiment_*.json"))
        assert len(files) == 1
        data = json.loads(files[0].read_text(encoding="utf-8"))
        data.pop("startTime", None)
        data.pop("start_time", None)
        outputs[label] = data
    assert outputs["optimized"] == outputs["reference"]


def test_optimized_lean_no_save_summary_matches_reference():
    import contextlib
    import io

    import simbiosis_optimized

    args = [
        "--preset", "ta-origin",
        "--ta-origin", "toxin-first",
        "--ta-origin-effect", "0.3",
        "--days", "40",
        "--repeats", "1",
        "--width", "8",
        "--height", "8",
        "--carrying-capacity", "8",
        "--seed", "5",
        "--display", "never",
        "--no-save",
        "--no-migration-log",
        "--mutation-rate", "0.01",
        "--ci-loss-rate", "0.01",
        "--hypomorph-rate", "0.01",
    ]
    output = {}
    for label, module in (
        ("reference", simbiosis),
        ("optimized", simbiosis_optimized),
    ):
        stream = io.StringIO()
        with contextlib.redirect_stdout(stream):
            rc = module.main(args)
        assert rc == 0
        output[label] = stream.getvalue()
    assert "Toxin-first vs antitoxin-first origin summary" in output["optimized"]
    assert output["optimized"] == output["reference"]


def test_cli_origin_study_runs_paired_hypotheses_and_prints_summary(tmp_path, capsys):
    rc = simbiosis.main(
        [
            "--preset", "ta-origin",
            "--width", "4", "--height", "4", "--carrying-capacity", "2",
            "--days", "3", "--repeats", "1", "--ta-origin-effect", "0.3",
            "--seed", "11", "--no-migration-log",
            "--output-dir", str(tmp_path),
        ]
    )
    out = capsys.readouterr().out
    assert rc == 0
    assert "Toxin-first vs antitoxin-first origin summary" in out
    paths = sorted(glob.glob(os.path.join(str(tmp_path), "experiment_*.json")))
    assert len(paths) == 2
    data = [json.load(open(path, "r", encoding="utf-8")) for path in paths]
    assert {row["scenarioParameters"]["taOrigin"] for row in data} == {
        "toxin-first", "antitoxin-first"
    }
    founders = [row["strainMetadata"]["strain-1"] for row in data]
    assert {f["taPhase"] for f in founders} == {"toxin-only", "antitoxin-only"}
    # Paired runs start from the same paired seed, so their first-day
    # infection ratio and environment setup match despite different solo genes.
    assert data[0]["infectionRatio"][0] == pytest.approx(
        data[1]["infectionRatio"][0]
    )


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__]))
