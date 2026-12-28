# Simbiosis

The bacteria *Wolbachia* is the most common reproductive parasite on Earth, a position it claimed through a very simple toxin-antidote system. Through the production of a lethal toxin in an infected male's testes and a matching antidote in an infected female's eggs, infection becomes advantageous and eventually necessary for successful reproduction. Described is a simple online simulation for modeling the emergence and spread of infectious agents like *Wolbachia* in mosquito populations, which is helping to elucidate how such a "chicken vs. egg" system evolved in the first place.

This work builds off “Modeling emergence of Wolbachia toxin-antidote protein functions with an evolutionary algorithm” by Beckmann *et al.*, published in 2023.

## Program layout

| Path | Role |
| --- | --- |
| [`simbiosis.py`](./simbiosis.py) | Standard-library-only Python 3 agent-based simulation, analytical helpers and CLI. |
| [`ta_origin_sweep.py`](./ta_origin_sweep.py) | Standard-library parallel driver that runs paired toxin-first/antitoxin-first parameter sweeps through the `simbiosis.py` CLI. |
| [`tests/test_simbiosis.py`](./tests/test_simbiosis.py) | `pytest` suite covering the analytical helpers, agent-based rules, origin study, sweep driver and CLI output. |
| [`world/`](./world) | The original browser simulation (canvas display, terrain map editor and charts). The Python CLI mirrors its grid, terrain and colour conventions. |
| [`background/`](./background) | Reference papers, paper notes and project notes used for the model's biological assumptions. |

[`simbiosis.py`](./simbiosis.py) renders the simulation to the terminal as a matrix of coloured `■` characters that updates in place each day. The live view uses the terminal's alternate screen buffer, so redraws do not accumulate in scrollback; when output is redirected it prints a single final snapshot instead. Red cells are uninfected, blue cells are infected, and white cells are empty (mixed cells are purple), matching the web canvas. The environment map is shown beside the infection map: with colour, cyan is water, green is grass and brown is mountain; with `--no-color`, they use `~`, `.` and `^`.

If no terrain map is supplied, the program generates one on startup using the same rules as the web map editor: every cell is grass, each cell has a 6.25% chance of becoming water, and a mountain line is drawn between random points on opposite edges. A map can also be loaded from a JSON matrix with `--terrain-file`.

A bare `python simbiosis.py` runs the paired toxin-first/antitoxin-first study (`--preset ta-origin`): an 18×18 grid, 32 insects per cell, two benefit strengths, three paired seeds and both hypotheses (12 runs). Use `--preset fine-commensal` for the calibrated single-run scenario.

```powershell
# Default paired origin study (12 runs; prints the summary table)
python simbiosis.py

# Calibrated 36x36 fine-commensal single run, animated in the terminal
python simbiosis.py --preset fine-commensal

# Quick deterministic preview
python simbiosis.py --preset fine-commensal --days 60 --seed 1

# Compare paper presets without animation or JSON files
python simbiosis.py --preset turelli-simulans --days 400 --display never --no-save
python simbiosis.py --preset caspari-watson --days 400 --display never --no-save

# Single hypothesis or custom benefit sweep
python simbiosis.py --ta-origin toxin-first --ta-origin-effect "0.1,0.2,0.3" --days 600 --no-save
python simbiosis.py --preset fine-commensal --ta-origin both --ta-origin-effect 0.25 --repeats 2

# Save per-run JSON plus origin_summary_<timestamp>.json
python simbiosis.py --output-dir experiments

# Post-fixation observation + dependency-free trend graph/CSV
python simbiosis.py --preset caspari-watson --days 500 --post-fixation-days 60 --trend-csv trends.csv --trend-svg trends.svg

# Real-world scenarios
python simbiosis.py --preset wild-mutualist --days 150 --seed 1
python simbiosis.py --preset colony-ci --days 150 --seed 1
python simbiosis.py --preset coinfection --days 150 --seed 1
python simbiosis.py --preset coinfection --host-antidote-rate 0.5 --lgt-rate 0.01

# Single infected female introduction / well-mixed finite-N comparison
python simbiosis.py --infected-female-count 1 --infected-male-count 0 --well-mixed --days 300 --seed 1

# Parameter sweep over CI binding mutation and specificity length
python simbiosis.py --preset caspari-watson --days 300 --mutation-rate "0,0.02,0.05" --binding-affinity "1.0,0.5" --lock-key-bits "4,6" --display never --no-save

# Save experiment JSON files for analysis
python simbiosis.py --preset fine-commensal --days 240 --display never --output-dir experiments

# Tests
python -m pytest tests/test_simbiosis.py -q
```

## Model overview

The simulation is an overlapping-generation, grid-based individual model of *Wolbachia* in a mosquito population.

- **World.** The default grid is 36×36 cells with 64 insects per cell. Terrain is grass, water or mountain; each cell also has two random resource values, `nitrogen_in_environment` and `amino_acids_to_analogues_ratio`, in [0, 1). Mountains are traversable only 25% of the time via `Insect.can_traverse_cell`.
- **Life cycle.** Insects are assigned a random initial age from 0 to 13. They mature after 14 days. A female needs a blood meal (taken on land) and must be on a water cell to lay eggs; each brood starts a 4-day breeding cooldown (modified by `--cooldown-jitter`), and each female is capped at `--max-clutches` broods (default 3; the legacy Fine/Turelli presets set it to 0, meaning uncapped).
- **Movement.** Each day an insect may perform a movement pass with probability `--migration-rate`. The pass prioritizes: (1) seeking the nearest land cell when it needs blood and is on water, drinking blood when on land; (2) seeking the nearest water cell when it is ready to breed, is blood-fed and is not on water; (3) moving to a neighbouring cell with the lowest insect count; and (4) otherwise moving to a random neighbouring cell while in breeding cooldown. `--migration-rate` therefore scales dispersal and local mixing.
- **Mating and regulation.** Mating is random among mature males in the same cell by default; `--mating-mode tournament` runs a 3-male tournament on host baseline quality. After births and deaths each cell is thinned to carrying capacity by random culling (`--population-control random`, the neutral Fine/Turelli default) or by keeping the highest host quality (`--population-control fitness`). `--well-mixed` replaces local mating and per-cell regulation with one global mating pool, global carrying capacity and uniform redistribution.
- **Spatial isolation.** `--isolation-days N` places a barrier at `width // 2` that prevents insects crossing between the west and east halves for N days, then removes it for secondary contact. This needs a spatial world at least two cells wide and is disallowed with `--well-mixed`.
- **Bottlenecks.** `--bottleneck-period P` randomly thins every cell by `--bottleneck-survival` every P days, modelling colony bottlenecks.
- **Spatial diagnostics.** Local relatedness (`localRelatedness` / `localRelatednessOverTime`) pools, across cells with at least two infected hosts, the expected number of shared strains per random pair of infected hosts (a pair sharing more than one strain counts once per shared strain); it is the local-`r` analogue used by Rankin et al. (2012). `effectiveFemalePopulationSize` is the harmonic mean of the adult female census over time, sensitive to bottlenecks.

### Daily cycle

```mermaid
flowchart TD
    A["Create terrain, resources, insects and founder strains"] --> B["Seed initial infections and host antidotes"]
    B --> C{"Stop condition met?"}
    C -->|"Eradicated"| Z["Finalize counts, summaries and outputs"]
    C -->|"Fixation reached and no post-fixation window"| Z
    C -->|"Day limit"| Z
    C -->|"Continue"| D["Record prevalence, traits, repertoire, relatedness and lineage statistics"]
    D --> E["Each insect migrates: land/water seeking, density leveling or random movement"]
    E --> F["Mature females on water choose a mate and lay one brood"]
    F --> G["Eggs inherit strains independently; CI rescue is evaluated per toxin module"]
    G --> H["Offspring inherit host quality and antidotes; strains mutate, lose loci, rearrange repertoires or recruit partners"]
    H --> I["Insects age; baseline mortality and infection-dependent survival apply"]
    I --> J["Horizontal transmission and lateral gene transfer act between co-located hosts"]
    J --> K{"Bottleneck day?"}
    K -->|"Yes"| L["Thin each cell by bottleneck survival"]
    K -->|"No"| M{"Population regulation"}
    L --> M
    M -->|"Default"| N["Trim each cell to carrying capacity"]
    M -->|"Well-mixed"| O["Trim global population and redistribute"]
    N --> C
    O --> C
```

### Stopping and fixation

A run stops when any of these conditions is met:

- **Eradication:** the population is empty or no insect is infected (`stopReason = "eradicated"`).
- **Fixation:** overall prevalence stays at or above `--fixation-threshold` (default 0.99) for `--fixation-window` consecutive days (default 5). `stopReason` is `"fixation"` for exactly 100% prevalence and `"near_fixation"` otherwise. `fixationReachedDay` records the first day the criterion was met.
- **Day limit:** the simulation reaches `--days` (`stopReason = "day_limit"`).
- **Post-fixation observation:** when `--post-fixation-days N` is positive, recording continues for N more days after fixation/near-fixation is detected (or until the day limit, whichever comes first), allowing post-fixation CI decay or cycling to be observed.

Fixation is deliberately defined by a window rather than exact 100% because imperfect maternal transmission produces a high stable equilibrium rather than complete infection.

## Infection model

### Fine/Turelli core

The core follows Fine (1978) and Turelli (1994). Each infected strain carries five population-genetic parameters:

| Trait | Fine notation | Turelli notation | Meaning |
| --- | --- | --- | --- |
| `relative_fecundity` | α | F | Egg-count multiplier for infected females relative to uninfected females of the same host quality. |
| `maternal_transmission_rate` | d | 1 − μ | Probability an egg from an infected mother inherits the strain. Leakage is μ = 1 − d. |
| `ci_kill_rate` | w | s_h | Hatch reduction when a male's toxin is not rescued; incompatible hatch rate is H = 1 − s_h. |
| `ci_rescue_rate` | — | — | Rescue probability for compatible infected eggs; for a clonal pair with full match, H_ii = 1. |
| `relative_survival` | β | — | Cumulative adult survival of infected insects relative to uninfected insects. |

The core recursions are implemented in `fine_next_generation`, `turelli_mean_fitness` and `turelli_next_generation`:

- Fine's equation (1) is `B' = β B α d (1 − B + Bα) / [β B α d (1 − B + Bα) + (1 − B + Bα − Bαw)(1 − B + Bα − Bαd)]`.
- Turelli's mean fitness is `W(p) = 1 − p(s_h + s_f) + p² s_h (1 − Fμ)`, with `s_f = 1 − F`.
- Turelli's projection is `p' = p F (1 − μ) / W(p)`.

`predictedThreshold` and `predictedEquilibrium` in each JSON record are computed with `turelli_equilibria(F × β, 1 − d, 1 − s_h)`, using Fine's αβ product as the effective fecundity so that the analytical check matches the combined fecundity and survival effects.

### Reproduction, CI and rescue

For each brood of a mated female:

1. **Egg count.** The base brood is `round(100 × host baseline_fecundity)`. Each carried strain multiplies the brood by its effective relative fecundity (`effective_relative_fecundity`); the product applies when a host carries multiple strains. Carrying host chromosomal antidotes multiplies eggs by `(1 − --host-antidote-cost)^number_of_antidotes`.
2. **Maternal transmission.** Each strain is transmitted independently with probability `effective_transmission`, which combines `maternal_transmission_rate`, `ovarian_tropism` and intracellular density. Eggs are grouped by the exact subset of strains they inherit, so co-transmission of two strains has probability d₁ × d₂.
3. **CI and rescue.** A male expresses every functional toxin module carried by every strain he carries. Each male toxin module is checked against the egg's inherited strains and the mother's host antidotes:
   - Module kill strength is `1 − (1 − kill)^copies`, where `kill` is the strain's context-dependent `effective_ci_kill_rate` and `copies` is the module copy number (saturating returns for extra toxin copies).
   - The egg rescues a module if any host antidote matches it or any inherited strain carries a matching functional antitoxin. The rescue strength is the maximum match, weighted by that strain's `ci_rescue_rate`, `binding_affinity` and the lock-and-key bit-match fraction.
   - The hatch factor for one module is `1 − module_kill × (1 − rescue)`; factors across modules and across all of the father's strains multiply.
   - In `--ci-model 2x1`, a male module without a functional antitoxin (cifA-like partner) is inert: sterility requires both cifA and cifB, while only cifA contributes rescue.
4. **Offspring.** Surviving eggs become insects that inherit a clone of each inherited strain. Strains may be cured during development (`--developmental-curing-rate`) or acquired paternally (`--paternal-transmission-rate`, a laboratory-only route that is off by default).
5. **Diagnostics.** Total eggs and surviving offspring are accumulated for the mother/father cross categories `UU`, `UI`, `IU` and `II`, and per-strain/host-antidote genotype hatch rates are recorded in `strainCrossTypeStats`.

```mermaid
flowchart TD
    A["Male strain and toxin module"] --> B["Context-dependent kill: s_h x somatic tropism x localization x enzymatic activity x male density x age decay x temperature"]
    B --> C["Module kill = 1 - (1 - kill)^copies"]
    D["Egg inherited strains and maternal host antidotes"] --> E["Best rescue = max(host antidote match, strain rescue x binding affinity x bit-match)"]
    C --> F["Module hatch factor = 1 - module_kill x (1 - rescue)"]
    E --> F
    F -->|"More modules or male strains"| A
    F --> G["Brood hatch probability"]
```

### Lock-and-key repertoires

Each strain's CI system is a list of toxin-antitoxin tandems represented by `CifModule`. Each module contains:

- `toxin` and `antitoxin`: equal-length bit vectors whose fraction of matching bits gives the compatibility score. A clonal strain starts with cognate vectors (score 1.0). `--lock-key-bits` sets the vector length (default 4; range 1–8).
- `toxin_state` and `antitoxin_state`: `functional`, `degraded` or `absent`.
- `copies`: tandem copy number (1–8). Extra copies raise toxin dosage; antitoxin copies do not increase rescue.
- `family`: `cid` (amplified, polymorphic) or `cin` (monomorphic; never mutates, recombines or amplifies).

`--toxin-pairs` sets the repertoire size (1–6), `--cin-modules` makes that many of the modules monomorphic cin-like tandems, and `--module-copies` sets the initial amplification of cid-like modules. A hybrid repertoire can therefore begin with amplified cid tandems plus one or more cin tandems. Repertoire size is capped at 12 modules (`MAX_MODULES`), including variants split from amplified copies.

A strain's primary module is exposed through `toxin`, `antitoxin`, `toxin_state` and `antitoxin_state`; `additional_pairs` exposes the remaining modules. `match_lock_and_key` returns the primary-module bit-match fraction, while `best_self_rescue` returns the best match between a toxin and the strain's own functional antitoxins.

### Intracellular density, cell-type effects and CI efficiency

- `--wolbachia-density` (attribute `density`, mutable, 0.05–3.0) scales CI strength, the deviation of fecundity from 1 and transmission fidelity.
- `--host-autophagy`, `--autophagy-male-effect`, `--autophagy-female-effect`, `--cifb-autophagy-evasion` and `--autophagy-sensitivity` implement host-autophagy regulation. In the male gonadal hub, autophagy lowers density unless a functional CifB-like toxin evades it; in the female germline autophagy raises density. Strain sensitivity can make a strain insensitive (`autophagy_sensitivity` ≈ 0).
- `--toxin-localization` and `--toxin-enzymatic-activity` are mutable toxin efficiency multipliers that scale CI kill. Localisation mutates four times faster and enzymatic activity one quarter as fast as the default per-trait rate.
- `--ci-age-decay-rate` reduces kill after male age 14 by `1 − rate × (age − 14)`.
- `--temperature`, `--temperature-amplitude`, `--temperature-period` and `--ci-temperature-sensitivity` add thermal context. Temperature is `--temperature + amplitude × (seasonal sine + 0.5 × cell microclimate offset)`; kill is multiplied by `1 + sensitivity × (T − 25) / 10`, clamped to [0, 1].
- `--fitness-cv` and `--seasonal-amplitude`/`--seasonal-period` add a shared daily multiplier to infected-female fecundity: a lognormal factor with the requested coefficient of variation and an optional sine seasonal term.

### Conditional mutualism, tissue tropism and environmental effects

- `--biotin-provisioning` adds a fecundity benefit largest in resource-poor cells (low nitrogen and low amino-acid/analogue ratio), modelling wCfeT's BOOM operon. `--metabolic-cost` subtracts from infected-female fecundity.
- `--ovarian-tropism` scales maternal transmission; `--somatic-tropism` scales CI induction and horizontal transmission.
- `--toxin-environment-effect` gives a functional toxin a direct fecundity benefit in amino-acid-rich cells and a cost in analogue-rich cells. `--antitoxin-environment-benefit` gives a functional antitoxin a direct benefit where analogues dominate. Both use the cell's `amino_acids_to_analogues_ratio` and serve the toxin-first/antitoxin-first origin study.
- `--orphan-toxin-cost` penalises each active toxin module that the strain cannot fully rescue itself, representing self-incompatibility or host toxicity. Orphan load is `Σ(1 − best self-rescue)` over functional toxin modules; it is zero in the `2x1` model and for a toxin-only origin founder.
- `--host-antidote-rate` seeds a fraction of hosts with a chromosomal antidote matching a founder toxin. `--host-antidote-cost` reduces fecundity per carried antidote. Hosts can accumulate up to four distinct captured antidotes and inherit their whole antidote repertoire from either parent (haploid inheritance, with mutation when enabled).

### Evolution, loss and transfer

- **Point mutation.** `--mutation-rate` (default 0) is a per-trait per-birth probability. Specificity mutations flip one shared toxin/antitoxin bit (keeping a module self-cognate) and, for an amplified tandem, split off a diverging single-copy variant. Quantitative traits move by a random ± amount up to 0.05 and are clamped to their bounds. Core mutable traits are relative fecundity, maternal transmission, relative survival, CI kill rate and CI rescue rate. During actual simulation births, real-world traits also mutate: biotin provisioning, metabolic cost, ovarian tropism, somatic tropism, binding affinity, toxin localisation, toxin enzymatic activity, density and autophagy sensitivity.
- **CI loss.** `--ci-loss-rate` degrades one functional toxin module at a time; the strain stops inducing CI (`ci_kill_rate = 0`) only when its last functional toxin is gone. The antitoxin remains, so a non-CI descendant can still rescue.
- **Conditional antitoxin loss.** `--antitoxin-loss-rate` may degrade a functional antitoxin only when its toxin is already inert or another functional antitoxin still fully matches that toxin. This is the cidA-loss pattern in which the strain's own cidB remains rescued by another tandem.
- **Repertoire rearrangement.** `--cif-recombination-rate` crosses toxin or antitoxin interfaces of two cid modules; `--module-duplication-rate` amplifies a tandem up to 8 copies; `--module-deletion-rate` loses a copy, or a whole tandem when only one copy remains (never the last module). cin modules are protected from all of these.
- **Lateral gene transfer.** `--lgt-rate` acts per co-infected host per day: a donor and recipient strain are chosen, the host may capture a distinct toxin variant as a host antidote, and a donor tandem is transferred into a daughter of the recipient strain (filling a degraded-toxin slot first, otherwise extending or replacing within the repertoire cap). The transferred lineage gets a new `strain_id`, `parentStrainId` and `origin = "lgt"`.
- **Horizontal transmission.** `--horizontal-transmission-rate` moves clones of somatic-tropic strains from infected donors to uninfected hosts in the same cell; transfer probability is scaled by `somatic_tropism` and local host density relative to carrying capacity.
- **Lineages.** Every new lineage records its parent and an origin label (for example `founder`, `mutation`, `ci_loss`, `lgt`, `mutation+ci_loss`, `recruit_antitoxin` or `recruit_toxin`). `lineageEvents` lists parent/child splits and `lineageTree` nests them.

### Host life history

Hosts carry a heritable `baseline_fecundity` in [0, 1]. Founders draw it uniformly; offspring inherit the midparent average, with optional uniform ± noise from `--host-inheritance-noise`. `--host-survival-coupling` links host quality to adult mortality: mortality is multiplied by `1 − coupling × (quality − 0.5)`, clamped to [0.25, 1.75] times baseline, so quality 0.5 is neutral.

After 14 days, baseline daily mortality is 0.25 for males and 0.025 for females. Infection scales daily survival by `β ** baseline_mortality` per carried strain (combined multiplicatively for co-infection), so cumulative adult survival over the expected lifespan is exactly β relative to uninfected insects. `--max-clutches` caps female broods (0 disables the cap), and `--cooldown-jitter` adds ± jitter to the 4-day brood cooldown, clamped to at least one day.

## Presets

Presets supply complete baseline parameter sets. Any option supplied on the command line overrides the preset; omitted options inherit it.

| Preset | Key settings | Intended behaviour |
| --- | --- | --- |
| `caspari-watson` | `s_h=1, rescue=1, F=1, d=1, β=1, max_clutches=0` | Complete-CI baseline; any positive prevalence fixes. |
| `fine-commensal` | `s_h=0.95, rescue=1, F=1, d=0.999, β=0.9, max_clutches=0` | Calibrated Fine Figure 4C scenario; predicted threshold ≈0.106, equilibrium ≈0.99994. |
| `turelli-simulans` | `s_h=0.45, rescue=1, F=0.95, d=0.96, β=1, max_clutches=0` | Turelli's *D. simulans* parameters; predicted threshold ≈0.217, equilibrium ≈0.938. |
| `wild-mutualist` | `s_h=0, F=0.95, d=0.99, β=1, biotin_provisioning=0.6, metabolic_cost=0.03, ovarian_tropism=1, somatic_tropism=0.2, toxin_state=degraded, antitoxin_state=functional, fitness_cv=0.4` | wCfeT-like nutritional mutualist that can spread without CI when condition-dependent provisioning or fluctuating F makes growth positive. |
| `colony-ci` | `s_h=0.95, F=0.95, d=0.99, β=0.95, metabolic_cost=0.02, ovarian_tropism=0.95, somatic_tropism=1, fitness_cv=0.2, ci_loss_rate=0.0001, lgt_rate=0.001, horizontal_transmission_rate=0.02, ci_age_decay_rate=0.01, bottleneck_period=30, bottleneck_survival=0.35` | wCfeJ-like CI strain persisting under colony bottlenecks, somatic transfer and occasional CI loss. |
| `coinfection` | `wild-mutualist`-like primary strain plus a wCfeJ-like secondary strain (`founder_strain_count=2`, secondary `s_h=0.95, F=0.95, d=0.99, β=0.95, ovarian_tropism=0.95, somatic_tropism=1`), `lgt_rate=0.001`, `horizontal_transmission_rate=0.005`, `bottleneck_period=30`, `bottleneck_survival=0.7` | wCfeT-like mutualist and wCfeJ-like CI strain seeded together, with co-infection, LGT and bottlenecks. |
| `wpip-repertoire` | `s_h=0.9, F=0.95, d=0.99, β=1, lock_key_bits=6, toxin_pairs=4, cin_modules=1, module_copies=2, mutation_rate=0.001, cif_recombination_rate=0.002, module_duplication_rate=0.002, module_deletion_rate=0.002, antitoxin_loss_rate=0.001, ci_loss_rate=0.0002, isolation_days=60` | wPip-like amplified cid/cin repertoire diversifying in 60 days of west/east isolation before secondary contact. |
| `ta-origin` (default) | `s_h=0.95, rescue=1, F=1, d=0.999, β=1, max_clutches=3, metabolic_cost=0.05, migration_rate=1, ta_recruit_rate=0.02, ta_origin=both, benefits=0.15 and 0.30, width=18, height=18, carrying_capacity=32, days=1600, repeats=3, display=never` | Paired toxin-first vs antitoxin-first origin study; prints the origin summary table. |

The three legacy Fine/Turelli presets use `max_clutches=0` to preserve their uncapped calibration. All other scenarios use the default cap of 3 broods per female unless `--max-clutches` overrides it.

## CLI parameters

All parameters are validated before a run. Any option not given inherits the preset value; otherwise the listed default applies. Ten options form a parameter grid when comma-separated: `--infected-males`, `--infected-females`, `--ci-kill-rate`, `--ci-rescue-rate`, `--relative-fecundity`, `--maternal-transmission`, `--relative-survival`, `--mutation-rate`, `--binding-affinity` and `--lock-key-bits`. In origin mode `--ta-origin-effect` additionally expands the grid. The run loops over the Cartesian product of those lists; `--repeats` repeats each grid point.

### Run, world, stopping and output options

| Option | Default | Description |
| --- | --- | --- |
| `--preset` | `ta-origin` | Choose one of the presets above. |
| `--days` | preset, else 730 | Maximum simulated days. |
| `--width`, `--height` | preset, else 36 | World size in cells. |
| `--carrying-capacity` | preset, else 64 | Insects per cell (global population cap in `--well-mixed` mode is width × height × capacity). |
| `--repeats` | preset, else 1 | Number of runs per grid point; in the paired origin study, paired seeds per benefit level. |
| `--seed` | none | Seed for reproducible runs. A paired study derives `study_seed + pair_id` per pair (study seed defaults to 1). |
| `--terrain-file` | generated terrain | JSON matrix of `"grass"`, `"water"`, `"mountain"` or map-editor colour names (`ForestGreen`, `DarkTurquoise`, `SaddleBrown`, and lowercase variants). |
| `--infected-males`, `--infected-females` | 0.25 | Initial infected fractions; comma-separated lists form a grid. |
| `--infected-male-count`, `--infected-female-count` | none | Exact initial infected counts, overriding the fractions (for example `1` female and `0` males for a single-founder introduction). |
| `--mating-mode` | random | `random` or `tournament` (3-male host-quality tournament). |
| `--population-control` | random | Carrying-capacity thinning: neutral random culling (`random`) or keep highest baseline quality (`fitness`). |
| `--fixation-threshold` | 0.99 | Prevalence in (0, 1] counted as fixation/near-fixation. |
| `--fixation-window` | 5 | Consecutive days at or above the threshold required to stop. |
| `--post-fixation-days` | 0 | Extra days recorded after fixation/near-fixation; 0 stops immediately. |
| `--trend-csv` | none | Write daily trends to CSV; `{index}` expands per run, otherwise multi-run outputs get an index suffix. |
| `--trend-svg` | none | Write a dependency-free SVG trend graph; same path expansion as `--trend-csv`. |
| `--display` | preset, else auto | `auto` and `always` draw a live grid in a terminal or one final snapshot when redirected; `never` draws no grid. Paired origin studies always use compact output. |
| `--delay` | 0.1 | Seconds between live frames when animating. |
| `--no-color` | off | Disable ANSI colour; environment uses `~`, `.`, `^`. |
| `--output-dir` | `.` | Directory for `experiment_<timestamp>_<index>.json` (and `origin_summary_<timestamp>.json` for origin runs). |
| `--no-save` | off | Do not write experiment JSON. |
| `--no-migration-log` | off | Discard the per-death migration pattern log to save memory. |

### Core infection and life-history options

| Option | Default | Range / values | Description |
| --- | --- | --- | --- |
| `--relative-fecundity` | preset | 0–2 | Fine α / Turelli F for infected females. |
| `--maternal-transmission` (alias `--maternal-transmission-rate`) | preset | 0–1 | Probability d that an infected mother transmits a strain. |
| `--relative-survival` | preset | 0–2 | Fine β cumulative adult survival ratio for infected insects. |
| `--ci-kill-rate` | preset | 0–1 | s_h = 1 − H CI induction strength; incompatible hatch is H. |
| `--ci-rescue-rate` | preset | 0–1 | Rescue probability for compatible infected eggs. |
| `--mutation-rate` | preset, else 0 | 0–1 | Per-trait per-birth mutation probability; 0 keeps traits fixed. |
| `--lock-key-bits` | preset, else 4 | 1–8 | Length of each toxin/antitoxin specificity bit vector. |
| `--toxin-pairs` | 1 | 1–6 | Number of toxin-antitoxin modules per strain. |
| `--binding-affinity` | 1.0 | 0–2 | Scales rescue efficiency; mutable with `--mutation-rate`. |
| `--toxin-state`, `--antitoxin-state` | functional | functional, degraded, absent | Initial state of every module's toxin or antitoxin locus. |
| `--max-clutches` | 3; legacy presets 0 | ≥0 | Maximum broods per female; 0 disables the cap. |
| `--cooldown-jitter` | 0 | ≥0 | Maximum ± days added to the 4-day brood cooldown. |
| `--host-inheritance-noise` | 0.0 | 0–1 | Uniform ± noise around midparent host baseline quality. |
| `--host-survival-coupling` | 0.0 | 0–1 | Strength of host-quality effect on adult survival. |
| `--host-antidote-rate` | 0.0 | 0–1 | Fraction of hosts seeded with a chromosomal antidote matching a founder toxin. |
| `--host-antidote-cost` | 0.0 | 0–1 | Fecundity cost per carried host antidote. |
| `--founder-strain-count` | 1 | ≥1 | Number of distinct founder strains; every initially infected host receives all founder strains. |
| `--migration-rate` | 1.0 | 0–1 | Probability an insect performs its daily movement pass. |
| `--bottleneck-period` | 0 | ≥0 | Days between colony bottlenecks; 0 disables them. |
| `--bottleneck-survival` | 1.0 | 0–1 | Fraction of each cell surviving a bottleneck. |
| `--well-mixed` | off | flag | Global mating pool and carrying capacity with uniform redistribution. |

### Repertoire, density, specificity and context options

| Option | Default | Range / values | Description |
| --- | --- | --- | --- |
| `--module-copies` | 1 | 1–8 | Initial copy number of each cid module. |
| `--cin-modules` | 0 | 0–`--toxin-pairs` | How many modules are monomorphic cin-like tandems. |
| `--cif-recombination-rate` | 0.0 | 0–1 | Per-birth probability of a cid interface crossover creating a chimeric specificity. |
| `--module-duplication-rate` | 0.0 | 0–1 | Per-birth probability of adding a copy to a cid tandem. |
| `--module-deletion-rate` | 0.0 | 0–1 | Per-birth probability of losing a copy or a whole tandem (never the last). |
| `--ci-loss-rate` | 0.0 | 0–1 | Per-birth probability of degrading one functional toxin module. |
| `--antitoxin-loss-rate` | 0.0 | 0–1 | Per-birth probability of losing an antitoxin when its toxin is inert or redundantly rescued. |
| `--orphan-toxin-cost` | 0.5 | 0–1 | Fecundity cost per unit of unrescued active toxin (disabled in `2x1` and for toxin-only founders). |
| `--ci-model` | `ta` | `ta`, `2x1` | `ta` lets a toxin act alone; `2x1` requires cifA and cifB in the male while only cifA rescues. |
| `--wolbachia-density` | 1.0 | 0.05–3.0 | Relative intracellular density scaling CI, fecundity and transmission fidelity. |
| `--host-autophagy` | 1.0 | 0.05–2.0 | Host autophagy activity (1 = reference). |
| `--autophagy-male-effect` | 0.0 | 0–2 | Strength of autophagy's negative effect on male-hub density. |
| `--autophagy-female-effect` | 0.0 | 0–2 | Strength of autophagy's positive effect on female-germline density. |
| `--cifb-autophagy-evasion` | 0.0 | 0–1 | Fraction of male-hub repression removed by a functional CifB-like toxin. |
| `--autophagy-sensitivity` | 1.0 | 0–2 | Strain sensitivity to host autophagy. |
| `--toxin-localization` | 1.0 | 0–1 | Efficiency of toxin nuclear-localisation/secretion signals; fast-mutating. |
| `--toxin-enzymatic-activity` | 1.0 | 0–1 | Toxin enzymatic activity multiplier; slow-mutating. |
| `--developmental-curing-rate` | 0.0 | 0–1 | Probability an infected offspring is cured during development. |
| `--paternal-transmission-rate` | 0.0 | 0–1 | Laboratory-only paternal transmission probability. |
| `--biotin-provisioning` | 0.0 | 0–5 | Condition-dependent provisioning benefit, largest in resource-poor cells. |
| `--metabolic-cost` | 0.0 | 0–5 | Fecundity cost subtracted from infected females. |
| `--ovarian-tropism` | 1.0 | 0–1 | Scales maternal transmission. |
| `--somatic-tropism` | 1.0 | 0–1 | Scales CI induction and horizontal transmission. |
| `--lgt-rate` | 0.0 | 0–1 | Per-host per-day lateral gene transfer and host-antidote capture probability. |
| `--horizontal-transmission-rate` | 0.0 | 0–1 | Per-host per-day host-to-host transfer probability for somatic-tropic strains. |
| `--ci-age-decay-rate` | 0.0 | 0–1 | Per-day post-maturity CI decay (starts after age 14). |
| `--temperature` | 25.0 | any number | Base temperature for context-dependent CI. |
| `--temperature-amplitude` | 0.0 | ≥0 | Seasonal temperature amplitude. |
| `--temperature-period` | 365.0 | >0 | Seasonal temperature period in days. |
| `--ci-temperature-sensitivity` | 0.0 | ≥0 | Fractional CI change per 10 °C deviation from 25 °C. |
| `--fitness-cv` | 0.0 | ≥0 | Coefficient of variation for daily lognormal F fluctuations. |
| `--seasonal-amplitude` | 0.0 | ≥0 | Amplitude of seasonal F modulation. |
| `--seasonal-period` | 365.0 | >0 | Seasonal period in days. |
| `--toxin-environment-effect` | 0.0 | 0–1 | Toxin-first direct environmental effect across the cell amino-acid/analogue ratio. |
| `--antitoxin-environment-benefit` | 0.0 | 0–1 | Antitoxin-first direct environmental benefit where analogues dominate. |
| `--isolation-days` | 0 | 0–100000 | Days the west/east halves are isolated before secondary contact; requires spatial width ≥2 and is incompatible with `--well-mixed`. |

### Origin-study options

| Option | Default | Values | Description |
| --- | --- | --- | --- |
| `--ta-origin` | preset (`both` for `ta-origin`, otherwise `none`) | `none`, `toxin-first`, `antitoxin-first`, `both` | Select a single origin hypothesis or a paired study. `both` runs paired seeds and prints the comparison; `none` disables the origin stage. |
| `--ta-origin-effect` | preset `0.15,0.30` | 0–1, comma-separated | Environmental benefit z. Mapped to `--toxin-environment-effect` for toxin-first and `--antitoxin-environment-benefit` for antitoxin-first. |
| `--ta-recruit-rate` | preset (`0.02` for `ta-origin`) | 0–1 | Per-infected-birth probability that a solo lineage acquires its missing cognate partner. |

## Analytical helpers and functions

### Population-genetics and invasion functions

| Function | Purpose |
| --- | --- |
| `fine_next_generation(prevalence, relative_fecundity, relative_survival, maternal_transmission, paternal_affection)` | Fine (1978) equation (1) next-generation prevalence from α, β, d and w. |
| `turelli_mean_fitness(prevalence, relative_fecundity, maternal_leakage, incompatible_hatch)` | Turelli (1994) mean fitness W(p) from F, μ and H. |
| `turelli_next_generation(prevalence, relative_fecundity, maternal_leakage, incompatible_hatch)` | Turelli's `p' = p F (1 − μ) / W(p)`. |
| `turelli_equilibria(relative_fecundity, maternal_leakage, incompatible_hatch)` | Returns `(p_unstable, p_stable)` for the single-strain model, covering no-CI mutualist spread (Turelli et al. 2022 Eq. 3), positive-F/CI single-root spread (Eq. 2), bistable CI thresholds/equilibria (Eqs. 4–5) and eradication; returns `(None, None)` when no positive equilibrium exists. |
| `turelli_regime(relative_fecundity, maternal_leakage, incompatible_hatch)` | Classifies the parameter set as `eradicated`, `bistable`, `mutualist_spread` or `fixation`. |
| `turelli_establishment_probability(effective_female_count, initial_frequency, relative_fecundity, maternal_leakage, incompatible_hatch, exact_limit=120)` | Finite-N establishment probability from Turelli et al. (2022) Eqs. 6–7. For N ≤ 120, solves the exact Wright-Fisher binomial transition Markov chain; for N > 120, integrates the diffusion scale function; validates N ≥ 1 and frequency in [0, 1]. |
| `rankin_ta_invades(relatedness, cost, benefit, segregation_loss)` | Rankin et al. (2012) inequality `r > c / (a s)`. |
| `rankin_host_resistance_invades(relatedness, benefit, segregation_loss, resistance_cost)` | Rankin et al. (2012) inequality `a s (1 − r) > y_c`. |
| `rankin_antitoxin_first_invades(antitoxin_benefit, antitoxin_cost)` | Antitoxin-first route condition `z > y`. |
| `rankin_rock_paper_scissors_condition(relatedness, ta_cost, benefit, segregation_loss, resistance_cost)` | Cycling condition `a s − y_c > a s r > c`. |

### Simulation and I/O functions

| Function | Purpose |
| --- | --- |
| `generate_terrain(width=36, height=36)` | Generates grass with 6.25% water and a mountain line between opposite edge points. |
| `load_terrain(path, width, height)` | Loads and validates a height×width JSON terrain matrix, accepting terrain names or web editor colour names. |
| `k_tournament_with_replacement(eligible_males, k=3)` | Selects a male by sampling k candidates and keeping the highest host baseline quality (ties broken randomly). |
| `write_experiment_json(experiment, path)` | Writes the experiment JSON header and streams the migration pattern log in chunks. |
| `write_trend_csv(experiment, path)` | Writes daily infection, CI, fecundity, transmission, survival, co-infection, antidote and relatedness series. |
| `write_trend_svg(experiment, path)` | Writes a dependency-free SVG line graph of infection, CI kill, CI rescue, relative F and co-infection. |
| `build_argument_parser()` | Builds the full CLI parser, including generated flags from `NATURE_OPTIONS`. |
| `main(argv=None)` | Resolves presets and lists, validates bounds, builds the sweep grid or paired study, runs experiments, writes outputs and prints origin summaries. |
| `_origin_run_record(experiment, hypothesis, effect, seed, pair_id)` | Converts one origin run into a record (fixed, exact/near, prevalence, recruitment, complete-complex frequency). |
| `_summarize_origin_records(records)` | Aggregates fixed/eradicated/day-limit counts, means, fixation rates with 95% Wilson intervals, paired wins and exact McNemar p-value, and chooses the winner or tie. |
| `_format_origin_summary(summary)` | Formats the terminal origin-study summary table. |
| `_trend_output_path(template, index, total)` | Expands `{index}` or appends an index suffix when multiple runs write trend files. |

### Internal utilities

`_randbit` returns a random bit; `_clamp` bounds a value; `_trait_mutation` applies a ± random mutation; `_reset_strain_ids`, `_next_strain_id` and `_note_strain_id` manage per-experiment lineage IDs; `_environment_temperature` computes seasonal plus cell-microclimate temperature; `_host_antidote_match` and `_bit_match_fraction` compute lock-and-key compatibility; `_series_stats` computes mean, population standard deviation, min, max and final value; `_estimate_oscillation_period` finds the first post-decline autocorrelation peak; `_wilson_interval` computes the 95% Wilson score interval for a fixation rate; `_mcnemar_exact_p` computes the exact two-sided McNemar p-value for paired discordant outcomes; `_binomial` draws exact binomial offspring counts with geometric skipping; `_binomial_distribution` and `_solve_linear_system` support the exact finite-N establishment helper; `_paint_line` rasterizes the mountain line; `_nearest_lists` caches nearest water/land cells; `_camel` converts snake_case option names to JSON keys; `_parse_float_list` and `_parse_int_list` parse comma-separated grids; `_validate_range` checks option bounds; `_iter_migration_json` and `_DiscardArray` support streaming or discarding the migration log; `_enable_ansi_on_windows` enables ANSI output; `_ensure_utf8_stdout` configures UTF-8 console streams.

## Data structures and classes

| Class | Responsibilities |
| --- | --- |
| `_Opt` / `NATURE_OPTIONS` | Declarative table of scenario options: name, default, low/high bounds, choices and help text. `main` uses it to generate CLI flags, validate values, populate `ExperimentParams` and serialize `scenarioParameters`. |
| `CifModule` | One toxin-antitoxin tandem: `toxin`, `antitoxin`, `toxin_state`, `antitoxin_state`, `copies`, `family`; `copy()` clones it and `describe()` returns JSON metadata. |
| `Wolbachia` | One heritable strain. Holds modules, binding affinity, quantitative traits, density/autophagy/toxin efficiency traits, origin phase and lineage IDs. Key methods: `ci_is_active`, `match_lock_and_key`, `module_count`, `total_copies`, `has_functional_toxin`, `has_functional_antitoxin`, `best_self_rescue`, `orphan_toxin_load`, `antitoxin_loss_allowed`, `tissue_density`, `effective_transmission`, `effective_relative_fecundity`, `effective_ci_kill_rate` and `binary_fission` (cloning, mutation, CI loss, repertoire rearrangement and recruitment). Properties expose the primary module and `additional_pairs`. |
| `Insect` | One mosquito. Holds sex, infection list (`_infections`), host antidote list (`_antidotes`), `baseline_fecundity`, position, age, breeding cooldown, clutch count, blood state and last brood size. Methods: `strains`, `host_antidote`, `capture_antidote`, `has_strain`, `introduce_infection`, `can_traverse_cell`, `move_to_cell`, `migrate`, `age_up`, `reproduce` and `_die`. |
| `MapCell` | One world cell: coordinates, terrain type, `nitrogen_in_environment`, `amino_acids_to_analogues_ratio` and its insect list. |
| `World` | Grid of `MapCell`s, terrain matrix, cached nearest-water/land lists, optional isolation barrier (`barrier_x`, `barrier_active`), `populate` and `flatten_insects`. |
| `ExperimentParams` | All strain, host, demography, context, origin and repertoire parameters for one run; applies defaults and validates unknown keyword arguments. |
| `Experiment` | Records parameters, stop state, prevalence series, average trait series, strain metadata, strain/co-infection/antidote/relatedness series, cross-type hatch statistics, event counts, lineage events/tree, repertoire series and origin diagnostics. Methods include `register_strain`, `cross_stats_json`, `strain_cross_stats_json`, `effective_female_population_size`, `lineage_tree_json`, `strain_summary_json`, `trait_summary_json`, `trend_summary_json` and `to_json_dict`. |
| `SimulationEngine` | Executes one experiment. Methods: `_select_mate`, `_trim_cell`, `_fitness_factor`, `_local_relatedness`, `_apply_horizontal_and_lgt`, `_apply_bottleneck`, `_well_mixed_regulate`, `_insect_day` and `run`. |
| `ConsoleDisplay` | Terminal renderer. `begin_experiment` enters the alternate screen and hides the cursor, `draw` renders the infection and environment maps, `end_experiment` prints the durable summary and `close` restores the terminal. |
| `_DiscardArray` | Append sink used by `--no-migration-log`. |

### Engine and display method details

| Method | Purpose |
| --- | --- |
| `SimulationEngine._select_mate(eligible_males)` | Chooses a random eligible male, or a 3-male tournament winner when `--mating-mode tournament`. |
| `SimulationEngine._trim_cell(cell_insects)` | Applies carrying-capacity regulation to one cell: random culling or keep highest baseline quality. |
| `SimulationEngine._fitness_factor(day)` | Draws the shared daily lognormal fitness fluctuation (`--fitness-cv`) and optional seasonal sine multiplier (`--seasonal-amplitude`, `--seasonal-period`). |
| `SimulationEngine._local_relatedness(world)` | Computes the pooled local strain-sharing probability per cell. |
| `SimulationEngine._apply_horizontal_and_lgt(world, day)` | Applies host-to-host horizontal transmission and lateral gene transfer / host-antidote capture. |
| `SimulationEngine._apply_bottleneck(world)` | Thins every cell by `--bottleneck-survival` and counts the event. |
| `SimulationEngine._well_mixed_regulate(world, all_insects)` | Trims the global population to global capacity and redistributes insects uniformly across cells. |
| `SimulationEngine._insect_day(population, world, day)` | Runs one daily pass: migration, reproduction, aging/death, then horizontal/LGT events; uses the global pool in well-mixed mode. |
| `SimulationEngine.run(world, display, delay)` | Founds and seeds the population, runs the daily loop, checks stop conditions, records statistics and returns the final insect list. |
| `Experiment.effective_female_population_size()` | Returns the harmonic mean of positive female census values. |
| `Experiment.lineage_tree_json()` | Nests `strainMetadata` parent links into a root/children tree. |
| `Experiment.strain_summary_json()` | Adds final carriers/frequency and mean/std frequency over time to each strain's metadata. |
| `Experiment.trait_summary_json()` | Summarizes the five average-trait series with mean/std/min/max/final. |
| `Experiment.trend_summary_json()` | Summarizes prevalence and CI kill and estimates oscillation periods. |
| `Experiment.to_json_dict()` | Assembles the JSON header without streaming the migration log. |
| `ConsoleDisplay._cell_rgb(cell)` | Maps a cell's infected/uninfected counts to the red/blue/white/purple colour. |
| `ConsoleDisplay._render_terrain_row(row)` | Renders one environment row with web colours or the no-colour symbols. |
| `ConsoleDisplay._render(world, day, infected, total)` | Renders the combined infection and environment maps plus legend. |
| `ConsoleDisplay.begin_experiment(label)` / `draw(...)` / `end_experiment(...)` / `close()` | Manage the alternate-screen live view, in-place redraws, durable final summary and terminal restoration. |
| `ConsoleDisplay._write`, `_leave_alt_screen`, `_show_cursor` | Low-level stream, alternate-screen and cursor helpers. |

## Origin study: toxin-first vs antitoxin-first

Rankin et al. (2012) resolve the TA “chicken-and-egg” problem by requiring one gene to provide a direct environmental benefit before its partner is recruited. The model implements both routes explicitly with a solo phase, partner recruitment and a paired fixation comparison.

- A **toxin-first** founder carries a functional toxin but no antitoxin. In amino-acid-rich cells the toxin is beneficial; in analogue-rich cells it is harmful. Until recruitment it does not induce CI and is not charged the orphan-toxin self-incompatibility penalty: it is a pre-addiction protein, not yet a CifB CI toxin.
- An **antitoxin-first** founder carries a functional antitoxin but no toxin. It benefits where toxic analogues dominate. Like the toxin-first solo lineage, it has no CI until it recruits a toxigenic partner.
- Both hypotheses use the same baseline metabolic cost, benefit strength `--ta-origin-effect`, transmission, demography and random seeds.
- `--ta-recruit-rate` is the per-infected-birth probability that a solo lineage acquires its missing cognate partner. Recruitment makes the pair self-compatible, switches on normal CI rescue, sets `ta_phase` to `complex` and is recorded as a new lineage with origin `recruit_antitoxin` or `recruit_toxin`. The original gene's direct environmental effect remains after completion.
- `ta_phase` and `ta_origin_hypothesis` are stored in `strainMetadata`; `recruitmentEvents` and `recruitmentDay` are recorded per run. `recruitmentDay` is the first day any solo lineage completed its TA complex.

```mermaid
flowchart LR
    T["Founder: toxin only"] --> T1{"Cell amino-acid / analogue ratio"}
    T1 -->|"Amino-acid rich"| TB["Direct fecundity benefit"]
    T1 -->|"Analogue rich"| TC["Direct fecundity cost"]
    TB --> TR["Survive and spread as solo lineage"]
    TC --> TR
    TR -->|"Rare recruitment at ta_recruit_rate"| C["Complete cognate TA pair"]

    A["Founder: antitoxin only"] --> A1{"Cell amino-acid / analogue ratio"}
    A1 -->|"Analogue rich"| AB["Direct fecundity benefit"]
    A1 -->|"Amino-acid rich"| AC["No direct benefit; baseline cost only"]
    AB --> AR["Survive and spread as solo lineage"]
    AC --> AR
    AR -->|"Rare recruitment at ta_recruit_rate"| C

    C --> CI["Normal CI induction and rescue switch on"]
    CI --> F["Complete TA lineage can spread to fixation"]
```

The default `ta-origin` preset runs a paired study: two benefit strengths (`--ta-origin-effect 0.15,0.30`), three paired seeds (`--repeats 3`) and both hypotheses. Each pair regenerates terrain and initial hosts from the same seed before running toxin-first and antitoxin-first, so the comparison is not confounded by different maps or starting populations.

```mermaid
sequenceDiagram
    participant CLI as CLI study driver
    participant Pair as Paired trial i
    participant T as Toxin-first run
    participant A as Antitoxin-first run
    participant S as Summary
    CLI->>Pair: Seed + benefit strength
    Pair->>Pair: Generate terrain under pair seed
    Pair->>T: Reset same seed + shared terrain
    T-->>Pair: Fixation record, prevalence, recruitment
    Pair->>A: Reset same seed + shared terrain
    A-->>Pair: Fixation record, prevalence, recruitment
    Pair->>S: Append paired outcome
    CLI->>S: Summarize fixed counts and paired wins
```

`--ta-origin` also accepts `toxin-first`, `antitoxin-first` or `none` for single-run studies; `none` preserves all legacy presets. The final report prints fixed runs, exact vs near fixation, recruitment counts, mean fixation day, mean final prevalence, mean complete-complex frequency and paired wins/losses. The underlying summary data and `origin_summary_<timestamp>.json` additionally include fixation rates with 95% Wilson intervals and the exact two-sided McNemar p-value for paired discordant outcomes.

### Default paired study outcome

On the default 12-run study (`--seed` base 1, benefits 0.15 and 0.30, three paired seeds, 1600-day horizon, β = 1, d = 0.999, migration 1.0, recruitment 0.02, 18×18 world), the result is a tie:

| Origin | Runs | Fixed | Exact | Near | Recruited | Mean day | Mean final prevalence | Mean complete frequency |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Toxin-first | 6 | 5 | 0 | 5 | 6 | 841.2 | 0.828 | 0.822 |
| Antitoxin-first | 6 | 5 | 0 | 5 | 6 | 1088.0 | 0.829 | 0.728 |

Paired outcomes: toxin-first only 1, antitoxin-first only 1, both 4, neither 0; more frequent fixation: **tie**. A shorter 800-day horizon heavily censors runs that are still climbing toward fixation, which is why the preset uses 1600 days.

### Broad parameter sweep

[`ta_origin_sweep.py`](./ta_origin_sweep.py) runs the paired comparison over a parameter grid in parallel worker processes. It uses only the standard library, invokes `simbiosis.py` through its public CLI and writes one CSV row per sweep job; each job passes `--repeats` equal to `REPEATS_PER_JOB` (3 by default) to `simbiosis.py`, and the CLI log reports both job and simulation counts.

The default broad sweep uses 216 parameter combinations: benefit `z ∈ {0.05, 0.15, 0.30, 0.45}`, cost `c ∈ {0, 0.05, 0.10}`, recruitment `{0.005, 0.02, 0.05}`, migration `{0.15, 0.50, 1.0}` and initial prevalence `{0.05, 0.25}`, with two paired seeds, three repeats per job and a 1600-day maximum (864 sweep jobs, 2592 simulations total). A paired seed means both hypotheses receive the identical seed, terrain, resource map, initial population and non-origin parameters.

| Origin | Fixed / 432 | Fixation rate (95% Wilson CI) | Eradicated | Mean final prevalence |
| --- | ---: | ---: | ---: | ---: |
| Toxin-first | 77 | 17.8% (14.5–21.7%) | 132 | 0.443 |
| Antitoxin-first | 97 | 22.5% (18.8–26.6%) | 85 | 0.574 |

Paired outcomes across the 432 seeds: toxin-first only **27**, antitoxin-first only **47**, both fixed **50**, neither fixed **308**; exact McNemar p = **0.027**. At the same 216 combinations with an 800-day limit, fixation is only 3.7% vs 7.6% and 392 pairs fix neither, so a short horizon is heavily censored.

Key patterns:

- **Initial prevalence:** at `p0=0.05` antitoxin-first fixes much more often (13.0% vs 5.6% for toxin-first); at `p0=0.25` they are close (31.9% vs 30.1%). Antitoxin-first's advantage is concentrated in rare-introduction / emergence-from-rare conditions.
- **Recruitment supply:** fixation rises with `--ta-recruit-rate` for both (at 0.005: 9.0% toxin / 11.1% antitoxin; at 0.02: 19.4% / 24.3%; at 0.05: 25.0% / 31.9%). Without enough recruitment events, neither pathway reliably reaches a CI-capable complex.
- **Dispersal:** fixation is almost absent at migration 0.15 (0% toxin, 2.8% antitoxin), intermediate at 0.5 (13.9% / 16.7%) and highest at 1.0 (39.6% / 47.9%). In this host-level model low migration keeps infections trapped in subpopulations below the local CI/establishment threshold; it does not reproduce Rankin's within-cell local-retention benefit.
- **Cost and benefit:** raising cost from 0 to 0.10 reduces both (toxin 20.1% → 15.3%, antitoxin 24.3% → 20.1%). Raising `z` from 0.05 to 0.45 helps antitoxin-first (19.4% → 27.8%) more clearly than toxin-first (16.7% → 17.6%), consistent with the toxin's symmetric benefit/harm and the antitoxin's one-sided environmental advantage.
- **Feasible regime:** when initial prevalence is 0.25 and dispersal is 1.0, both pathways fix at similar rates (toxin 47/72, antitoxin 47/72). The broad difference is therefore not “antitoxin always wins”; it is that antitoxin-first is more robust when the infection starts rare.

A focused rare-introduction sweep (`p0 ∈ {0.01, 0.02, 0.05, 0.10}`, migration 1.0, recruitment 0.02/0.05, benefit 0.15/0.30/0.45, cost 0/0.05, three paired seeds, 1600 days, 288 simulations) gives toxin-first 36/144 = 25.0% vs antitoxin-first 46/144 = 31.9%; paired toxin-only 15, antitoxin-only 25, both 21, neither 83 (McNemar p = 0.15). The direction is the same but modest and not decisive at this sample size.

**Interpretation for CITA emergence:** the sweep does not support a strong intrinsic toxin-first advantage. It supports a modest robustness advantage for antitoxin-first under rare introductions and weak-or-moderate selection, while both routes can succeed when recruitment is frequent enough and the population is sufficiently mixed. These are model-conditioned probabilities, not estimates of the actual historical probability, and the host-level spatial dynamics remain a simplification of Rankin et al.'s within-cell model.

#### Sweep driver options and output

`ta_origin_sweep.py` accepts:

| Option | Default | Description |
| --- | --- | --- |
| `--workers` | min(16, CPU count) | Number of worker processes. |
| `--seeds` (alias `--repeats`) | 2 | Number of paired trials (distinct seeds) run for every parameter combination. |
| `--days` | 1600 | Maximum days per simulation. |
| `--benefits` | `0.05,0.15,0.30,0.45` | Comma-separated benefit values. |
| `--costs` | `0,0.05,0.10` | Comma-separated cost values. |
| `--recruits` | `0.005,0.02,0.05` | Comma-separated recruitment rates. |
| `--migrations` | `0.15,0.5,1.0` | Comma-separated migration rates. |
| `--prevalences` | `0.05,0.25` | Comma-separated initial prevalence values. |
| `--output` | `ta_origin_sweep_results.csv` | CSV output path. |
| `--summary` | `<output stem>_summary.md` | Separate Markdown summary output path. |
| `--limit` | 0 (disabled) | Internal debug limit on the number of jobs. |

Every parameter combination is run `--seeds` times (alias `--repeats`), and both origins in each paired trial receive the same seed. The seed is deterministic for each parameter combination and replicate index (`1000 + combo_id × 10 + seed_index`), so rerunning with the same driver options and `simbiosis.py` reproduces the same data.

```powershell
# Default 864-job sweep (2592 simulations with 3 repeats per job); writes ta_origin_sweep_results.csv and ta_origin_sweep_results_summary.md
python ta_origin_sweep.py

# Choose parallelism, output location and three paired trials per combination
python ta_origin_sweep.py --workers 16 --repeats 3 --output results/ta_origin_sweep.csv

# Focused rare-introduction sweep
python ta_origin_sweep.py --benefits 0.15,0.30,0.45 --costs 0,0.05 --recruits 0.02,0.05 --migrations 1.0 --prevalences 0.01,0.02,0.05,0.10 --seeds 3 --days 1600 --output results/rare_sweep.csv
```

CSV columns: `combo_id`, `hypothesis`, `seed`, `seed_index`, `benefit`, `cost`, `recruit_rate`, `migration`, `p0`, `rc`, `stop_reason`, `sim_day`, `final_prevalence`, `fixed`, `exact_fixation`, `near_fixation`, `recruited`, `mean_fixation_day`, `mean_final_prevalence`, `complete_final_frequency`, `seconds`, `error`.

`summarize_sweep_rows`, `format_sweep_summary` and `write_sweep_summary` build the separate Markdown summary. It includes:

- **Overall results** per origin: runs, fixed, fixation rate with a 95% Wilson interval, exact/near fixation, eradication, day-limit stops, recruitment, mean fixation day, mean final prevalence and mean complete-complex frequency.
- **Paired outcomes:** toxin-first only, antitoxin-first only, both fixed, neither fixed and the exact two-sided McNemar p-value.
- **Per-parameter breakdowns** of the same counts, rates, paired outcomes and p-values for each benefit, cost, recruitment rate, migration rate and initial prevalence value.
- **Per-combination results:** one row per parameter combination with both origins' fixed/runs, paired outcome counts and the more frequent fixer.
- Error counts and the number of combinations in which toxin-first, antitoxin-first or both origins fixed at least once.

#### Interpreting the McNemar p-value

The McNemar p-value tests whether toxin-first and antitoxin-first differ in how often they reach fixation when paired on the same parameter combination and seed. Each paired trial falls into one of four outcomes:

| Toxin-first | Antitoxin-first | Outcome counted |
| --- | --- | --- |
| Fixed | Fixed | Concordant — ignored |
| Not fixed | Not fixed | Concordant — ignored |
| Fixed | Not fixed | Discordant, `b` (toxin-first only) |
| Not fixed | Fixed | Discordant, `c` (antitoxin-first only) |

Only discordant pairs carry information about the difference between origins. Under the null hypothesis that both origins have the same fixation probability, a discordant pair should favor either direction with probability 0.5, so `b` follows `Binomial(b + c, 0.5)`. `_mcnemar_exact_p` computes the exact two-sided p-value by summing the probabilities of all splits at least as extreme as the observed `b`/`c` split; when `b + c = 0` there is no evidence of a difference and it returns `1.0`.

For example, the broad sweep's paired outcomes `b = 27` and `c = 47` give an exact two-sided p-value of 0.0265: under the null hypothesis of no origin difference, a 27–47 or more extreme split would occur only about 2.65% of the time. Combined with the direction of the counts (`c > b`), this is evidence that antitoxin-first had a higher paired fixation rate. A p-value near 1 is consistent with no difference. The p-value measures evidence against the null hypothesis, not the size of the effect, and the per-parameter breakdown p-values are not corrected for multiple comparisons.

## JSON and trend output

Each run writes `experiment_<timestamp>_<index>.json` (unless `--no-save`) containing:

- **Configuration:** `preset`, `scenarioParameters` (all resolved scalar and grid options in camelCase), `infectedMalesAtStart`, `infectedFemalesAtStart`, core ratio fields (`ciKillRate`, `ciRescueRate`, `relativeFecundity`, `maternalTransmissionRate`, `maternalLeakage`, `relativeSurvival`, `incompatibleHatchRate`), and Turelli analytical predictions (`predictedThreshold`, `predictedEquilibrium`).
- **Run outcome:** `simulationLength`, `stopReason`, `fixationReachedDay`, `finalPopulationSize`, `strainSummary` (with final carriers and frequency per strain), `taOrigin`, `taOriginEffect`, `recruitmentEvents`, `recruitmentDay`, `secondaryContactDay`.
- **Time series:** `infectionRatio`, `maleInfectionRatio`, `femaleInfectionRatio`, `reproductiveSuccessOverTime`, `averageRelativeFecundityOverTime`, `averageMaternalTransmissionOverTime`, `averageCiKillRateOverTime`, `averageCiRescueRateOverTime`, `averageRelativeSurvivalOverTime`, `strainFrequencyOverTime`, `coinfectionFrequencyOverTime`, `hostAntidoteFrequencyOverTime`, `localRelatednessOverTime` and `repertoireOverTime` (mean modules per strain, mean copies per strain, distinct toxin/antitoxin variants, mean density).
- **Diagnostics:** `strainMetadata` (including `strainId`, `parentStrainId`, `origin`, primary `toxin`/`antitoxin`, `additionalToxinPairs`, `toxinPairs`, full per-module `modules`, `totalCopies`, `taPhase`, `taOriginHypothesis`, `bindingAffinity`, states, density, autophagy sensitivity, toxin localisation/activity and all quantitative traits), `localRelatedness` (mean), `effectiveFemalePopulationSize` (harmonic mean adult female census), event counters (`ciLossEvents`, `lgtEvents`, `horizontalTransferEvents`, `bottleneckEvents`, `repertoireEvents`), `lineageEvents`, `lineageTree`, `strainSummary`, `traitSummary`, `trendSummary`, `crossTypeStats`, `strainCrossTypeStats` and streamed `migrationPatterns`.
- **Trend summary:** `trendSummary` reports days recorded, prevalence mean/std/min/max/final, CI-kill mean/std/final and autocorrelation-based oscillation-period estimates for prevalence and CI kill.

`--trend-csv` writes `day` plus `infection_ratio`, `average_ci_kill_rate`, `average_ci_rescue_rate`, `average_relative_fecundity`, `average_maternal_transmission`, `average_relative_survival`, `coinfection_frequency`, `host_antidote_frequency` and `local_relatedness` for every recorded day. `--trend-svg` writes a dependency-free standard-library SVG line graph of infection, CI kill, CI rescue, relative F and co-infection.

JSON `*Ratio` and `*Rate` fields are raw 0–1 fractions; the terminal prints percentages. `migrationPatterns` records one `(initial x, initial y, final x, final y)` entry per recorded death and is streamed to keep large logs memory-efficient.

## Notes on model scope

- The interspecific clade-selection SIS equations of Turelli et al. (2022) Eqs. 8–10 operate between host species, whereas [`simbiosis.py`](./simbiosis.py) simulates individuals within one population. The individual-level engine implements the two mechanisms that drive that model — higher within-host equilibrium frequency under CI and persistence when F fluctuates via `--fitness-cv` — and `turelli_equilibria`, `turelli_regime` and `turelli_establishment_probability` provide the single-strain analytical counterparts.
- Mutation is off by default (`--mutation-rate 0`) so fixed-trait runs can be compared directly with the analytical recursions. All repertoire, density, host-antidote and context options are neutral at their defaults, so the calibrated Fine/Turelli presets keep their calibrated dynamics (`--preset fine-commensal --seed 1` reaches near-fixation on day 201).
- `--mating-mode random` and `--population-control random` are the neutral Fine/Turelli-compatible defaults; `tournament` and `fitness` are explicit alternatives.
- Not modelled: scheduled infected-male releases for the Incompatible Insect Technique and human/vector (dengue) transmission compartments.

The implementation, equations and paper/note references are documented in the module docstring and comments of [`simbiosis.py`](./simbiosis.py).

## Next Steps

1. Convert existing JavaScript-based web platform to a CLI Python script, as the JavaScript version is having serious performance issues on the web. A matrix of colored ■ characters should be displayed and updated in the command line to represent the simulation space. *(Implemented in [`simbiosis.py`](./simbiosis.py).)*

2. Determine why the simulation is not consistently reaching fixation — while the toxin-antidote system should make infection advantageous (and eventually necessary) for successful host reproduction, and despite the fact that Simbiosis seems to model this system accurately, the infection typically does not take hold and become universal in the population, regardless of how the parameters are tuned. *(Resolved in [`simbiosis.py`](./simbiosis.py): the CI cross-type table, maternal transmission, survival, fecundity, population control and paper-derived presets now match Fine 1978 / Turelli 1994; the default `fine-commensal` preset reaches near-fixation.)*

3. Read the papers in `background/papers/` and update the simulation to accurately reflect their findings. *(Implemented in [`simbiosis.py`](./simbiosis.py): Turelli et al. 2022 multi-strain/condition-dependent dynamics, CI loss/LGT, fluctuating F and finite-N helpers; Driscoll et al. 2020 wCfeT/wCfeJ co-infection, BOOM mutualism, host antidotes, tissue tropism and horizontal transfer; Rankin et al. 2012 host resistance and relatedness diagnostics. The interspecific clade-selection SIS equations are noted in the README rather than mixed into the individual-level grid.)*

4. Implement the toxin-first and antitoxin-first hypotheses described in “The coevolution of toxin and antitoxin genes drives the dynamics of bacterial addiction complexes and intragenomic conflict” by Rankin *et al.*, then run a series of simulations allowing for both with a range of different parameters to determine which hypothesis is the more likely of the two (i.e., which origin more reliably causes the parasite to reach fixation in a population). *(Implemented in [`simbiosis.py`](./simbiosis.py): solo-origin phases, partner recruitment, paired seeded studies, `--ta-origin`, `--ta-origin-effect`, `--ta-recruit-rate` and the default `ta-origin` preset. The 864-run broad sweep found antitoxin-first fixed in 97/432 runs vs 77/432 for toxin-first, with paired wins 47–27 (McNemar p = 0.027), driven mainly by rare introductions; the default 12-run 1600-day study is a 5–5 tie. See “Broad parameter sweep” above for the full breakdown and caveats.)*

5. Update `ta_origin_sweep.py` to run each combination of parameters multiple times. *(Implemented in [`ta_origin_sweep.py`](./ta_origin_sweep.py): each parameter combination runs over multiple paired trials via `--seeds` (alias `--repeats`), and every sweep job passes `REPEATS_PER_JOB = 3` repeats to `simbiosis.py`; CLI logging reports both job and simulation counts.)*

6. Update `ta_origin_sweep.py` to summarize meaningful results in a separate output file for easy interpretation. *(Implemented in [`ta_origin_sweep.py`](./ta_origin_sweep.py): `summarize_sweep_rows`, `format_sweep_summary` and `write_sweep_summary` write `<output stem>_summary.md` by default (override with `--summary`) containing per-origin fixation rates with 95% Wilson intervals, paired outcomes, exact McNemar p-values, per-parameter breakdowns, per-combination results and error/combination highlights.)*