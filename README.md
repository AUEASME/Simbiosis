# Simbiosis

The bacteria *Wolbachia* is the most common reproductive parasite on Earth, a position it claimed through a very simple toxin-antidote system. Through the production of a lethal toxin in an infected male's testes and a matching antidote in an infected female's eggs, infection becomes advantageous and eventually necessary for successful reproduction. Described is a simple online simulation for modeling the emergence and spread of infectious agents like *Wolbachia* in mosquito populations, which is helping to elucidate how such a "chicken vs. egg" system evolved in the first place.

This work builds off “Modeling emergence of Wolbachia toxin-antidote protein functions with an evolutionary algorithm” by Beckmann *et al.*, published in 2023.

## Python CLI

[`simbiosis.py`](./simbiosis.py) is a standard-library-only Python 3 agent-based simulation of *Wolbachia* in a mosquito population. The calibrated single-run presets use the grid world (36×36 cells, 64 insects per cell by default), daily life cycle and JSON output, while implementing the cytoplasmic-incompatibility dynamics described by Fine (1978) and Turelli (1994). The simulation renders to the terminal as a matrix of coloured `■` characters that updates in place each day. The live view uses the terminal's alternate screen buffer, so redraws do not accumulate in scrollback; when output is redirected it prints a single final snapshot instead. Red cells are uninfected, blue cells are infected, and white cells are empty (mixed cells are purple), matching the web canvas.

A bare `python simbiosis.py` now runs the paired toxin-first/antitoxin-first study described below (18×18 cells, 32 insects per cell, 12 runs); use `--preset fine-commensal` for the calibrated single-run scenario.

The environment map is shown beside the infection map in the same terminal output. If no terrain map is supplied, [`simbiosis.py`](./simbiosis.py) generates one on startup using the same rules as the web map editor: every cell is grass, each cell has a 6.25% chance of becoming water, and a mountain line is drawn between random points on opposite edges. With colors enabled, environment cells use the web colours (cyan = water, green = grass, brown = mountain); with `--no-color`, they use `~`, `.` and `^` respectively. A map can also be loaded from a JSON matrix with `--terrain-file`.

```mermaid
flowchart TD
    A[Create terrain, resource cells and insect population] --> B{Record prevalence and check stop condition}
    B -->|Fixation window met| Z[Write JSON and stop]
    B -->|Population extinct| Z
    B -->|Continue| C[Each insect migrates according to migration rate]
    C --> D[Mature females on water choose a mate and reproduce]
    D --> E[Eggs inherit maternal Wolbachia; CI rescue is checked per toxin module]
    E --> F[Offspring may mutate, lose CI or recruit a TA partner]
    F --> G[Insects age; baseline mortality and infection survival apply]
    G --> H[Trim each cell or the well-mixed population to carrying capacity]
    H --> B
```

### Model parameters and presets

The infection model uses Fine/Turelli parameter names directly:

- `--relative-fecundity` — Turelli's `F` / Fine's `α`: egg-count multiplier for infected females; uninfected females have `F = 1`.
- `--maternal-transmission` — Fine's `d` / Turelli's `1 - μ`: probability an egg from an infected mother inherits *Wolbachia*.
- `--ci-kill-rate` — Fine's `w` / Turelli's `s_h`: hatch reduction in an incompatible cross, whose hatch rate is `H = 1 - s_h`.
- `--ci-rescue-rate` — rescue probability for compatible infected eggs; clonal infected pairs have `H_ii = 1`.
- `--relative-survival` — Fine's `β`: cumulative adult survival of infected relative to uninfected insects.

Eight paper-derived presets are included:

| Preset | Parameters | Predicted / intended outcome |
| --- | --- | --- |
| `caspari-watson` (complete-CI baseline preset) | `F=1, d=1, H=0, β=1` | Fixation from any positive prevalence |
| `fine-commensal` (calibrated single-run baseline) | `F=1, d=0.999, H=0.05, β=0.9` | Threshold ≈0.106, equilibrium ≈0.99994 |
| `turelli-simulans` | `F=0.95, μ=0.04 (d=0.96), H=0.55, β=1` | Threshold ≈0.217, equilibrium ≈0.938 |
| `wild-mutualist` | wCfeT-like BOOM biotin provisioning, `H=1`, `F=0.95`, `d=0.99`, `F(1−μ)>1` on average, CV 0.4 | Spread without CI (Turelli et al. 2022; Driscoll et al. 2020) |
| `colony-ci` | wCfeJ-like `s_h=0.95`, `d=0.99`, ovarian tropism 0.95, somatic tropism 1, horizontal transfer and periodic bottlenecks | CI-like strain persists in a bottlenecked colony |
| `coinfection` | wCfeT-like mutualist + wCfeJ-like CI strain seeded together, occasional LGT/horizontal transfer and bottlenecks | Stable co-infection scenario |
| `wpip-repertoire` | wPip-like amplified cid repertoire (3 cid + 1 cin tandems), recombination/amplification/deletion, 60-day isolation then secondary contact | Repertoire diversification (2024 microevolution) |
| `ta-origin` (default) | paired toxin-first vs antitoxin-first study, `F=1, d=0.999, β=1, s_h=0.95`, cost 0.05, recruitment 0.02, two benefit strengths × three seeds | Reports which origin fixed more often |

The three legacy Fine/Turelli presets (`caspari-watson`, `fine-commensal`, `turelli-simulans`) set `max_clutches=0` (uncapped) to preserve their original calibration. New scenarios use the `background/notes/2026_03_31.md` default cap of 3 broods per female; override with `--max-clutches 0` to disable or another positive value.

### Real-world extensions (Next Step 3)

The single-strain Fine/Turelli core is extended using the papers in `background/papers/`:

- **Multi-strain co-infection.** A host carries a list of *Wolbachia* strains. Each strain is transmitted independently with probability `d_i × ovarian_tropism_i`, so eggs can inherit zero, one or several strains. A male expresses every functional toxin he carries; an egg rescues each toxin through a matching strain antitoxin or a host chromosomal antidote, and unmatched male toxins combine multiplicatively. This generalizes Turelli's (1994) `H_ij` compatibility table and represents the wCfeT/wCfeJ system of Driscoll et al. (2020).
- **Host antidotes / resistance.** A haploid host locus (`--host-antidote-rate`, `--host-antidote-cost`) can carry a four-bit CI antidote matching a strain's toxin, modelling the *Ctenocephalides felis* CinA/CidA-like antidote genes captured laterally from *Wolbachia* (Driscoll et al. 2020) and the chromosomal resistance / rock-paper-scissors cycling of Rankin et al. (2012).
- **CI locus architecture, loss and lateral transfer.** Strains track `functional`, `degraded` or `absent` toxin/antitoxin states. `--ci-loss-rate` degrades the toxin (creating a non-CI descendant that may still rescue; Turelli et al. 2022), while `--lgt-rate` moves toxin-antitoxin modules between co-infecting strains, allows CI reacquisition, and lets hosts capture a functional toxin as a chromosomal antidote (Driscoll et al. 2020 mobile-element model).
- **Condition-dependent mutualism and fluctuating fitness.** `--biotin-provisioning` and `--metabolic-cost` make effective infected-female fecundity depend on local cell resources (wCfeT's BOOM biotin operon; Driscoll et al. 2020). `--fitness-cv` (Turelli et al. 2022 use CV ≈0.4) and `--seasonal-amplitude`/`--seasonal-period` add fluctuating selection. A non-CI strain with `F(1−μ)>1` spreads without CI (Turelli et al. 2022 Eq. 3).
- **Tissue tropism, horizontal transmission and context-dependent CI.** `--ovarian-tropism` scales vertical transmission and `--somatic-tropism` scales CI and horizontal transfer (ovarian wCfeT vs somatic wCfeJ; Driscoll et al. 2020). `--horizontal-transmission-rate` moves somatic strains between co-located hosts. `--ci-age-decay-rate`, `--temperature`/`--temperature-amplitude`/`--temperature-period` and `--ci-temperature-sensitivity` modulate CI strength (Turelli et al. 2022).
- **Demography and spatial structure.** `--migration-rate`, `--founder-strain-count`, `--infected-male-count`/`--infected-female-count` (e.g. a single infected female introduction), `--bottleneck-period`/`--bottleneck-survival` (colony bottlenecks) and `--well-mixed` (single-deme finite-N comparison). Local relatedness `r` (the Rankin et al. 2012 spatial-structure diagnostic) and a harmonic-mean effective female population size are reported.
- **Analytical helpers.** `turelli_equilibria` handles all Turelli et al. (2022) single-strain regimes: no-CI mutualist spread (Eq. 3), positive-`F`/CI single-positive-root spread (Eq. 2), bistable CI thresholds/equilibria (Eqs. 4-5) and eradication; `turelli_regime` returns `eradicated`, `bistable`, `mutualist_spread` or `fixation`. `turelli_establishment_probability(N, p0, F, μ, H)` solves the finite-N Wright-Fisher transition matrix of Turelli et al. (2022) Eqs. 6-7 exactly (and uses a diffusion approximation for `N > 120`). `rankin_*` helpers encode the relatedness and host-resistance inequalities of Rankin et al. (2012).

**Clade selection note.** Turelli et al. (2022) Eqs. 8-10 describe an interspecific SIS model for CI prevalence across host species (states I-hat, I0-hat and U-hat). That analysis operates between host species, whereas [`simbiosis.py`](./simbiosis.py) simulates individuals within one population, so the SIS quantities are documented here rather than mixed into the grid model. The individual-level engine already implements the two mechanisms that drive that model: higher within-host equilibrium frequency under CI and persistence when `F` fluctuates (via `--fitness-cv`).

### Notes follow-up: fixation curves, binding complexity, lineage and life history

The still-relevant proposals from `background/notes/` are implemented in [`simbiosis.py`](./simbiosis.py):

- **Fixation curves and post-fixation dynamics.** `--post-fixation-days N` continues recording for N days after fixation/near-fixation is detected, allowing `--ci-loss-rate` and mutation to show post-fixation CI collapse or cycling (background/notes/2024-08-08.md; handwritten 2026-08-04 task). `--trend-csv PATH` and `--trend-svg PATH` export dependency-free trend files (use `{index}` for multi-experiment grids; otherwise an index suffix is added). `trendSummary` in the JSON reports prevalence mean/std/min/max/final, CI-kill mean/std/final and simple autocorrelation oscillation-period estimates. `fixationReachedDay` records when the threshold was first met.
- **Binding complexity and multiple toxin pairs.** `--lock-key-bits` (default 4, 1–8) controls the length of each lock-and-key specificity vector. `--toxin-pairs` (default 1, 1–6) gives each strain multiple toxin-antitoxin modules (the note that *Wolbachia* can carry five or six pairs; Beckmann et al. 2023). Every module follows Turelli's (1994) compatibility score, and unmatched modules combine multiplicatively. `--binding-affinity` (default 1.0, 0–2) multiplies rescue efficiency and mutates with `--mutation-rate`, providing the mutable binding-quality parameter requested in background/notes/2024-08-08.md. `--mutation-rate`, `--binding-affinity` and `--lock-key-bits` all accept comma-separated lists for fixation-curve sweeps.
- **Lineage and mutation statistics.** `strainMetadata` now includes `origin` (`founder`, `mutation`, `ci_loss`, `mutation+ci_loss`, `lgt`), `additionalToxinPairs`, `toxinPairs` and `bindingAffinity`; `lineageEvents` records parent/child lineage splits. `lineageTree` nests the parent links (background/notes/2026_01_20.md), `strainSummary` reports per-strain final carriers/frequency and mean/std frequency over time, and `traitSummary` reports mean/std/min/max/final for average trait series.
- **Life history and host realism.** `--max-clutches` (default 3 for new scenarios; legacy Fine/Turelli presets override to 0 = uncapped), `--cooldown-jitter`, `--host-inheritance-noise` (offspring quality around the midparent value) and `--host-survival-coupling` (host quality affects adult survival) implement the background/notes/2026_03_31.md proposals. All default to behavior-preserving values except the new-scenario clutch cap described above.
- **Cleanup and conventions.** Unused legacy fields (`Insect.mate`, `MapCell.gravity`) were removed. Mosquito movement is a sequence of water/land-seeking, density-equalizing and random neighbor steps; `--migration-rate` is the probability an insect performs its normal daily movement pass, acting as a customizable dispersal/diffusion control. JSON `*Ratio` and `*Rate` fields are raw 0–1 fractions (the terminal prints percentages), and `--repeats` repeats each unique grid point.

Mutation is off by default (`--mutation-rate 0`) so fixed-trait runs can be compared directly with the analytical recursions. `--mating-mode random` and `--population-control random` are the neutral Fine/Turelli-compatible defaults; `tournament` and `fitness` are available as explicit alternatives. Fixation is detected when prevalence stays at or above `--fixation-threshold` (default 0.99) for `--fixation-window` consecutive days (default 5); exact 100% is reported as `fixation`, while the high equilibria predicted under imperfect transmission are reported as `near_fixation`.

### Paper-note follow-up: CITA repertoires, density and CI architecture

The paper summaries in `background/papers/notes/` motivated a more complete model of the toxin-antidote (CITA) system. Every option below is neutral at its default, so the calibrated Fine/Turelli presets and their tests are unchanged (`--preset fine-commensal --seed 1` still reaches near-fixation on day 201).

**Phase 1 — repertoire architecture.** A strain's CI system is a list of toxin-antitoxin *tandems* (`CifModule`) with independent locus states, a copy number and a family, instead of one flat pair. The 2024 study "Intra-lineage microevolution of Wolbachia leads to the emergence of new cytoplasmic incompatibility patterns" found cid variants always sit in tandems, are amplified and polymorphic (cin is monomorphic), and evolve by recombination and loss; the 2023 nanopore and 2022 structural/genomic papers add copy-number variation, chimeric interfaces and lock-and-key compatibility types.

- `--toxin-pairs` sets the repertoire size, `--cin-modules` how many of those are monomorphic cin-like tandems, and `--module-copies` the initial amplification of cid tandems. Extra copies raise toxin dosage with saturating returns (`1 − (1 − s_h)^copies`); antitoxin copy number does not change rescue, matching the paper's lack of correlation with hatch rate.
- `--cif-recombination-rate` crosses the toxin *or* antitoxin interface of two cid tandems, producing a chimeric specificity (a new rescue interface or a new toxin); `--module-duplication-rate` amplifies a tandem, `--module-deletion-rate` removes a copy or a whole tandem (never the last), and mutating one copy of an amplified tandem splits off a diverging variant.
- `--isolation-days N` splits the world into west/east halves that cannot exchange insects for N days, then allows secondary contact — the paper's two-step route to new compatibility types.
- `--lgt-rate` now moves whole tandems between co-infecting strains (re-acquiring CI into a degraded slot first), and hosts capture distinct toxin variants into an antidote *repertoire* (up to 4; the cat flea carries two; Driscoll et al. 2020), each costing `--host-antidote-cost`.
- New JSON: per-module `modules` in `strainMetadata`, `repertoireEvents`, `repertoireOverTime` (mean modules/copies per strain, distinct toxin/antitoxin variants, mean density) and `secondaryContactDay`.

**Phase 2 — conditional loss.** `--ci-loss-rate` now degrades one toxin at a time and the strain stops inducing CI only when its last toxin is gone. `--antitoxin-loss-rate` degrades an antitoxin only when its toxin is already inert or another antitoxin in the repertoire still matches it completely (toxins degrade first; the observed cidA loss was tolerated because the repertoire still rescued the strain's own cidB). An active toxin with no matching own antitoxin is an *orphan*: it costs `--orphan-toxin-cost` of fecundity per unit of unrescued toxin (self-incompatibility/host toxicity; 2024 Discussion, Turelli 1994).

**Phase 3 — intracellular density and cell types.** `--wolbachia-density` (mutable) scales CI strength, the fecundity effect (`F = 1 + (F₀ − 1)·density`, Turelli 1994) and transmission fidelity (leakage `μ/density`). The 2021 autophagy/CifB study is represented by `--host-autophagy`, `--autophagy-male-effect` (autophagy lowers density in the male hub), `--cifb-autophagy-evasion` (a functional toxin counteracts it), `--autophagy-female-effect` (autophagy raises density in the female germline) and the strain trait `--autophagy-sensitivity` (wMelCS-like strains ≈ 0).

**Phase 4 — CI architecture and life cycle.** `--ci-model 2x1` requires both cifA and cifB in the male for sterility while only cifA rescues (the 2×1 model of Beckmann et al. 2023 and the 2022 molecular-model review); the default `ta` lets a toxin act alone. `--toxin-localization` and `--toxin-enzymatic-activity` scale CI and mutate at different speeds (signals fast, enzymatic activity slow; Beckmann et al. 2023). `--developmental-curing-rate` cures infected offspring during development and `--paternal-transmission-rate` enables the laboratory-only paternal route (Turelli 1994). `--toxin-environment-effect` (toxin-first) and `--antitoxin-environment-benefit` (antitoxin-first) make a functional toxin/antitoxin help or harm hosts according to the map's `amino_acids_to_analogues_ratio`, following Rankin et al. (2012).

A `wpip-repertoire` preset combines these ideas (three amplified cid tandems plus one cin tandem, recombination/duplication/deletion/CI-loss rates, 60 days of isolation before secondary contact):

```powershell
python simbiosis.py --preset wpip-repertoire --days 260 --seed 3 --trend-svg wpip.svg
python simbiosis.py --preset fine-commensal --ci-model 2x1 --toxin-pairs 3 --module-copies 2 --cif-recombination-rate 0.002 --mutation-rate 0.001
```

### Toxin-first and antitoxin-first origins (Next Step 4)

Rankin et al. (2012) resolve the TA “chicken-and-egg” problem by requiring one gene to provide a direct environmental benefit before its partner is recruited. [`simbiosis.py`](./simbiosis.py) now models both routes explicitly with a solo phase, recruitment and a paired fixation comparison:

- A **toxin-first** founder carries a functional toxin but no antitoxin. In amino-acid-rich cells the toxin is beneficial; in analogue-rich cells it is harmful. Until recruitment it does **not** induce CI and is **not** charged the orphan-toxin self-incompatibility penalty: it is a pre-addiction protein, not yet a CifB CI toxin.
- An **antitoxin-first** founder carries a functional antitoxin but no toxin. It benefits where toxic analogues dominate. Like the toxin-first solo lineage, it has no CI until it recruits a toxigenic partner.
- Both hypotheses use the same baseline metabolic cost, benefit strength `--ta-origin-effect`, transmission, demography and random seeds.
- `--ta-recruit-rate` is the per-infected-birth probability that a solo lineage acquires its missing cognate partner. Recruitment makes the pair self-compatible, switches on normal CI rescue and is recorded as a new lineage with origin `recruit_antitoxin` or `recruit_toxin`. The original gene’s direct environmental effect remains after completion.
- `ta_phase` and `ta_origin_hypothesis` are stored in `strainMetadata`; `recruitmentEvents` and `recruitmentDay` are recorded per run.

```mermaid
flowchart LR
    T[Founder: toxin only] --> T1{Cell amino-acid / analogue ratio}
    T1 -->|Amino-acid rich| TB[Direct fecundity benefit]
    T1 -->|Analogue rich| TC[Direct fecundity cost]
    TB --> TR[Survive and spread as solo lineage]
    TC --> TR
    TR -->|Rare recruitment at ta_recruit_rate| C[Complete cognate TA pair]

    A[Founder: antitoxin only] --> A1{Cell amino-acid / analogue ratio}
    A1 -->|Analogue rich| AB[Direct fecundity benefit]
    A1 -->|Amino-acid rich| AC[No direct benefit; baseline cost only]
    AB --> AR[Survive and spread as solo lineage]
    AC --> AR
    AR -->|Rare recruitment at ta_recruit_rate| C

    C --> CI[Normal CI induction and rescue switch on]
    CI --> F[Complete TA lineage can spread to fixation]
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

`--ta-origin` also accepts `toxin-first`, `antitoxin-first` or `none` for single-run studies; `none` preserves all legacy presets. The final report prints fixed runs, exact vs near fixation, recruitment counts, mean fixation day, mean final prevalence, mean complete-complex frequency and paired wins/losses; when saving, it also writes `origin_summary_<timestamp>.json`.

#### Pilot calibration result

The initial proposed defaults (survival 0.9, transmission 0.99, recruitment 1e-4, 365 days) were degenerate: every run timed out before a recruited complex could fix. Increasing recruitment exposed a second bottleneck: complete lineages appeared but could not cross the CI threshold within 365 days. The calibrated preset uses `β=1`, `d=0.999`, `migration_rate=1.0`, recruitment `0.02`, an 18×18 world and 1600 days (800 days censored many runs that were still climbing toward fixation). On the default 12-run pilot (`--seed` default base 1, benefits 0.15 and 0.30, three paired seeds), the result is a tie:

| Origin | Runs | Fixed | Exact | Near | Recruited | Mean day | Mean final prevalence | Mean complete frequency |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Toxin-first | 6 | 5 | 0 | 5 | 6 | 841.2 | 0.828 | 0.822 |
| Antitoxin-first | 6 | 5 | 0 | 5 | 6 | 1088.0 | 0.829 | 0.728 |

Paired outcomes: toxin-first only 1, antitoxin-first only 1, both 4, neither 0; more frequent fixation: **tie**. The earlier 800-day pilot produced a 3–0 toxin-first result; extending the horizon removed that apparent advantage, showing why the broad sweep below matters.

#### Broad parameter sweep

The broad sweep used 216 parameter combinations: benefit `z ∈ {0.05, 0.15, 0.30, 0.45}`, cost `c ∈ {0, 0.05, 0.10}`, recruitment `{0.005, 0.02, 0.05}`, migration `{0.15, 0.50, 1.0}` and initial prevalence `{0.05, 0.25}`, with two paired seeds and 1600-day maximum (864 simulations total). A paired seed here means both hypotheses receive the identical seed, terrain and initial population.

| Origin | Fixed / 432 | Fixation rate (95% Wilson CI) | Eradicated | Mean final prevalence |
| --- | ---: | ---: | ---: | ---: |
| Toxin-first | 77 | 17.8% (14.5–21.7%) | 132 | 0.443 |
| Antitoxin-first | 97 | 22.5% (18.8–26.6%) | 85 | 0.574 |

Paired outcomes across the 432 seeds: toxin-first only **27**, antitoxin-first only **47**, both fixed **50**, neither fixed **308**; exact McNemar p = **0.027**. At the same 216 combinations with an 800-day limit, fixation was only 3.7% vs 7.6% and 392 pairs fixed neither, so the shorter horizon was heavily censored.

Key patterns:

- **Initial prevalence:** at `p0=0.05` antitoxin-first fixed much more often (13.0% vs 5.6% for toxin-first); at `p0=0.25` they were close (31.9% vs 30.1%). Antitoxin-first’s advantage is concentrated in rare-introduction / emergence-from-rare conditions.
- **Recruitment supply:** fixation rose with `--ta-recruit-rate` for both (at 0.005: 9.0% toxin / 11.1% antitoxin; at 0.02: 19.4% / 24.3%; at 0.05: 25.0% / 31.9%). Without enough recruitment events, neither pathway reliably reaches a CI-capable complex.
- **Dispersal:** fixation was almost absent at migration 0.15 (0% toxin, 2.8% antitoxin), intermediate at 0.5 (13.9% / 16.7%) and highest at 1.0 (39.6% / 47.9%). In this host-level model low migration keeps infections trapped in subpopulations below the local CI/establishment threshold; it does not reproduce Rankin’s within-cell local-retention benefit.
- **Cost and benefit:** raising cost from 0 to 0.10 reduced both (toxin 20.1% → 15.3%, antitoxin 24.3% → 20.1%). Raising `z` from 0.05 to 0.45 helped antitoxin-first (19.4% → 27.8%) more clearly than toxin-first (16.7% → 17.6%), consistent with the toxin’s symmetric benefit/harm and the antitoxin’s one-sided environmental advantage.
- **Feasible regime:** when initial prevalence is 0.25 and dispersal is 1.0, both pathways fix at similar rates (toxin 47/72, antitoxin 47/72). The broad difference is therefore not “antitoxin always wins”; it is that antitoxin-first is more robust when the infection starts rare.

A focused rare-introduction follow-up (`p0 ∈ {0.01, 0.02, 0.05, 0.10}`, migration 1.0, recruitment 0.02/0.05, benefit 0.15/0.30/0.45, cost 0/0.05, three paired seeds, 1600 days, 288 simulations) gave toxin-first 36/144 = 25.0% vs antitoxin-first 46/144 = 31.9%; paired toxin-only 15, antitoxin-only 25, both 21, neither 83 (McNemar p = 0.15). The direction is the same but modest and not decisive at this sample size.

**Interpretation for CITA emergence:** the sweep does not support a strong intrinsic toxin-first advantage. It supports a modest robustness advantage for antitoxin-first under rare introductions and weak-or-moderate selection, while both routes can succeed when recruitment is frequent enough and the population is sufficiently mixed. The earlier 12-run toxin-first “win” was a small-sample/800-day artifact; the 12-run default at 1600 days is a 5–5 tie. These are model-conditioned probabilities, not estimates of the actual historical probability, and the host-level spatial dynamics remain a simplification of Rankin et al.’s within-cell model.

#### Reproducing the sweep

[`ta_origin_sweep.py`](./ta_origin_sweep.py) is the parallel driver used for the results above. It uses only the standard library, runs `simbiosis.py` through its public CLI in worker processes, and writes the same one-row-per-simulation CSV format. Both hypotheses in each paired trial receive the same seed, terrain, resource map, initial population and non-origin parameters. Defaults reproduce the 864-run sweep: 216 parameter combinations × 2 paired seeds × 2 origins at 1600 days.

```powershell
# Default 864-run sweep; writes ta_origin_sweep_results.csv
python ta_origin_sweep.py

# Choose parallelism and output location
python ta_origin_sweep.py --workers 16 --output results/ta_origin_sweep.csv

# Focused rare-introduction sweep (matching the follow-up above)
python ta_origin_sweep.py --benefits 0.15,0.30,0.45 --costs 0,0.05 --recruits 0.02,0.05 --migrations 1.0 --prevalences 0.01,0.02,0.05,0.10 --seeds 3 --days 1600 --output results/rare_sweep.csv
```

CSV columns: `combo_id`, `hypothesis`, `seed`, `seed_index`, `benefit`, `cost`, `recruit_rate`, `migration`, `p0`, `rc`, `stop_reason`, `sim_day`, `final_prevalence`, `fixed`, `exact_fixation`, `near_fixation`, `recruited`, `mean_fixation_day`, `mean_final_prevalence`, `complete_final_frequency`, `seconds`, `error`. The seed is deterministic for each parameter combination/replicate (`1000 + combo_id*10 + seed_index` within the default grid), so rerunning with the same driver options and `simbiosis.py` reproduces the same data.

```powershell
# Default paired origin study (12 runs; reports winner/tie)
python simbiosis.py

# Single hypothesis or custom benefit sweep
python simbiosis.py --ta-origin toxin-first --ta-origin-effect "0.1,0.2,0.3" --days 600 --no-save
python simbiosis.py --preset fine-commensal --ta-origin both --ta-origin-effect 0.25 --repeats 2

# Save per-run JSON plus origin_summary_<timestamp>.json
python simbiosis.py --output-dir experiments
```

Not yet modelled (deferred): scheduled infected-male releases for the Incompatible Insect Technique and human/vector (dengue) transmission compartments.

```powershell
# Calibrated 36x36 fine-commensal single run, animated in the terminal
python simbiosis.py --preset fine-commensal

# Quick deterministic preview
python simbiosis.py --preset fine-commensal --days 60 --seed 1

# Compare paper presets without animation or JSON files
python simbiosis.py --preset turelli-simulans --days 400 --display never --no-save
python simbiosis.py --preset caspari-watson --days 400 --display never --no-save

# Fast parameter sweep
python simbiosis.py --relative-fecundity "0.9,1.0" --maternal-transmission "0.96,0.999" --repeats 3 --display never --no-save

# Real-world scenarios (Next Step 3)
python simbiosis.py --preset wild-mutualist --days 150 --seed 1
python simbiosis.py --preset colony-ci --days 150 --seed 1
python simbiosis.py --preset coinfection --days 150 --seed 1
python simbiosis.py --preset coinfection --host-antidote-rate 0.5 --lgt-rate 0.01

# Single infected female introduction / well-mixed finite-N comparison
python simbiosis.py --infected-female-count 1 --infected-male-count 0 --well-mixed --days 300 --seed 1

# Post-fixation observation + trend graph/CSV
python simbiosis.py --preset caspari-watson --days 500 --post-fixation-days 60 --trend-csv trends.csv --trend-svg trends.svg

# Fixation-curve sweep over CI binding mutation and specificity length
python simbiosis.py --preset caspari-watson --days 300 --mutation-rate "0,0.02,0.05" --binding-affinity "1.0,0.5" --lock-key-bits "4,6" --display never --no-save

# Save experiment JSON files for analysis
python simbiosis.py --preset fine-commensal --days 240 --display never --output-dir experiments
```

Comma-separated lists work for `--infected-males`, `--infected-females`, `--ci-kill-rate`, `--ci-rescue-rate`, `--relative-fecundity`, `--maternal-transmission`, `--relative-survival`, `--mutation-rate`, `--binding-affinity`, `--lock-key-bits` and `--ta-origin-effect`, and are combined into a parameter grid. Other options include `--preset`, `--ta-origin`, `--ta-origin-effect`, `--ta-recruit-rate`, `--mating-mode`, `--population-control`, `--fixation-threshold`, `--fixation-window`, `--post-fixation-days`, `--trend-csv`, `--trend-svg`, `--width`, `--height`, `--carrying-capacity`, `--seed`, `--terrain-file` (a JSON matrix of `"grass"`/`"water"`/`"mountain"` or map-editor colour names), `--no-color`, `--no-migration-log`, `--delay`, and the real-world/life-history options (`--biotin-provisioning`, `--metabolic-cost`, `--ovarian-tropism`, `--somatic-tropism`, `--toxin-state`, `--antitoxin-state`, `--toxin-pairs`, `--lock-key-bits`, `--binding-affinity`, `--ci-loss-rate`, `--lgt-rate`, `--horizontal-transmission-rate`, `--ci-age-decay-rate`, `--temperature*`, `--ci-temperature-sensitivity`, `--fitness-cv`, `--seasonal-*`, `--host-antidote-*`, `--founder-strain-count`, `--migration-rate`, `--bottleneck-*`, `--well-mixed`, `--infected-male-count`, `--infected-female-count`, `--max-clutches`, `--cooldown-jitter`, `--host-inheritance-noise`, `--host-survival-coupling`). Run `python simbiosis.py --help` for the full list.

Each experiment writes `experiment_<timestamp>_<index>.json` containing the parameter values and scenario parameters, Turelli predicted threshold/equilibrium, `stopReason`, `fixationReachedDay`, final population/strain counts, sex-specific prevalence series, average strain traits over time, cross-type egg/offspring/hatch statistics (`crossTypeStats`), `infectionRatio`, streamed `migrationPatterns`, and the diagnostics: `strainMetadata` (including `taPhase` and `taOriginHypothesis`), per-strain `strainFrequencyOverTime`, `coinfectionFrequencyOverTime`, `hostAntidoteFrequencyOverTime`, `strainCrossTypeStats`, `localRelatedness`/`localRelatednessOverTime`, `effectiveFemalePopulationSize`, counts of CI-loss, LGT, horizontal-transfer and bottleneck events, `lineageEvents`, `lineageTree`, `strainSummary`, `traitSummary`, `trendSummary`, `taOrigin`, `taOriginEffect`, `recruitmentEvents` and `recruitmentDay`. The implementation, equations and paper/note references are documented in the module docstring and comments of [`simbiosis.py`](./simbiosis.py).

Run the tests with:

```powershell
python -m pytest tests/test_simbiosis.py -q
```

## Next Steps

1. Convert existing JavaScript-based web platform to a CLI Python script, as the JavaScript version is having serious performance issues on the web. A matrix of colored ■ characters should be displayed and updated in the command line to represent the simulation space. *(Implemented in [`simbiosis.py`](./simbiosis.py).)*

2. Determine why the simulation is not consistently reaching fixation — while the toxin-antidote system should make infection advantageous (and eventually necessary) for successful host reproduction, and despite the fact that Simbiosis seems to model this system accurately, the infection typically does not take hold and become universal in the population, regardless of how the parameters are tuned. *(Resolved in [`simbiosis.py`](./simbiosis.py): the CI cross-type table, maternal transmission, survival, fecundity, population control and paper-derived presets now match Fine 1978 / Turelli 1994; the default `fine-commensal` preset reaches near-fixation.)*

3. Read the papers in `background/papers/` and update the simulation to accurately reflect their findings. *(Implemented in [`simbiosis.py`](./simbiosis.py): Turelli et al. 2022 multi-strain/condition-dependent dynamics, CI loss/LGT, fluctuating F and finite-N helpers; Driscoll et al. 2020 wCfeT/wCfeJ co-infection, BOOM mutualism, host antidotes, tissue tropism and horizontal transfer; Rankin et al. 2012 host resistance and relatedness diagnostics. The interspecific clade-selection SIS equations are noted in the README rather than mixed into the individual-level grid.)*

4. Implement the toxin-first and antitoxin-first hypotheses described in “The coevolution of toxin and antitoxin genes drives the dynamics of bacterial addiction complexes and intragenomic conflict” by Rankin *et al.*, then run a series of simulations allowing for both with a range of different parameters to determine which hypothesis is the more likely of the two (i.e., which origin more reliably causes the parasite to reach fixation in a population). *(Implemented in [`simbiosis.py`](./simbiosis.py): solo-origin phases, partner recruitment, paired seeded studies, `--ta-origin`, `--ta-origin-effect`, `--ta-recruit-rate` and the default `ta-origin` preset. The 864-run broad sweep found antitoxin-first fixed in 97/432 runs vs 77/432 for toxin-first, with paired wins 47–27 (McNemar p = 0.027), driven mainly by rare introductions; the default 12-run 1600-day study is a 5–5 tie. See “Broad parameter sweep” above for the full breakdown and caveats.)*

5. Update `ta_origin_sweep.py` to run each combination of parameters multiple times.

6. Update `ta_origin_sweep.py` to summarize meaningful results in a separate output file for easy interpretation.