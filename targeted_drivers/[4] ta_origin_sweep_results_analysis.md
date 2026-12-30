Beyond the headline result—antitoxin-first reaches near-fixation in **31.9%** of runs versus **19.5%** for toxin-first—the sweep shows several important conditional patterns.

### 1. Most runs do not reach fixation for either origin

Across 27,216 paired trials:

- Neither fixed: **16,969 (62.4%)**
- Antitoxin-first only: **4,934 (18.1%)**
- Both fixed: **3,736 (13.7%)**
- Toxin-first only: **1,577 (5.8%)**

So antitoxin-first is more robust, but in absolute terms the dominant outcome is extinction or a day-limit stop. Antitoxin-first also has a lower eradication rate (**28.6%** vs **46.0%**) and higher mean final prevalence (**0.489** vs **0.281**). Among runs that did fix, mean fixation day was similar, about 1,023 vs 1,039 days; those means exclude censored day-limit runs, so they should not be read as a clean speed comparison.

### 2. The antitoxin-first advantage depends strongly on the assumed environmental benefit

| Benefit `z` | Toxin-first fixed | Antitoxin-first fixed | Difference |
| ----------: | ----------------: | --------------------: | ---------: |
|        0.05 |             20.5% |                 22.4% |    +1.9 pp |
|        0.15 |             19.6% |                 28.6% |    +9.0 pp |
|        0.45 |             18.4% |                 44.6% |   +26.2 pp |

At low benefit, the two routes are close. Antitoxin-first’s advantage grows sharply with `z`, while toxin-first’s fixation rate actually declines slightly.

This follows directly from the model assumptions: a functional toxin gets a symmetric benefit in amino-acid-rich cells and harm in analogue-rich cells, whereas a functional antitoxin gets a one-sided benefit where analogues dominate. The sweep is therefore showing mostly **consequences of that asymmetry**, not an independent biological proof that antitoxin-first must win.

### 3. Recruitment supply and dispersal are the main gatekeepers

Both routes are strongly limited when partner recruitment or migration is low:

- **Recruitment:** toxin-first fixation rises 6.2% → 20.7% → 31.7% from recruit rate 0.005 → 0.02 → 0.05; antitoxin-first rises 11.8% → 35.2% → 48.6%.
- **Migration:** toxin-first 7.3% → 22.3% → 28.9% across 0.15 → 0.5 → 1.0; antitoxin-first 11.6% → 34.9% → 49.1%.
- At **high recruitment + full migration**, antitoxin-first reaches **68.4%** and toxin-first **44.5%**; their gap is largest there.
- At **low recruitment + low migration**, both nearly fail.

A higher elevation traversal probability—less of a topographic barrier—also raises fixation for both and widens antitoxin-first’s advantage: at `0.25` versus `0.5`, toxin-first changes 18.5% → 20.5%, antitoxin-first 29.3% → 34.4%.

So spatial mixing and partner supply are prerequisites; the antitoxin-first advantage is expressed only once the population is sufficiently connected and recruitment is frequent enough.

### 4. Low initial prevalence is where antitoxin-first helps most in relative terms

At initial prevalence `0.05`, fixation is **7.0%** for toxin-first versus **18.3%** for antitoxin-first—a 2.6-fold ratio. At `0.25`, it is **32.0%** versus **45.5%**. Antitoxin-first is therefore especially helpful for rare introductions, though its absolute advantage persists at higher prevalence too.

### 5. Cost penalizes toxin-first more strongly

At metabolic cost `0`, fixation is 25.9% toxin-first vs 36.8% antitoxin-first. At cost `0.10`, it falls to 13.1% vs 26.3%. Higher cost reduces both, but toxin-first loses proportionally more, making antitoxin-first’s relative advantage larger under costly standalone expression.

### 6. Functional toxin activity is essential and highly nonlinear

The toxin-enzymatic-activity axis has the largest effect in the optional-axis breakdowns:

|     Toxin activity | Toxin-first fixed | Antitoxin-first fixed |
| -----------------: | ----------------: | --------------------: |
|                  0 |              0.3% |                  1.7% |
| 0.4167 (hypomorph) |              1.3% |                 10.5% |
|    1.0 (wild type) |             23.1% |                 35.7% |

A catalytically inactive or strongly hypomorphic toxin severely limits fixation for both origins. Partial activity is not enough to rescue the dynamics in most runs, and antitoxin-first still performs much better at intermediate activity.

### 7. Most CI-turnover and mutation axes have weak or unclear effects in this design

Within the one-at-a-time optional-axis comparisons:

- **CI model (`ta` vs `2x1`):** almost identical fixation rates (toxin 23.1% vs 22.7%, antitoxin 35.7% vs 36.4%).
- **LGT rate:** essentially flat.
- **Recombination rate:** small non-monotonic shifts, no clear direction.
- **CI loss rate:** slight decrease for toxin-first, little change for antitoxin-first.
- **Antitoxin loss rate and hypomorph rate:** small changes, not a strong consistent pattern.
- **Mutation rate:** 0 and 0.001 are similar; 0.01 reduces both, consistent with mutational degradation rather than helpful adaptation.

These should not be overinterpreted as proving those processes do not matter: optional axes were varied **one at a time**, so interactions among CI loss, CI model, recombination, enzyme activity and hypomorph rate were not explored. Full factorial would be huge, so any follow-up should target specific interactions rather than expand the whole grid.

### 8. There are favorable regimes where both origins succeed

Fully crossed core conditions show that with **zero/low cost, high recruitment, full migration, weaker elevation barrier, and higher initial prevalence**, both routes can fix at high rates. For example, one core combination (`benefit=0.05, cost=0, recruit=0.05, migration=1, elevation=0.5, p0=0.25, mutation=0`) had roughly **93% fixation for both origins**. Conversely, low recruitment + low migration + low initial prevalence produced **0% fixation** in several core combinations.

Across the 13,608 parameter combinations:

- Antitoxin-first had the higher fixation count in **3,692**
- Toxin-first had the higher count in **1,121**
- **1,803** tied with positive fixation for both
- **6,992** tied with neither origin fixing

So toxin-first is not impossible: in low-benefit or certain low-recruitment corners it can match or occasionally exceed antitoxin-first, and in favorable high-connectivity conditions both can succeed. The model’s main conclusion is therefore not “antitoxin always wins,” but **antitoxin-first is much more robust when direct benefits, recruitment, and dispersal are limiting**.

One statistical caution: with 27,216 paired trials, many tiny differences produce extremely small p-values. The paired counts and effect sizes are more informative than the p-value column, and the p-values are not corrected for multiple comparisons. The results are also model-conditioned—especially the assumed asymmetry of toxin versus antitoxin environmental effects.
