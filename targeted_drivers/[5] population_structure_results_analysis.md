## Main conclusion

This Q5 grid shows that **dispersal and spatial connectivity dominate population persistence and spatial structure**, while CI strength, metabolic cost, host antidotes and CI model mainly shift infection prevalence and reproductive output rather than overall carrying capacity.

## Key findings

- **Overall outcome is highly variable and often unresolved or lost:** across 96 runs, **22.9% fixed**, **40.6% eradicated**, and **36.5% reached the day limit**. Mean final infection prevalence was **44.4%**, mean final population size **249.6**, and mean final census was only **20.8% of carrying capacity**.
- **Spatial occupancy is substantial on average but polarised:** mean final occupied cells **52.4%**, empty cells **47.6%**, and mean minimum occupied cells **51.9%**. This average hides an extremely strong migration split.
- **Migration is the dominant driver:**
  - At migration `0.15`, **81.3% eradicated**, final census was **0.44% of capacity**, final occupied cells **4.83%**, minimum occupied cells **4.79%**, and local relatedness **0**.
  - At migration `1.0`, eradication was **0%**, final census **41.2% of capacity**, final occupied cells **99.98%**, minimum occupied cells **99%**, and local relatedness **1**.
  - Total births rose from **8,728 to 216,600** between those two extremes.
- **Higher CI strength increases infection success but also increases resolution toward eradication and lowers reproduction:**
  - CI kill `0.3 → 0.7 → 0.95`: fixation **12.5% → 25.0% → 31.3%**, eradication **37.5% → 40.6% → 43.8%**, final prevalence **0.381 → 0.437 → 0.513**, and final infected cells **34.3% → 36.1% → 41.8%**.
  - Total births fell from **133,700 to 86,100** as CI kill increased, and final census/capacity changed only slightly (**21.5% → 20.2%**).
- **Metabolic cost reduces infection prevalence without strongly reducing total population size:**
  - Cost `0 → 0.05`: fixation **29.2% → 16.7%**, final prevalence **0.518 → 0.369**, final infected cells **39.5% → 35.3%**; final census/capacity remained essentially unchanged (**20.6% vs 21.0%**).
- **Host chromosomal antidotes suppress infection and restore reproduction:**
  - Antidote rate `0 → 0.2`: fixation **37.5% → 8.3%**, final prevalence **0.578 → 0.309**, final infected cells **43.9% → 30.9%**, while total births increased from **103,700 to 121,600**.
- **CI model had a modest effect:** `ta` versus `2x1` gave fixation **27.1% vs 18.8%**, final prevalence **0.481 vs 0.407**, but nearly identical spatial coverage and census/capacity (**37.7% vs 37.2%** infected cells; **20.7% vs 20.9%** final population/capacity).
- **Reproduction is heavily buffered by density regulation:** mean total eggs **120,100**, births **112,700**, and culled individuals **109,000** versus natural deaths **4,621**. Most produced offspring are removed by carrying-capacity thinning; infections change how many births occur but usually not final census dramatically.

## Interpretation and caveats

The model can clearly represent spatial population collapse: low migration wipes out most local populations and leaves only a few occupied cells, whereas high migration maintains near-full occupancy. Infection parameters mostly change **infection prevalence and infected-cell coverage**, with higher CI and costs reducing births while host antidotes weaken CI and allow more reproduction.

This driver uses a single strain, so it cannot test strain replacement—that is Q3. It also leaves CI loss, CI-strength cost, fecundity/survival variation, elevation, bottlenecks, host density and mutation at their defaults, and uses only 96 runs from 48 combinations, so the strong migration result should be followed up with intermediate migration values and more seeds. Local relatedness in the grouped tables is essentially a migration contrast (`0` at low migration, `1` at high migration), not evidence of a CI effect.
