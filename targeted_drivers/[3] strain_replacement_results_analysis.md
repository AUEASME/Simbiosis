## Main conclusion

The broadened 1,024-run grid shows that **novel CI replacement is possible, but rare under this parameter space**. Only **10/1,024 runs (0.98%)** ended in full replacement where the invader reached ≥95% and the resident was extinct. Another **9 runs (0.88%)** reached ≥95% invader frequency while the resident was still present.

Most runs did not result in replacement:

| Outcome                                           | Runs |  Share |
| ------------------------------------------------- | ---: | -----: |
| Full replacement (invader ≥95%, resident extinct) |   10 |  0.98% |
| Invader ≥95%, resident present                    |    9 |  0.88% |
| Coexistence (both present, invader <95%)          |  181 | 17.68% |
| Invader only (<95%)                               |   69 |  6.74% |
| Resident only                                     |  365 | 35.64% |
| No carriers / empty final population              |  390 | 38.09% |

Overall, the invader established in **25.7%** of runs, crossed 50% in **5.86%**, and crossed 95% in **1.86%**. Its mean final frequency was only **4.38%**, versus **28.07%** for the resident. Mean final infection prevalence was also much lower in this broad grid (**37.8%**) than in the earlier resident-dominated 16-run grid, because the broader parameters include low resident prevalence, weak resident CI, low migration, and higher costs that frequently lead to infection loss.

## Parameter patterns

- **Stronger invader CI is important for takeover, not initial persistence.**  
  Invader kill `0.95` versus `0.4` changed final establishment only slightly (`26.2%` vs `25.2%`), but increased reaching 50% from **2.54% to 9.18%**, reaching 95% from **0.20% to 3.52%**, and full replacement from **0% to 1.95%**. It also roughly tripled mean invader final frequency (`6.63%` vs `2.12%`).

- **Larger invader introductions help substantially.**  
  Increasing invader fraction from `0.02` to `0.1` raised final establishment from **11.3% to 40.0%**, reaching 50% from **1.76% to 9.96%**, and full replacement from **0.59% to 1.37%**.

- **Low resident initial prevalence creates the strongest opportunity.**  
  At resident prevalence `0.05` versus `0.3`, invader establishment was **31.8% vs 19.5%**, reaching 50% was **8.20% vs 3.52%**, and full replacement was **1.76% vs 0.20%**. However, low resident prevalence also left much lower total infection prevalence (`15.8%` vs `59.8%`), with many populations losing both tracked strains.

- **Invader cost suppresses replacement.**  
  Raising invader metabolic cost from `0` to `0.05` reduced full replacement from **1.76% to 0.20%** and lowered invader final frequency from **5.49% to 3.26%**.

- **Earlier introduction favors takeover.**  
  Introduction on day `0` produced **1.37% full replacement** and **2.34% reaching 95%**, versus **0.59%** and **1.37%** for day `100`. The mean time to 95% among successful runs was already late (**473 days of a 600-day limit**), so late introductions frequently run out of time.

- **Migration has a dual effect.**  
  High migration (`1.0`) greatly increased invader establishment (**41.0% vs 10.4%**) and coexistence (**32.4% vs 3.5%**), and raised overall infection prevalence. Yet low migration (`0.2`) had a higher share of runs reaching 50% (**7.81% vs 3.91%**) and full replacement (**1.37% vs 0.59%**). High mixing helps the invader find hosts, but also helps the resident persist and coexist; low mixing may allow local replacement while often losing the infection entirely elsewhere.

- **Resident CI strength mainly affects resident persistence.**  
  Resident kill `0.4` versus `0.9` gave the same full-replacement rate (**0.98%**), while high resident kill maintained much more resident infection (`39.1%` vs `17.0%` final frequency) and higher final prevalence (`50.8%` vs `24.7%`).

- **Fecundity and maternal-transmission effects were weaker and non-monotonic** over the two levels tested; higher invader fecundity and transmission tended to increase invader frequency, but did not clearly increase the rare full-replacement tail in this sample.

## Important caveats

Coexistence at the end occurred in **18%** of runs, but the mean final within-host co-infection frequency was **0%**: the two strains usually persisted in separate hosts rather than co-infecting the same mosquitoes. Also, replacement events are late and rare—only 10 full takeovers and 19 runs reaching 95%—so these parameter effects come from a small tail of the 1,024-run sample, with only two seeds per combination and a 600-day limit. The broad grid therefore shows **the conditions that make novel CI takeover more plausible**, not a precise takeover probability; longer runs and more seeds would be needed to resolve the late replacement tail.
