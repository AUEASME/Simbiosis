## Main conclusion

With LGT enabled, horizontal transfer is active and substantial: both host-genome antidote capture and intact strain-module transfer occur in every LGT-enabled run, producing widespread host-antidote carriage, multi-antidote hosts and increased within-host module diversity. However, the consequences for infection prevalence, fixation and population structure are strongly context-dependent rather than uniformly beneficial—and the default grid does not separate the two LGT mechanisms.

## Key results

- **Both LGT processes occur at high rates when enabled:**
  - Across all 24 runs: mean **194.9 host-antidote capture events** and **636.4 strain-module transfer events**.
  - Every LGT `0.001` and `0.01` run had both capture and transfer; LGT `0` runs had none.
  - Module transfers outnumber host-antidote captures roughly 3:1; captures made up **21.5%** of LGT events.
- **LGT spreads host-encoded antidotes and creates multi-antidote hosts:**
  - At LGT `0`, host-antidote carriers were **50%** on average (from initial seeding only), with **0%** multi-antidote hosts and **0.5** alleles/host.
  - At `0.001`: carriers **85.5%**, multi-antidote hosts **6.0%**, alleles **0.91**.
  - At `0.01`: carriers **100%**, multi-antidote hosts **63.0%**, alleles **1.63**.
- **Overall within-host repertoire expands:** final mean intact modules per host reached **3.43**, mean distinct systems **1.82**, and **82%** of hosts carried multiple systems. Final effective CI P50 averaged **0.920**, above the initial **0.825**, consistent with module acquisition/amplification increasing realized CI.
- **But infection/fixation outcomes are non-monotonic with LGT rate:**
  - LGT `0`: **50% fixed**, final prevalence **0.701**.
  - LGT `0.001`: **12.5% fixed**, prevalence **0.561**, final effective CI **0.863**.
  - LGT `0.01`: **12.5% fixed**, prevalence **0.696**, final effective CI **0.998**, mean births **126,700** and final infected cells **80.9%**.
  - High LGT can strengthen realized CI and boost birth output, but host-antidote capture and co-infection dynamics prevent a simple monotonic increase in population-level fixation.
- **Initial host-antidote seeding strongly suppresses CI-driven infection:**
  - Seeding rate `0 → 0.1`: fixation **50% → 0%**, final prevalence **0.858 → 0.447**, final infected cells **89.5% → 61.6%**.
  - Total births increased from **92,300 to 134,700**, while final population/capacity stayed similar (**28.2% vs 29.4%**).
  - Final co-infection fell from **67.2% to 32.5%**.
  - Thus host chromosomal antidotes weaken the CI advantage, allowing more offspring production while reducing infection spread.
- **Migration strongly amplifies transfer and its demographic consequences:**
  - Migration `0.5 → 1.0`: capture events **125 → 264**, module transfers **348 → 925**, host-antidote carriers **75% → 82%**, multi-antidote hosts **17% → 29%**.
  - Final co-infection **37.9% → 61.9%**, final prevalence **0.514 → 0.791**, final infected cells **57.5% → 93.6%**, final population/capacity **18.9% → 38.8%**, and total births **60,000 → 167,000**.
  - Final CI-kill P50 was identical (**0.8875**) across migration levels, so the main effect is increased contact, co-infection, transfer opportunity and spatial spread rather than a change in CI strength itself.
- **Population structure is generally well occupied when LGT/migration are active:** mean final occupied cells **94.7%**, final infected cells **75.5%**, mean cell prevalence **0.512**; energy is dominated by reproduction and density culling (mean births **113,500**, culled **108,700**, natural deaths **5,687**).

## Important caveats

- **Host-to-host horizontal transmission was not tested:** `horizontal_transmission_rate` was fixed at `0`, so horizontal transmission events were zero in every run. This summary tests LGT/host-genome capture and strain-module transfer, not somatic host-to-host spread of bacterial strains.
- **Capture and module transfer were coupled:** both capture and transfer rates were left at `-1`, meaning both used the same `--lgt-rate`. Their separate effects cannot be inferred from this run; `--capture-rates` and `--transfer-rates` need to be varied independently.
- **Small grid:** only 24 runs (2 seeds × 12 combinations), with mutation, CI loss, antidote cost and other mechanisms at defaults. The non-monotonic LGT effects should be treated as hypotheses for a larger, mechanism-isolated run rather than settled magnitudes.
