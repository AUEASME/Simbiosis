Now that all runs reach fixation and receive the full 600-day post-fixation window, the summary shows that **post-fixation evolution does occur, but only weakly and with little evidence for selection favoring stronger CI**.

### Key conclusions

- **Fixation and observation are no longer limiting:** 36/36 runs fixed, mean fixation day **285.2**, and all runs contributed the full **600 post-fixation days**.
- **Mutation is the source of post-fixation change:** mutation-off runs showed essentially zero change in CI strength, while mutation-enabled runs showed small changes in both directions.
- **The strong majority outcome is stasis or slight weakening, not strengthening:**
  - Mean CI-kill P50 went from **0.7500** early to **0.7499** late; P50 increased in **0%** of runs and decreased in **2.8%**.
  - Mean post-fixation CI-kill mean change was **−0.00044**; **27.8%** of runs increased and **38.9%** decreased.
  - Mean post-fixation effective CI mean change was **−0.0045**, larger than the baseline kill-rate change, consistent with gradual degradation in realized CI through other mutable traits.
- **Mutation rate scales the effect:**
  - `0.001`: mean post-fixation CI mean change **−0.000047**, effective CI change **−0.00143**.
  - `0.01`: mean post-fixation CI mean change **−0.001263**, effective CI change **−0.01209**.
  - Mutation-off: no meaningful change.
- **A strong direct CI-strength cost biases evolution downward:**
  - Cost `0`: post-fixation CI mean change **+0.00042** (no downward mean response).
  - Cost `0.2`: **+0.000066**.
  - Cost `0.5`: **−0.00180**, with **58.3%** of fixed runs decreasing versus **8.3%** increasing, and a mean downward slope of **−0.00030 per 100 days**.
- **Initial CI kill rate mainly changes timing, not the post-fixation direction:** starting at `0.9` fixed much earlier (mean day **149.3**) than `0.6` (**421.1**), but both ended with very similar effective-CI declines and nearly fixed prevalence (`0.9997` vs `0.9946`).

### Interpretation for Q1

This run now gives a meaningful test of post-fixation evolution: fixation was reached comfortably, mutation supplied variation, and the post-fixation window was long enough to detect small changes. The data support **no strong indirect selection for increasing CI strength after fixation**. Instead, CI strength is approximately neutral-to-slightly-degrading in this model, with a clear downward response only when a substantial direct CI-strength cost is imposed. The overall changes remain small over 600 days, so longer follow-up, larger populations, or stronger mutation/cost treatments would be needed to determine whether this is a persistent evolutionary trend or mostly drift and mutational degradation.
