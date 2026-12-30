# Q1: Can CI strength arise and evolve without direct selection?

Open question 1 asks how CI strength originates and evolves if it is not directly selected. This summary highlights early-to-late and initial-to-final changes in carrier-weighted CI kill rates, separates mutation-off controls from mutation-enabled runs, and shows how prevalence, migration, and a direct CI-strength cost affect change.

## Headline outcomes
| Metric | Value |
| --- | --- |
| Runs | 36 |
| Fixation rate (%) | 100 |
| Eradication rate (%) | 0 |
| Mean fixation day | 285.2 |
| Mean post-fixation observation days (fixed runs) | 600 |
| Mean early CI kill P50 | 0.75 |
| Mean late CI kill P50 | 0.7499 |
| Mean late − early change | -0.0001151 |
| Mean final − initial change | -0.0003891 |
| Runs with CI increase (%) | 0 |
| Runs with CI decrease (%) | 2.778 |
| Mean final CI kill mean | 0.7496 |
| Mean CI kill mean change | -0.00036 |
| Mean final effective CI P50 | 0.7457 |
| Mean final prevalence | 0.9972 |
| Mean migration distance | 0.2755 |
| Mean CI-loss events | 0 |

## CI-strength change by fixation outcome
| Outcome | n | Early CI kill P50 | Late CI kill P50 | Late − early | Final − initial | CI mean at fix | Post-fix CI mean Δ | Final effective CI P50 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Fixed | 36 | 0.75 | 0.7499 | -0.0001151 | -0.0003891 | 0.7501 | -0.0004369 | 0.7457 |
| Not fixed | 0 | — | — | — | — | — | — | — |

## Post-fixation evolution (fixed runs only)
| Metric | Value |
| --- | --- |
| Fixed runs | 36 |
| Mean fixation day | 285.2 |
| Mean post-fixation observations (days) | 600 |
| Mean CI kill mean at fixation | 0.7501 |
| Mean final CI kill mean | 0.7496 |
| Mean post-fixation CI mean change | -0.0004369 |
| Fixed runs with CI mean increase (%) | 27.78 |
| Fixed runs with CI mean decrease (%) | 38.89 |
| Mean CI kill P50 at fixation | 0.75 |
| Mean post-fixation CI P50 change | -0.0003891 |
| Fixed runs with CI P50 increase (%) | 0 |
| Fixed runs with CI P50 decrease (%) | 2.778 |
| Mean post-fixation effective CI mean change | -0.004505 |
| Mean CI mean slope per 100 days | -7.294e-05 |
| Mean final prevalence | 0.9972 |

### By initial CI kill rate
| initial_kill_rate | n | Fixed % | Eradicated % | Mean fixation day | Post obs days | Early CI kill P50 | Late CI kill P50 | Late − early | Final − initial | CI increased % | CI decreased % | CI mean Δ | Final effective CI P50 | Final prevalence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.6 | 18 | 100 | 0 | 421.1 | 600 | 0.6 | 0.5998 | -0.0002302 | -0.0007782 | 0 | 5.556 | -0.0007102 | 0.5943 | 0.9946 |
| 0.9 | 18 | 100 | 0 | 149.3 | 600 | 0.9 | 0.9 | 0 | 0 | 0 | 0 | -9.889e-06 | 0.8971 | 0.9997 |

### By mutation rate
| mutation_rate | n | Fixed % | Eradicated % | Mean fixation day | Post obs days | Early CI kill P50 | Late CI kill P50 | Late − early | Final − initial | CI increased % | CI decreased % | CI mean Δ | Final effective CI P50 | Final prevalence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 12 | 100 | 0 | 236.5 | 600 | 0.75 | 0.75 | 0 | 0 | 0 | 0 | -1.963e-14 | 0.75 | 1 |
| 0.001 | 12 | 100 | 0 | 286.8 | 600 | 0.75 | 0.75 | 0 | 0 | 0 | 0 | 3.011e-05 | 0.75 | 0.9982 |
| 0.01 | 12 | 100 | 0 | 332.3 | 600 | 0.75 | 0.7497 | -0.0003453 | -0.001167 | 0 | 8.333 | -0.00111 | 0.7371 | 0.9933 |

### By direct CI-strength cost
| ci_strength_cost | n | Fixed % | Eradicated % | Mean fixation day | Post obs days | Early CI kill P50 | Late CI kill P50 | Late − early | Final − initial | CI increased % | CI decreased % | CI mean Δ | Final effective CI P50 | Final prevalence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 12 | 100 | 0 | 190.9 | 600 | 0.75 | 0.75 | 0 | 0 | 0 | 0 | 0.0005669 | 0.7466 | 0.9977 |
| 0.2 | 12 | 100 | 0 | 283.2 | 600 | 0.75 | 0.75 | 0 | 0 | 0 | 0 | 4.921e-05 | 0.747 | 0.9984 |
| 0.5 | 12 | 100 | 0 | 381.5 | 600 | 0.75 | 0.7497 | -0.0003453 | -0.001167 | 0 | 8.333 | -0.001696 | 0.7435 | 0.9954 |

### Post-fixation evolution by mutation rate
| mutation_rate | n fixed | Fixation day | Post obs days | CI mean at fix | Final CI mean | Post CI mean Δ | CI mean increased % | CI mean decreased % | Post CI P50 Δ | P50 increased % | P50 decreased % | Effective CI mean Δ | CI mean slope/100d | Final prevalence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 12 | 236.5 | 600 | 0.75 | 0.75 | 3.978e-16 | 0 | 0 | 0 | 0 | 0 | 3.978e-16 | 6.642e-17 | 1 |
| 0.001 | 12 | 286.8 | 600 | 0.7501 | 0.75 | -4.729e-05 | 41.67 | 58.33 | 0 | 0 | 0 | -0.00143 | -7.896e-06 | 0.9982 |
| 0.01 | 12 | 332.3 | 600 | 0.7502 | 0.7489 | -0.001263 | 41.67 | 58.33 | -0.001167 | 0 | 8.333 | -0.01209 | -0.0002109 | 0.9933 |

### Post-fixation evolution by direct CI-strength cost
| ci_strength_cost | n fixed | Fixation day | Post obs days | CI mean at fix | Final CI mean | Post CI mean Δ | CI mean increased % | CI mean decreased % | Post CI P50 Δ | P50 increased % | P50 decreased % | Effective CI mean Δ | CI mean slope/100d | Final prevalence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 12 | 190.9 | 600 | 0.7501 | 0.7506 | 0.0004239 | 41.67 | 25 | 0 | 0 | 0 | -0.003837 | 7.078e-05 | 0.9977 |
| 0.2 | 12 | 283.2 | 600 | 0.75 | 0.75 | 6.589e-05 | 33.33 | 33.33 | 0 | 0 | 0 | -0.003945 | 1.1e-05 | 0.9984 |
| 0.5 | 12 | 381.5 | 600 | 0.7501 | 0.7483 | -0.001801 | 8.333 | 58.33 | -0.001167 | 0 | 8.333 | -0.005734 | -0.0003006 | 0.9954 |

### Post-fixation evolution by initial CI kill rate
| initial_kill_rate | n fixed | Fixation day | Post obs days | CI mean at fix | Final CI mean | Post CI mean Δ | CI mean increased % | CI mean decreased % | Post CI P50 Δ | P50 increased % | P50 decreased % | Effective CI mean Δ | CI mean slope/100d | Final prevalence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.6 | 18 | 421.1 | 600 | 0.6001 | 0.5993 | -0.0008362 | 22.22 | 44.44 | -0.0007782 | 0 | 5.556 | -0.00372 | -0.0001396 | 0.9946 |
| 0.9 | 18 | 149.3 | 600 | 0.9 | 0.9 | -3.759e-05 | 33.33 | 33.33 | 0 | 0 | 0 | -0.005291 | -6.275e-06 | 0.9997 |

## Complete numeric metric means

| Metric | Mean | Std | Min | Max |
| --- | ---: | ---: | ---: | ---: |
| sim_day | 885.2 | 202 | 687 | 1466 |
| final_prevalence | 0.9972 | 0.008106 | 0.9538 | 1 |
| fixed | 1 | 0 | 1 | 1 |
| fixation_reached_day | 285.2 | 202 | 87 | 866 |
| final_population_size | 988.7 | 114.7 | 696 | 1184 |
| mean_migration_distance | 0.2755 | 0.0714 | 0.1792 | 0.4126 |
| final_ci_kill_p50 | 0.7496 | 0.1504 | 0.586 | 0.9 |
| final_effective_ci_p50 | 0.7457 | 0.1517 | 0.5634 | 0.9 |
| initial_ci_kill_p50 | 0.75 | 0.15 | 0.6 | 0.9 |
| mean_intact_modules_final | 1 | 0 | 1 | 1 |
| mean_distinct_systems_final | 1 | 0 | 1 | 1 |
| multi_system_host_fraction_final | 0 | 0 | 0 | 0 |
| mean_host_antidote_alleles_final | 0 | 0 | 0 | 0 |
| multi_antidote_host_fraction_final | 0 | 0 | 0 | 0 |
| host_antidote_capture_events | 0 | 0 | 0 | 0 |
| strain_module_transfer_events | 0 | 0 | 0 | 0 |
| lgt_events | 0 | 0 | 0 | 0 |
| horizontal_transfer_events | 0 | 0 | 0 | 0 |
| ci_loss_events | 0 | 0 | 0 | 0 |
| recruitment_events | 0 | 0 | 0 | 0 |
| introduction_count | 0 | 0 | 0 | 0 |
| occupied_cells_final | 0 | 0 | 0 | 0 |
| infected_cells_final | 0 | 0 | 0 | 0 |
| empty_cells_final | 0 | 0 | 0 | 0 |
| mean_cell_prevalence_final | 0 | 0 | 0 | 0 |
| census_final_spatial | 0 | 0 | 0 | 0 |
| strain_1_frequency | 0.6878 | 0.3565 | 0.001845 | 1 |
| strain_1_carriers | 686.6 | 364.9 | 2 | 1165 |
| combo_id | 8.5 | 5.188 | 0 | 17 |
| seed | 7086 | 51.88 | 7000 | 7171 |
| initial_kill_rate | 0.75 | 0.15 | 0.6 | 0.9 |
| mutation_rate | 0.003667 | 0.004497 | 0 | 0.01 |
| initial_prevalence | 0.75 | 0 | 0.75 | 0.75 |
| ci_strength_cost | 0.2333 | 0.2055 | 0 | 0.5 |
| migration_rate | 1 | 0 | 1 | 1 |
| max_clutches | 0 | 0 | 0 | 0 |
| post_fixation_target_days | 600 | 0 | 600 | 600 |
| ci_kill_p50_early | 0.75 | 0.15 | 0.6 | 0.9 |
| ci_kill_p50_late | 0.7499 | 0.1501 | 0.5959 | 0.9 |
| ci_kill_p50_delta | -0.0001151 | 0.000681 | -0.004144 | 0 |
| ci_kill_p50_net_change | -0.0003891 | 0.002302 | -0.01401 | 0 |
| ci_kill_mean_initial | 0.75 | 0.15 | 0.6 | 0.9 |
| ci_kill_mean_final | 0.7496 | 0.1504 | 0.5886 | 0.9034 |
| ci_kill_mean_net_change | -0.00036 | 0.002311 | -0.01138 | 0.003421 |
| post_fixation_observations | 600 | 0 | 600 | 600 |
| ci_kill_p50_at_fixation | 0.75 | 0.15 | 0.6 | 0.9 |
| ci_kill_p50_post_change | -0.0003891 | 0.002302 | -0.01401 | 0 |
| ci_kill_p50_post_slope_per_100d | -6.495e-05 | 0.0003843 | -0.002338 | 0 |
| ci_kill_mean_at_fixation | 0.7501 | 0.15 | 0.5988 | 0.9009 |
| ci_kill_mean_post_final | 0.7496 | 0.1504 | 0.5886 | 0.9034 |
| ci_kill_mean_post_change | -0.0004369 | 0.002442 | -0.01088 | 0.004007 |
| ci_kill_mean_post_slope_per_100d | -7.294e-05 | 0.0004077 | -0.001816 | 0.000669 |
| effective_ci_mean_at_fixation | 0.7484 | 0.151 | 0.5798 | 0.9004 |
| effective_ci_mean_post_final | 0.7438 | 0.1504 | 0.5699 | 0.9 |
| effective_ci_mean_post_change | -0.004505 | 0.00667 | -0.02229 | 0.003833 |
