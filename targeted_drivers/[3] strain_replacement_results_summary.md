# Q3: Can novel CI systems emerge and take over residents?

Open question 3 asks whether we can model sweeps of new CI systems. This summary follows a rare, distinct-specificity invader introduced into uninfected hosts: whether it establishes, crosses 50% and 95%, drives the resident extinct, coexists, or disappears, and how those outcomes depend on introduction timing/fraction, CI strength, resident prevalence, cost, transmission and migration.

## Headline outcomes
| Metric | Value |
| --- | --- |
| Runs | 1024 |
| Runs with successful introduction (%) | 100 |
| Invader established at end (%) | 25.68 |
| Invader crossed 50% (%) | 5.859 |
| Invader crossed 95% (%) | 1.855 |
| Full replacement (%) | 0.9766 |
| Resident extinct (%) | 42.87 |
| Both strains present at end (%) | 17.97 |
| Mean invader final frequency (%) | 4.378 |
| Mean resident final frequency (%) | 28.07 |
| Mean time to 50% (days, reached runs) | 423.1 |
| Mean time to 95% (days, reached runs) | 473.1 |
| Mean coinfection final (%) | 0 |
| Mean final prevalence | 0.3777 |

## Final competition outcomes
| Outcome | Runs | % of runs |
| --- | --- | --- |
| Takeover: invader ≥95%, resident extinct | 10 | 0.9766 |
| Invader ≥95%, resident still present | 9 | 0.8789 |
| Coexistence (both present, invader <95%) | 181 | 17.68 |
| Invader present only (<95%) | 69 | 6.738 |
| Resident only | 365 | 35.64 |
| No carriers / empty final population | 390 | 38.09 |

### By invader CI kill rate
| invader_kill | n | Established % | Reached ≥50% % | Reached ≥95% % | Full replacement % | Resident extinct % | Both strains present % | Invader final % | Resident final % | Time to 50% (days) | Time to 95% (days) | Coinfection final % | Final prevalence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.4 | 512 | 25.2 | 2.539 | 0.1953 | 0 | 43.16 | 17.38 | 2.123 | 27.31 | 414.7 | 422 | 0 | 0.3356 |
| 0.95 | 512 | 26.17 | 9.18 | 3.516 | 1.953 | 42.58 | 18.55 | 6.633 | 28.82 | 425.4 | 475.9 | 0 | 0.4199 |

### By resident CI kill rate
| resident_kill | n | Established % | Reached ≥50% % | Reached ≥95% % | Full replacement % | Resident extinct % | Both strains present % | Invader final % | Resident final % | Time to 50% (days) | Time to 95% (days) | Coinfection final % | Final prevalence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.4 | 512 | 27.93 | 5.859 | 1.562 | 0.9766 | 46.09 | 19.14 | 4.629 | 17.04 | 428.6 | 460.8 | 0 | 0.2473 |
| 0.9 | 512 | 23.44 | 5.859 | 2.148 | 0.9766 | 39.65 | 16.8 | 4.127 | 39.09 | 417.5 | 482.1 | 0 | 0.5081 |

### By invader introduction fraction
| invader_fraction | n | Established % | Reached ≥50% % | Reached ≥95% % | Full replacement % | Resident extinct % | Both strains present % | Invader final % | Resident final % | Time to 50% (days) | Time to 95% (days) | Coinfection final % | Final prevalence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.02 | 512 | 11.33 | 1.758 | 0.7812 | 0.5859 | 45.12 | 7.422 | 1.536 | 27.07 | 451 | 485 | 0 | 0.3347 |
| 0.1 | 512 | 40.04 | 9.961 | 2.93 | 1.367 | 40.62 | 28.52 | 7.22 | 29.06 | 418.1 | 469.9 | 0 | 0.4208 |

### By invader introduction day
| intro_day | n | Established % | Reached ≥50% % | Reached ≥95% % | Full replacement % | Resident extinct % | Both strains present % | Invader final % | Resident final % | Time to 50% (days) | Time to 95% (days) | Coinfection final % | Final prevalence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 512 | 26.37 | 7.031 | 2.344 | 1.367 | 43.36 | 18.16 | 4.821 | 27.66 | 421.5 | 452.8 | 0 | 0.3805 |
| 100 | 512 | 25 | 4.688 | 1.367 | 0.5859 | 42.38 | 17.77 | 3.936 | 28.47 | 425.4 | 507.9 | 0 | 0.3749 |

### By resident initial prevalence
| resident_prevalence | n | Established % | Reached ≥50% % | Reached ≥95% % | Full replacement % | Resident extinct % | Both strains present % | Invader final % | Resident final % | Time to 50% (days) | Time to 95% (days) | Coinfection final % | Final prevalence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.05 | 512 | 31.84 | 8.203 | 2.93 | 1.758 | 64.84 | 17.58 | 7.055 | 6.848 | 425.9 | 465.1 | 0 | 0.1579 |
| 0.3 | 512 | 19.53 | 3.516 | 0.7812 | 0.1953 | 20.9 | 18.36 | 1.701 | 49.28 | 416.6 | 503.2 | 0 | 0.5976 |

### By invader metabolic cost
| invader_cost | n | Established % | Reached ≥50% % | Reached ≥95% % | Full replacement % | Resident extinct % | Both strains present % | Invader final % | Resident final % | Time to 50% (days) | Time to 95% (days) | Coinfection final % | Final prevalence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 512 | 27.34 | 6.641 | 2.148 | 1.758 | 43.95 | 18.95 | 5.494 | 28.76 | 418.9 | 450.5 | 0 | 0.3863 |
| 0.05 | 512 | 24.02 | 5.078 | 1.562 | 0.1953 | 41.8 | 16.99 | 3.263 | 27.37 | 428.6 | 504.2 | 0 | 0.3692 |

### By invader relative fecundity
| invader_fecundity | n | Established % | Reached ≥50% % | Reached ≥95% % | Full replacement % | Resident extinct % | Both strains present % | Invader final % | Resident final % | Time to 50% (days) | Time to 95% (days) | Coinfection final % | Final prevalence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.95 | 512 | 26.76 | 4.688 | 1.758 | 1.172 | 44.14 | 18.95 | 3.725 | 27.87 | 387.2 | 463.9 | 0 | 0.3671 |
| 1 | 512 | 24.61 | 7.031 | 1.953 | 0.7812 | 41.6 | 16.99 | 5.032 | 28.26 | 446.9 | 481.4 | 0 | 0.3883 |

### By invader maternal transmission
| invader_transmission | n | Established % | Reached ≥50% % | Reached ≥95% % | Full replacement % | Resident extinct % | Both strains present % | Invader final % | Resident final % | Time to 50% (days) | Time to 95% (days) | Coinfection final % | Final prevalence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.95 | 512 | 23.44 | 5.664 | 2.148 | 1.367 | 45.31 | 15.23 | 3.929 | 28 | 398.1 | 452.5 | 0 | 0.371 |
| 0.99 | 512 | 27.93 | 6.055 | 1.562 | 0.5859 | 40.43 | 20.7 | 4.828 | 28.13 | 446.4 | 501.4 | 0 | 0.3845 |

### By migration rate
| migration_rate | n | Established % | Reached ≥50% % | Reached ≥95% % | Full replacement % | Resident extinct % | Both strains present % | Invader final % | Resident final % | Time to 50% (days) | Time to 95% (days) | Coinfection final % | Final prevalence |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.2 | 512 | 10.35 | 7.812 | 2.539 | 1.367 | 64.84 | 3.516 | 3.195 | 15.87 | 395.1 | 463.4 | 0 | 0.2979 |
| 1 | 512 | 41.02 | 3.906 | 1.172 | 0.5859 | 20.9 | 32.42 | 5.561 | 40.26 | 479.1 | 494.2 | 0 | 0.4575 |

## Complete numeric metric means

| Metric | Mean | Std | Min | Max |
| --- | ---: | ---: | ---: | ---: |
| sim_day | 522.2 | 122.4 | 130 | 600 |
| final_prevalence | 0.3777 | 0.4079 | 0.0008432 | 1 |
| fixed | 0.2168 | 0.4121 | 0 | 1 |
| fixation_reached_day | 400.3 | 102.4 | 212 | 597 |
| final_population_size | 531.7 | 448.2 | 0 | 1272 |
| mean_migration_distance | 0.2731 | 0.04906 | 0.1643 | 0.5022 |
| final_ci_kill_p50 | 0.6685 | 0.2567 | 0.4 | 0.95 |
| final_effective_ci_p50 | 0.6685 | 0.2567 | 0.4 | 0.95 |
| initial_ci_kill_p50 | 0.6531 | 0.2534 | 0.4 | 0.95 |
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
| introduction_count | 72.44 | 72.62 | 3 | 222 |
| occupied_cells_final | 0 | 0 | 0 | 0 |
| infected_cells_final | 0 | 0 | 0 | 0 |
| empty_cells_final | 0 | 0 | 0 | 0 |
| mean_cell_prevalence_final | 0 | 0 | 0 | 0 |
| census_final_spatial | 0 | 0 | 0 | 0 |
| combo_id | 255.5 | 147.8 | 0 | 511 |
| seed | 1.156e+04 | 1478 | 9000 | 1.411e+04 |
| resident_kill | 0.65 | 0.25 | 0.4 | 0.9 |
| invader_kill | 0.675 | 0.275 | 0.4 | 0.95 |
| resident_prevalence | 0.175 | 0.125 | 0.05 | 0.3 |
| invader_fraction | 0.06 | 0.04 | 0.02 | 0.1 |
| invader_cost | 0.025 | 0.025 | 0 | 0.05 |
| invader_fecundity | 0.975 | 0.025 | 0.95 | 1 |
| invader_transmission | 0.97 | 0.02 | 0.95 | 0.99 |
| intro_day | 50 | 50 | 0 | 100 |
| migration_rate | 0.6 | 0.4 | 0.2 | 1 |
| invader_final_frequency | 0.04378 | 0.1512 | 0 | 1 |
| resident_final_frequency | 0.2807 | 0.392 | 0 | 1 |
| invader_final_carriers | 28.8 | 113.8 | 0 | 1214 |
| resident_final_carriers | 200.8 | 344 | 0 | 1256 |
| invader_time_to_50 | 423.1 | 106.3 | 184 | 597 |
| invader_time_to_95 | 473.1 | 78.31 | 327 | 572 |
| invader_fixed | 0.01855 | 0.1349 | 0 | 1 |
| resident_extinct | 0.4287 | 0.4949 | 0 | 1 |
| coinfection_final | 0 | 0 | 0 | 0 |
