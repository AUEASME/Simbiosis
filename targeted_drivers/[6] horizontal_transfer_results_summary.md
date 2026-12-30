# Q6: How does horizontal toxin-antitoxin transfer affect CI and populations?

Open question 6 asks whether we can model horizontal transfer of toxin-antitoxin genes into host genomes and how it affects CI and population structure. This summary reports host chromosomal antidote capture and intact strain-module transfer separately, tracks the spread of host-encoded antidotes and co-infection, and compares final CI strength, prevalence/fixation, population size/carrying capacity, cell occupancy/prevalence and local relatedness. A rate of -1 for capture or module transfer means the driver used --lgt-rate for that process; non-negative values isolate the two mechanisms.

## Headline outcomes

| Metric                                  | Value     |
| --------------------------------------- | --------- |
| Runs                                    | 24        |
| Runs with host-antidote capture (%)     | 66.67     |
| Runs with strain-module transfer (%)    | 66.67     |
| Runs with horizontal transmission (%)   | 0         |
| Runs with host-antidote carriers (%)    | 79.17     |
| Mean host-antidote capture events       | 194.9     |
| Mean strain-module transfer events      | 636.4     |
| Mean total LGT events                   | 831.3     |
| Mean horizontal transmission events     | 0         |
| Mean host-antidote carrier fraction (%) | 78.49     |
| Mean hosts with ≥2 antidotes (%)        | 22.98     |
| Mean host-antidote alleles per host     | 1.015     |
| Mean capture share of LGT events (%)    | 21.47     |
| Mean co-infection final (%)             | 49.85     |
| Mean final prevalence                   | 0.6523    |
| Fixation rate (%)                       | 25        |
| Eradication rate (%)                    | 4.167     |
| Mean final CI kill P50                  | 0.8875    |
| Mean final effective CI P50             | 0.9203    |
| Mean final population size              | 345.6     |
| Mean final pop/cap (%)                  | 28.8      |
| Mean final occupied cells (%)           | 94.71     |
| Mean final infected cells (%)           | 75.54     |
| Mean infected cells over run (%)        | 76.48     |
| Mean cell prevalence                    | 0.5121    |
| Mean total births                       | 1.135e+05 |
| Mean total natural deaths               | 5687      |
| Mean total culled                       | 1.087e+05 |
| Mean final local relatedness            | 0.9724    |
| Mean migration distance                 | 0.2609    |

### By LGT rate: transfer and capture activity

| lgt_rate | n   | Capture runs % | Transfer runs % | Capture events | Transfer events | Horizontal events | Antidote carriers % | Multi-antidote hosts % | Antidote alleles | Capture share of LGT % | Coinfection final % |
| -------- | --- | -------------- | --------------- | -------------- | --------------- | ----------------- | ------------------- | ---------------------- | ---------------- | ---------------------- | ------------------- |
| 0        | 8   | 0              | 0               | 0              | 0               | 0                 | 50                  | 0                      | 0.5              | 0                      | 55.18               |
| 0.001    | 8   | 100            | 100             | 71.75          | 113.9           | 0                 | 85.48               | 5.959                  | 0.9144           | 40.32                  | 44.5                |
| 0.01     | 8   | 100            | 100             | 512.9          | 1795            | 0                 | 100                 | 62.98                  | 1.63             | 24.1                   | 49.87               |

### By LGT rate: CI and population consequences

| lgt_rate | n   | Fixed % | Final prevalence | Final CI kill P50 | Final effective CI P50 | Final pop/cap % | Final occupied % | Final infected cells % | Mean cell prevalence | Mean births | Relatedness |
| -------- | --- | ------- | ---------------- | ----------------- | ---------------------- | --------------- | ---------------- | ---------------------- | -------------------- | ----------- | ----------- |
| 0        | 8   | 50      | 0.7007           | 0.9               | 0.9                    | 29.59           | 98.88            | 78.12                  | 0.4763               | 1.03e+05    | 1.54        |
| 0.001    | 8   | 12.5    | 0.5606           | 0.8625            | 0.8625                 | 26.64           | 85.88            | 67.62                  | 0.4538               | 1.109e+05   | 0.9194      |
| 0.01     | 8   | 12.5    | 0.6955           | 0.9               | 0.9983                 | 30.18           | 99.38            | 80.88                  | 0.6061               | 1.267e+05   | 0.4579      |

### By host antidote seeding rate: transfer and capture activity

| host_antidote_rate | n   | Capture runs % | Transfer runs % | Capture events | Transfer events | Horizontal events | Antidote carriers % | Multi-antidote hosts % | Antidote alleles | Capture share of LGT % | Coinfection final % |
| ------------------ | --- | -------------- | --------------- | -------------- | --------------- | ----------------- | ------------------- | ---------------------- | ---------------- | ---------------------- | ------------------- |
| 0                  | 12  | 66.67          | 66.67           | 197.3          | 688.6           | 0                 | 56.98               | 28.4                   | 0.8539           | 21.4                   | 67.22               |
| 0.1                | 12  | 66.67          | 66.67           | 192.4          | 584.2           | 0                 | 100                 | 17.55                  | 1.176            | 21.54                  | 32.49               |

### By host antidote seeding rate: CI and population consequences

| host_antidote_rate | n   | Fixed % | Final prevalence | Final CI kill P50 | Final effective CI P50 | Final pop/cap % | Final occupied % | Final infected cells % | Mean cell prevalence | Mean births | Relatedness |
| ------------------ | --- | ------- | ---------------- | ----------------- | ---------------------- | --------------- | ---------------- | ---------------------- | -------------------- | ----------- | ----------- |
| 0                  | 12  | 50      | 0.8578           | 0.8937            | 0.9269                 | 28.22           | 91.33            | 89.5                   | 0.6037               | 9.231e+04   | 1.041       |
| 0.1                | 12  | 0       | 0.4467           | 0.8812            | 0.9137                 | 29.39           | 98.08            | 61.58                  | 0.4204               | 1.347e+05   | 0.904       |

### By migration rate: transfer and capture activity

| migration_rate | n   | Capture runs % | Transfer runs % | Capture events | Transfer events | Horizontal events | Antidote carriers % | Multi-antidote hosts % | Antidote alleles | Capture share of LGT % | Coinfection final % |
| -------------- | --- | -------------- | --------------- | -------------- | --------------- | ----------------- | ------------------- | ---------------------- | ---------------- | ---------------------- | ------------------- |
| 0.5            | 12  | 66.67          | 66.67           | 125.3          | 348.2           | 0                 | 75                  | 16.99                  | 0.9199           | 22.88                  | 37.85               |
| 1              | 12  | 66.67          | 66.67           | 264.4          | 924.6           | 0                 | 81.98               | 28.97                  | 1.11             | 20.06                  | 61.86               |

### By migration rate: CI and population consequences

| migration_rate | n   | Fixed % | Final prevalence | Final CI kill P50 | Final effective CI P50 | Final pop/cap % | Final occupied % | Final infected cells % | Mean cell prevalence | Mean births | Relatedness |
| -------------- | --- | ------- | ---------------- | ----------------- | ---------------------- | --------------- | ---------------- | ---------------------- | -------------------- | ----------- | ----------- |
| 0.5            | 12  | 16.67   | 0.5136           | 0.8875            | 0.9199                 | 18.85           | 89.75            | 57.5                   | 0.4581               | 6.001e+04   | 0.8912      |
| 1              | 12  | 33.33   | 0.7909           | 0.8875            | 0.9207                 | 38.76           | 99.67            | 93.58                  | 0.566                | 1.67e+05    | 1.054       |

## Complete numeric metric means

| Metric                             |      Mean |       Std |       Min |       Max |
| ---------------------------------- | --------: | --------: | --------: | --------: |
| sim_day                            |     535.8 |     108.2 |       231 |       600 |
| final_prevalence                   |    0.6523 |    0.3431 |    0.0438 |    0.9981 |
| fixed                              |      0.25 |     0.433 |         0 |         1 |
| fixation_reached_day               |     376.2 |      81.5 |       231 |       473 |
| final_population_size              |     345.6 |     138.9 |         6 |       562 |
| mean_migration_distance            |    0.2609 |   0.05562 |     0.206 |    0.4564 |
| final_ci_kill_p50                  |    0.8875 |   0.03536 |      0.75 |       0.9 |
| final_effective_ci_p50             |    0.9203 |   0.06497 |      0.75 |         1 |
| initial_ci_kill_p50                |     0.825 |         0 |     0.825 |     0.825 |
| mean_intact_modules_final          |     3.431 |     2.524 |         1 |     10.83 |
| mean_distinct_systems_final        |     1.819 |    0.2602 |         1 |         2 |
| multi_system_host_fraction_final   |    0.8195 |    0.2602 |         0 |         1 |
| mean_host_antidote_alleles_final   |     1.015 |    0.6124 |         0 |     1.937 |
| multi_antidote_host_fraction_final |    0.2298 |    0.3374 |         0 |    0.9372 |
| host_antidote_capture_events       |     194.9 |     258.4 |         0 |       813 |
| strain_module_transfer_events      |     636.4 |     966.2 |         0 |      2742 |
| lgt_events                         |     831.3 |      1218 |         0 |      3488 |
| horizontal_transfer_events         |         0 |         0 |         0 |         0 |
| ci_loss_events                     |         0 |         0 |         0 |         0 |
| recruitment_events                 |         0 |         0 |         0 |         0 |
| introduction_count                 |         0 |         0 |         0 |         0 |
| occupied_cells_final               |     94.71 |     18.73 |         6 |       100 |
| infected_cells_final               |     75.54 |     35.59 |         0 |       100 |
| empty_cells_final                  |     5.292 |     18.73 |         0 |        94 |
| mean_cell_prevalence_final         |    0.6426 |    0.3565 |         0 |     0.998 |
| census_final_spatial               |     345.6 |     138.9 |         6 |       562 |
| strain_1_frequency                 |    0.4372 |    0.3582 |   0.03623 |    0.9642 |
| strain_1_carriers                  |     167.1 |     152.5 |         5 |       489 |
| strain_2_frequency                 |    0.4538 |    0.3235 |  0.002247 |    0.9609 |
| strain_2_carriers                  |     172.7 |     143.1 |         1 |       485 |
| mean_census                        |     379.5 |     107.5 |     199.5 |     553.4 |
| mean_occupied_cells                |     97.88 |     5.277 |     73.62 |       100 |
| min_occupied_cells                 |     91.33 |     18.48 |         6 |       100 |
| population_fraction_of_capacity    |     0.288 |    0.1158 |     0.005 |    0.4683 |
| final_occupied_cell_fraction       |    0.9471 |    0.1873 |      0.06 |         1 |
| final_infected_cell_fraction       |    0.7554 |    0.3559 |         0 |         1 |
| mean_infected_cell_fraction        |    0.7648 |    0.1935 |    0.2205 |    0.9672 |
| mean_cell_prevalence               |    0.5121 |    0.1798 |    0.1504 |    0.8135 |
| total_eggs_laid                    | 1.308e+05 | 7.343e+04 | 2.995e+04 | 2.696e+05 |
| total_births                       | 1.135e+05 | 6.697e+04 | 2.566e+04 | 2.423e+05 |
| total_natural_deaths               |      5687 |      1928 |      2357 |      9255 |
| total_culled                       | 1.087e+05 |   6.5e+04 |  2.45e+04 | 2.337e+05 |
| total_bottleneck_losses            |         0 |         0 |         0 |         0 |
| combo_id                           |       5.5 |     3.452 |         0 |        11 |
| seed                               | 1.106e+04 |     34.52 |   1.1e+04 | 1.111e+04 |
| lgt_rate                           |  0.003667 |  0.004497 |         0 |      0.01 |
| host_antidote_capture_rate         |        -1 |         0 |        -1 |        -1 |
| strain_module_transfer_rate        |        -1 |         0 |        -1 |        -1 |
| horizontal_transmission_rate       |         0 |         0 |         0 |         0 |
| host_antidote_rate                 |      0.05 |      0.05 |         0 |       0.1 |
| migration_rate                     |      0.75 |      0.25 |       0.5 |         1 |
| initial_prevalence                 |      0.25 |         0 |      0.25 |      0.25 |
| host_antidote_carrier_fraction     |    0.7849 |    0.4039 |         0 |         1 |
| coinfection_fraction_final         |    0.4985 |    0.3086 |         0 |    0.9461 |
| local_relatedness_final            |    0.9724 |    0.6124 |         0 |      1.99 |
| capture_event_fraction             |    0.2147 |    0.1709 |         0 |       0.5 |
