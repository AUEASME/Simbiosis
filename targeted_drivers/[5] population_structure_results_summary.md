# Q5: How do CI parameters alter population and spatial structure?

Open question 5 asks how CI perturbations change insect population structure, whether infected populations are replaced, whether regions are wiped out, and how infections affect fecundity, reproduction and carrying capacity. This summary highlights extinction/eradication, final census relative to carrying capacity, occupied and infected cell fractions, minimum occupancy, reproduction and culling totals, and local relatedness. This driver uses one strain; strain replacement is addressed by the Q3 driver.

## Headline population outcomes

| Metric                                       | Value     |
| -------------------------------------------- | --------- |
| Runs                                         | 96        |
| Fixation rate (%)                            | 22.92     |
| Eradication rate (%)                         | 40.62     |
| Day-limit rate (%)                           | 36.46     |
| Mean final prevalence                        | 0.4436    |
| Mean final population size                   | 249.6     |
| Mean final census / carrying capacity (%)    | 20.8      |
| Mean census / carrying capacity over run (%) | 28.06     |
| Mean final occupied cells (%)                | 52.41     |
| Mean final empty cells (%)                   | 47.59     |
| Mean minimum occupied cells                  | 51.9      |
| Mean minimum census                          | 221.6     |
| Mean final infected cells (%)                | 37.4      |
| Mean infected cells over run (%)             | 50.27     |
| Mean cell prevalence                         | 0.3306    |
| Mean total eggs laid                         | 1.201e+05 |
| Mean total births                            | 1.127e+05 |
| Mean total natural deaths                    | 4621      |
| Mean total culled                            | 1.09e+05  |
| Mean total bottleneck losses                 | 0         |
| Mean effective female population size        | 164.7     |
| Mean final local relatedness                 | 0.5       |
| Mean migration distance                      | 0.2319    |

### By CI kill rate

| ci_kill_rate | n   | Fixed % | Eradicated % | Final prevalence | Final pop/cap % | Mean pop/cap % | Final occupied % | Min occupied cells | Final infected cells % | Mean infected cells % | Cell prevalence | Births    | Culled    | Relatedness |
| ------------ | --- | ------- | ------------ | ---------------- | --------------- | -------------- | ---------------- | ------------------ | ---------------------- | --------------------- | --------------- | --------- | --------- | ----------- |
| 0.3          | 32  | 12.5    | 37.5         | 0.3809           | 21.46           | 28.55          | 51.72            | 51.31              | 34.28                  | 47.87                 | 0.2905          | 1.337e+05 | 1.296e+05 | 0.5         |
| 0.7          | 32  | 25      | 40.62        | 0.4369           | 20.79           | 28.08          | 52.91            | 52.38              | 36.06                  | 48.9                  | 0.3322          | 1.182e+05 | 1.142e+05 | 0.5         |
| 0.95         | 32  | 31.25   | 43.75        | 0.5129           | 20.16           | 27.56          | 52.59            | 52                 | 41.84                  | 54.05                 | 0.369           | 8.614e+04 | 8.325e+04 | 0.5         |

### By CI model

| ci_model | n   | Fixed % | Eradicated % | Final prevalence | Final pop/cap % | Mean pop/cap % | Final occupied % | Min occupied cells | Final infected cells % | Mean infected cells % | Cell prevalence | Births    | Culled    | Relatedness |
| -------- | --- | ------- | ------------ | ---------------- | --------------- | -------------- | ---------------- | ------------------ | ---------------------- | --------------------- | --------------- | --------- | --------- | ----------- |
| 2x1      | 48  | 18.75   | 43.75        | 0.4066           | 20.91           | 28.22          | 52.27            | 51.81              | 37.15                  | 50.43                 | 0.3196          | 1.146e+05 | 1.109e+05 | 0.5         |
| ta       | 48  | 27.08   | 37.5         | 0.4805           | 20.7            | 27.9           | 52.54            | 51.98              | 37.65                  | 50.12                 | 0.3415          | 1.108e+05 | 1.071e+05 | 0.5         |

### By metabolic cost

| metabolic_cost | n   | Fixed % | Eradicated % | Final prevalence | Final pop/cap % | Mean pop/cap % | Final occupied % | Min occupied cells | Final infected cells % | Mean infected cells % | Cell prevalence | Births    | Culled    | Relatedness |
| -------------- | --- | ------- | ------------ | ---------------- | --------------- | -------------- | ---------------- | ------------------ | ---------------------- | --------------------- | --------------- | --------- | --------- | ----------- |
| 0              | 48  | 29.17   | 35.42        | 0.5179           | 20.57           | 27.87          | 51.98            | 51.42              | 39.46                  | 51.83                 | 0.356           | 1.103e+05 | 1.067e+05 | 0.5         |
| 0.05           | 48  | 16.67   | 45.83        | 0.3692           | 21.03           | 28.26          | 52.83            | 52.38              | 35.33                  | 48.72                 | 0.3051          | 1.151e+05 | 1.113e+05 | 0.5         |

### By migration rate

| migration_rate | n   | Fixed % | Eradicated % | Final prevalence | Final pop/cap % | Mean pop/cap % | Final occupied % | Min occupied cells | Final infected cells % | Mean infected cells % | Cell prevalence | Births    | Culled    | Relatedness |
| -------------- | --- | ------- | ------------ | ---------------- | --------------- | -------------- | ---------------- | ------------------ | ---------------------- | --------------------- | --------------- | --------- | --------- | ----------- |
| 0.15           | 48  | 18.75   | 81.25        | 0.4035           | 0.441           | 13.61          | 4.833            | 4.792              | 0.375                  | 24.9                  | 0.2853          | 8728      | 8459      | 0           |
| 1              | 48  | 27.08   | 0            | 0.4836           | 41.17           | 42.51          | 99.98            | 99                 | 74.42                  | 75.64                 | 0.3758          | 2.166e+05 | 2.096e+05 | 1           |

### By host antidote rate

| host_antidote_rate | n   | Fixed % | Eradicated % | Final prevalence | Final pop/cap % | Mean pop/cap % | Final occupied % | Min occupied cells | Final infected cells % | Mean infected cells % | Cell prevalence | Births    | Culled    | Relatedness |
| ------------------ | --- | ------- | ------------ | ---------------- | --------------- | -------------- | ---------------- | ------------------ | ---------------------- | --------------------- | --------------- | --------- | --------- | ----------- |
| 0                  | 48  | 37.5    | 39.58        | 0.5782           | 21.69           | 28.7           | 51.38            | 50.98              | 43.88                  | 54.22                 | 0.3871          | 1.037e+05 | 1.002e+05 | 0.5         |
| 0.2                | 48  | 8.333   | 41.67        | 0.3089           | 19.92           | 27.43          | 53.44            | 52.81              | 30.92                  | 46.32                 | 0.274           | 1.216e+05 | 1.178e+05 | 0.5         |

## Complete numeric metric means

| Metric                             |      Mean |       Std |       Min |       Max |
| ---------------------------------- | --------: | --------: | --------: | --------: |
| sim_day                            |     422.2 |       150 |       195 |       600 |
| final_prevalence                   |    0.4436 |    0.3417 |   0.01119 |         1 |
| fixed                              |    0.2292 |    0.4203 |         0 |         1 |
| fixation_reached_day               |     369.1 |     104.1 |       261 |       599 |
| final_population_size              |     249.6 |     247.4 |         1 |       622 |
| mean_migration_distance            |    0.2319 |   0.04643 |     0.156 |    0.3957 |
| final_ci_kill_p50                  |      0.65 |    0.2677 |       0.3 |      0.95 |
| final_effective_ci_p50             |      0.65 |    0.2677 |       0.3 |      0.95 |
| initial_ci_kill_p50                |      0.65 |    0.2677 |       0.3 |      0.95 |
| mean_intact_modules_final          |         1 |         0 |         1 |         1 |
| mean_distinct_systems_final        |         1 |         0 |         1 |         1 |
| multi_system_host_fraction_final   |         0 |         0 |         0 |         0 |
| mean_host_antidote_alleles_final   |    0.3772 |    0.4467 |         0 |         1 |
| multi_antidote_host_fraction_final |         0 |         0 |         0 |         0 |
| host_antidote_capture_events       |         0 |         0 |         0 |         0 |
| strain_module_transfer_events      |         0 |         0 |         0 |         0 |
| lgt_events                         |         0 |         0 |         0 |         0 |
| horizontal_transfer_events         |         0 |         0 |         0 |         0 |
| ci_loss_events                     |         0 |         0 |         0 |         0 |
| recruitment_events                 |         0 |         0 |         0 |         0 |
| introduction_count                 |         0 |         0 |         0 |         0 |
| occupied_cells_final               |     52.41 |     47.76 |         1 |       100 |
| infected_cells_final               |      37.4 |     41.75 |         0 |       100 |
| empty_cells_final                  |     47.59 |     47.76 |         0 |        99 |
| mean_cell_prevalence_final         |    0.3363 |    0.4027 |         0 |         1 |
| census_final_spatial               |     249.6 |     247.4 |         1 |       622 |
| mean_census                        |     336.7 |     177.5 |     118.9 |     634.5 |
| min_census                         |     221.6 |       220 |         1 |       573 |
| mean_occupied_cells                |     77.13 |     23.24 |      35.8 |       100 |
| min_occupied_cells                 |      51.9 |     47.29 |         1 |       100 |
| mean_infected_cells                |     50.27 |     28.43 |     15.06 |     96.74 |
| max_infected_cells                 |     98.11 |     1.567 |        93 |       100 |
| mean_cell_prevalence               |    0.3306 |    0.1569 |   0.09044 |    0.7006 |
| total_eggs_laid                    | 1.201e+05 | 1.191e+05 |      5988 |  3.49e+05 |
| total_births                       | 1.127e+05 | 1.138e+05 |      4692 | 3.246e+05 |
| total_natural_deaths               |      4621 |      3391 |      1349 | 1.051e+04 |
| total_culled                       |  1.09e+05 | 1.102e+05 |      4459 | 3.147e+05 |
| total_bottleneck_losses            |         0 |         0 |         0 |         0 |
| population_fraction_of_capacity    |     0.208 |    0.2062 | 0.0008333 |    0.5183 |
| mean_census_fraction_of_capacity   |    0.2806 |    0.1479 |   0.09904 |    0.5288 |
| final_occupied_cell_fraction       |    0.5241 |    0.4776 |      0.01 |         1 |
| final_empty_cell_fraction          |    0.4759 |    0.4776 |         0 |      0.99 |
| final_infected_cell_fraction       |     0.374 |    0.4175 |         0 |         1 |
| mean_infected_cell_fraction        |    0.5027 |    0.2843 |    0.1506 |    0.9674 |
| combo_id                           |      23.5 |     13.85 |         0 |        47 |
| seed                               | 1.024e+04 |     138.5 |     1e+04 | 1.047e+04 |
| ci_kill_rate                       |      0.65 |    0.2677 |       0.3 |      0.95 |
| ci_rescue_rate                     |         1 |         0 |         1 |         1 |
| ci_loss_rate                       |         0 |         0 |         0 |         0 |
| metabolic_cost                     |     0.025 |     0.025 |         0 |      0.05 |
| ci_strength_cost                   |         0 |         0 |         0 |         0 |
| relative_fecundity                 |         1 |         0 |         1 |         1 |
| relative_survival                  |         1 |         0 |         1 |         1 |
| migration_rate                     |     0.575 |     0.425 |      0.15 |         1 |
| elevation_traversal_probability    |      0.25 |         0 |      0.25 |      0.25 |
| bottleneck_survival                |         1 |         0 |         1 |         1 |
| initial_prevalence                 |      0.25 |         0 |      0.25 |      0.25 |
| host_antidote_rate                 |       0.1 |       0.1 |         0 |       0.2 |
| host_antidote_carrier_fraction     |    0.3772 |    0.4467 |         0 |         1 |
| local_relatedness_final            |       0.5 |       0.5 |         0 |         1 |
| effective_female_population_size   |     164.7 |     137.8 |      8.29 |     369.6 |
