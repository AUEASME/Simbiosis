# Q2: How do multiple distinct TA systems arise and persist?

Open question 2 asks how a single genome can carry 2–3 diverse TA systems if they are not selected for. This summary distinguishes module copies from distinct intact systems, reports whether individual hosts carry multiple systems, and breaks down repertoire retention and rearrangement by starting multiplicity, amplification, mutation, duplication, recombination, deletion, CI loss and antitoxin loss.

## Headline outcomes

| Metric                                        | Value  |
| --------------------------------------------- | ------ |
| Runs                                          | 192    |
| Fixation rate (%)                             | 99.48  |
| Eradication rate (%)                          | 0      |
| Mean final prevalence                         | 0.9887 |
| Mean modules per strain (final)               | 2.003  |
| Mean intact modules per host (final)          | 2.003  |
| Mean distinct intact systems per host (final) | 1.988  |
| Mean multi-system host fraction (final, %)    | 66.25  |
| Runs with any multi-system host (%)           | 73.96  |
| Mean distinct toxin variants (final)          | 2.948  |
| Mean registered intact modules                | 1821   |
| Mean registered rescue-only modules           | 0      |
| Mean registered orphan-toxin modules          | 0      |
| Mean registered pseudogene modules            | 0      |
| Mean module activity                          | 1      |
| Mean duplication events                       | 50.3   |
| Mean recombination events                     | 24     |
| Mean deletion events                          | 0      |
| Mean antitoxin-loss events                    | 0      |
| Mean CI-loss events                           | 0      |

### By starting toxin-antitoxin pairs

| toxin_pairs | n   | Fixed % | Final prevalence | Modules/strain final | Intact modules/host | Distinct systems/host | Multi-system hosts % | Distinct toxin variants | Duplication events | Recombination events | Deletion events | Antitoxin-loss events |
| ----------- | --- | ------- | ---------------- | -------------------- | ------------------- | --------------------- | -------------------- | ----------------------- | ------------------ | -------------------- | --------------- | --------------------- |
| 1           | 64  | 98.44   | 0.9802           | 1.003                | 1.003               | 1.003                 | 0.3272               | 1.984                   | 62.67              | 0.01562              | 0               | 0                     |
| 2           | 64  | 100     | 0.993            | 2.002                | 2.002               | 1.986                 | 98.44                | 2.859                   | 45.33              | 36.92                | 0               | 0                     |
| 3           | 64  | 100     | 0.993            | 3.004                | 3.004               | 2.973                 | 100                  | 4                       | 42.91              | 35.06                | 0               | 0                     |

### By starting module copy number

| module_copies | n   | Fixed % | Final prevalence | Modules/strain final | Intact modules/host | Distinct systems/host | Multi-system hosts % | Distinct toxin variants | Duplication events | Recombination events | Deletion events | Antitoxin-loss events |
| ------------- | --- | ------- | ---------------- | -------------------- | ------------------- | --------------------- | -------------------- | ----------------------- | ------------------ | -------------------- | --------------- | --------------------- |
| 1             | 96  | 98.96   | 0.9843           | 2                    | 2                   | 1.979                 | 66.67                | 2.979                   | 53.86              | 23.99                | 0               | 0                     |
| 2             | 96  | 100     | 0.9931           | 2.006                | 2.006               | 1.996                 | 65.84                | 2.917                   | 46.74              | 24.01                | 0               | 0                     |

### By mutation rate

| mutation_rate | n   | Fixed % | Final prevalence | Modules/strain final | Intact modules/host | Distinct systems/host | Multi-system hosts % | Distinct toxin variants | Duplication events | Recombination events | Deletion events | Antitoxin-loss events |
| ------------- | --- | ------- | ---------------- | -------------------- | ------------------- | --------------------- | -------------------- | ----------------------- | ------------------ | -------------------- | --------------- | --------------------- |
| 0             | 96  | 98.96   | 0.9845           | 2                    | 2                   | 2                     | 66.67                | 2.135                   | 51.18              | 24.51                | 0               | 0                     |
| 0.001         | 96  | 100     | 0.9929           | 2.006                | 2.006               | 1.975                 | 65.84                | 3.76                    | 49.43              | 23.49                | 0               | 0                     |

### By duplication rate

| duplication_rate | n   | Fixed % | Final prevalence | Modules/strain final | Intact modules/host | Distinct systems/host | Multi-system hosts % | Distinct toxin variants | Duplication events | Recombination events | Deletion events | Antitoxin-loss events |
| ---------------- | --- | ------- | ---------------- | -------------------- | ------------------- | --------------------- | -------------------- | ----------------------- | ------------------ | -------------------- | --------------- | --------------------- |
| 0                | 96  | 100     | 0.9929           | 2.001                | 2.001               | 1.981                 | 65.71                | 2.927                   | 0                  | 24.54                | 0               | 0                     |
| 0.001            | 96  | 98.96   | 0.9846           | 2.005                | 2.005               | 1.995                 | 66.8                 | 2.969                   | 100.6              | 23.46                | 0               | 0                     |

### By recombination rate

| recombination_rate | n   | Fixed % | Final prevalence | Modules/strain final | Intact modules/host | Distinct systems/host | Multi-system hosts % | Distinct toxin variants | Duplication events | Recombination events | Deletion events | Antitoxin-loss events |
| ------------------ | --- | ------- | ---------------- | -------------------- | ------------------- | --------------------- | -------------------- | ----------------------- | ------------------ | -------------------- | --------------- | --------------------- |
| 0                  | 96  | 98.96   | 0.9845           | 2.005                | 2.005               | 2.005                 | 66.83                | 2.844                   | 50.36              | 0                    | 0               | 0                     |
| 0.001              | 96  | 100     | 0.9929           | 2.002                | 2.002               | 1.97                  | 65.68                | 3.052                   | 50.24              | 48                   | 0               | 0                     |

### By metabolic cost

| metabolic_cost | n   | Fixed % | Final prevalence | Modules/strain final | Intact modules/host | Distinct systems/host | Multi-system hosts % | Distinct toxin variants | Duplication events | Recombination events | Deletion events | Antitoxin-loss events |
| -------------- | --- | ------- | ---------------- | -------------------- | ------------------- | --------------------- | -------------------- | ----------------------- | ------------------ | -------------------- | --------------- | --------------------- |
| 0              | 96  | 100     | 0.9929           | 2.002                | 2.002               | 1.982                 | 65.69                | 2.99                    | 51.29              | 22.9                 | 0               | 0                     |
| 0.02           | 96  | 98.96   | 0.9846           | 2.004                | 2.004               | 1.994                 | 66.82                | 2.906                   | 49.31              | 25.1                 | 0               | 0                     |

## Complete numeric metric means

| Metric                             |   Mean |     Std |    Min |    Max |
| ---------------------------------- | -----: | ------: | -----: | -----: |
| sim_day                            |    264 |   69.67 |    167 |    600 |
| final_prevalence                   | 0.9887 | 0.05797 | 0.1877 | 0.9971 |
| fixed                              | 0.9948 | 0.07198 |      0 |      1 |
| fixation_reached_day               |  262.2 |   65.46 |    167 |    519 |
| final_population_size              |  944.1 |     142 |    521 |   1229 |
| mean_migration_distance            | 0.2829 |  0.0427 | 0.1838 | 0.4298 |
| final_ci_kill_p50                  |    0.9 |       0 |    0.9 |    0.9 |
| final_effective_ci_p50             | 0.9798 | 0.03596 |    0.9 |      1 |
| initial_ci_kill_p50                |    0.9 |       0 |    0.9 |    0.9 |
| mean_intact_modules_final          |  2.003 |   0.817 |      1 |  3.121 |
| mean_distinct_systems_final        |  1.988 |  0.8137 |      1 |  3.121 |
| multi_system_host_fraction_final   | 0.6625 |  0.4717 |      0 |      1 |
| mean_host_antidote_alleles_final   |      0 |       0 |      0 |      0 |
| multi_antidote_host_fraction_final |      0 |       0 |      0 |      0 |
| host_antidote_capture_events       |      0 |       0 |      0 |      0 |
| strain_module_transfer_events      |      0 |       0 |      0 |      0 |
| lgt_events                         |      0 |       0 |      0 |      0 |
| horizontal_transfer_events         |      0 |       0 |      0 |      0 |
| ci_loss_events                     |      0 |       0 |      0 |      0 |
| recruitment_events                 |      0 |       0 |      0 |      0 |
| introduction_count                 |      0 |       0 |      0 |      0 |
| occupied_cells_final               |      0 |       0 |      0 |      0 |
| infected_cells_final               |      0 |       0 |      0 |      0 |
| empty_cells_final                  |      0 |       0 |      0 |      0 |
| mean_cell_prevalence_final         |      0 |       0 |      0 |      0 |
| census_final_spatial               |      0 |       0 |      0 |      0 |
| strain_1_frequency                 |  0.915 |  0.1034 | 0.1794 | 0.9959 |
| strain_1_carriers                  |  864.4 |   162.8 |    160 |   1171 |
| combo_id                           |   47.5 |   27.71 |      0 |     95 |
| seed                               |   8476 |   277.1 |   8000 |   8951 |
| toxin_pairs                        |      2 |  0.8165 |      1 |      3 |
| module_copies                      |    1.5 |     0.5 |      1 |      2 |
| cin_modules                        |      0 |       0 |      0 |      0 |
| mutation_rate                      | 0.0005 |  0.0005 |      0 |  0.001 |
| duplication_rate                   | 0.0005 |  0.0005 |      0 |  0.001 |
| deletion_rate                      |      0 |       0 |      0 |      0 |
| recombination_rate                 | 0.0005 |  0.0005 |      0 |  0.001 |
| ci_loss_rate                       |      0 |       0 |      0 |      0 |
| antitoxin_loss_rate                |      0 |       0 |      0 |      0 |
| metabolic_cost                     |   0.01 |    0.01 |      0 |   0.02 |
| intact_modules_registered          |   1821 |    1903 |      1 |   6494 |
| rescue_only_modules_registered     |      0 |       0 |      0 |      0 |
| orphan_toxin_modules_registered    |      0 |       0 |      0 |      0 |
| pseudogene_modules_registered      |      0 |       0 |      0 |      0 |
| mean_module_activity               |      1 |       0 |      1 |      1 |
| mean_modules_per_strain_final      |  2.003 |   0.817 |      1 |  3.121 |
| distinct_toxin_variants_final      |  2.948 |    1.45 |      1 |      8 |
| duplication_events                 |   50.3 |   55.61 |      0 |    242 |
| recombination_events               |     24 |   36.48 |      0 |    128 |
| deletion_events                    |      0 |       0 |      0 |      0 |
| antitoxin_loss_events              |      0 |       0 |      0 |      0 |
| excision_events                    |      0 |       0 |      0 |      0 |
