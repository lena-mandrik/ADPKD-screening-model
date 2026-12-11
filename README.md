# ADPKD genetic screening: cost-effectiveness model

Copyright (C) 2023-2026 The University of Sheffield

This program is free software; you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation; either version 2 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
GNU General Public License for more details.

Acknowledgement
This work has been funded through NIHR grant – project number NIHR204357. The funder had no impact on the design of the research or production of the research outputs.

Description
Individual-level simulation model, written in R, of genetic testing for people with
autosomal dominant polycystic kidney disease (ADPKD) and cascade testing of their relatives.

The model simulates index cases and their relatives (siblings and children) in annual cycles
over a lifetime: decline in eGFR, CKD stage, tolvaptan treatment, dialysis, kidney
transplantation and death. It reports life years, QALYs and costs for six scenarios:

| Scenario | Screening | Tolvaptan started by |
|---|---|---|
| `ns_T1`, `ns_T2` | None | CKD stage (T1) / CKD stage or PROPKD score (T2) |
| `os_T1`, `os_T2` | Opportunistic | as above |
| `orgs_T1`, `orgs_T2` | Organised | as above |

## Contents

| Path | Purpose |
|---|---|
| `ADPKD_report.Rmd` | Main script: settings, model description, and the code that runs the analysis |
| `Main_model.R` | Loads the data and functions and generates the parameter sets |
| `R files/Load.Data.R`, `Set.Params.R` | Input data and parameter sets (deterministic and PSA) |
| `R files/pop.func.R`, `pop.i.R`, `pop.r.R` | Simulated population of index cases and relatives |
| `R files/NHD.R` | Mortality, state transitions and eGFR decline |
| `R files/Run_index.R`, `Run_relatives.R` | The simulation for index cases and for relatives |
| `R files/suppl_ind_func.R`, `suppl_rel_func.R`, `suppl_US_func.R` | Random numbers, transplant times and ultrasound surveillance |
| `R files/Outcomes.R`, `summary_outcomes.R` | Utilities, costs and summary outcomes |
| `R files/Process_out/` | Tables and plots for the deterministic analysis |
| `R files/PSA_setup.R`, `PSA_run.R`, `PSA_combine.R`, `run_PSA.sh` | Probabilistic sensitivity analysis (one HPC array task per parameter set) |
| `Data/` | Model inputs (tab-delimited text) |

## Requirements

R with the packages `mvtnorm`, `truncnorm`, `dplyr`, `tidyr`, `ggplot2`, `scales` and `usethis`;
`rmarkdown` to knit the report.

## Running the model

Open `Model ADPKD.Rproj` (or set the working directory to this folder) and set the options in the
first chunk of `ADPKD_report.Rmd`: `run_mode` (`"Deterministic"`, `"PSA"` or `"Testing"`),
`N.index`, `N.sets`, the discount rates, the threshold `lambda` and the tolvaptan stopping rule
`Tolv_stop`.

**Deterministic analysis.** Set `run_mode <- "Deterministic"` and `N.sets <- 1`, then run or knit
`ADPKD_report.Rmd`. Tables and plots are written to `Results/Deterministic/`.

**Probabilistic sensitivity analysis.**

1. Set `run_mode <- "PSA"` and `N.sets` to the number of parameter sets, and run the chunk
   `psa_setup` (or `Rscript "R files/PSA_setup.R"`). This saves the parameter sets and the
   simulated population once, in `Results/PSA/PSA_setup.rds`.
2. Run one parameter set per job: `sbatch run_PSA.sh` on an HPC with Slurm, or
   `PSA_SET=k Rscript "R files/PSA_run.R"` for set `k`.
3. Combine the results with the chunk `psa_results` (or `Rscript "R files/PSA_combine.R"`).
   Tables and plots are written to `Results/PSA/summary/`.

## Contact

Olena (Lena) Mandrik, Sheffield Centre for Health and Related Research (SCHARR),
University of Sheffield: o.mandrik@sheffield.ac.uk
