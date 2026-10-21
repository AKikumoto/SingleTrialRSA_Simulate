# Dependencies: proj_rsa_sim

What the analysis needs, so it can be run on another machine. Paths are in `paths.R`, not here.

## Software

- R, run with `analysis/` as the working folder
- R packages: data.table, tidyverse, broom, foreach, doMC, doParallel, scales, forcats, stringr, psych, lazyeval, caret

## Helpers from outside this repository

- `basic_lib.R`, `basic_theme.R` from the lab's `CFDLab_projects/resources/lib_R/`; the project keeps no copy
- `Dir_R` is set from `configs/paths_local.R` if present, otherwise from `../../lib_R`
- The PI's working copies of the libraries are in `w_ONGOINGRFILES/w_OTHERS/`
- `R/Conj_Sim_Envs.R` is the project's own local functions, kept here
