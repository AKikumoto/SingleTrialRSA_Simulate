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

## Run order

Each script runs on its own, from `analysis/` (`Rscript R/<script>.R`). It reads its model set
from `configs/rsa_models/<MODEL>/` with `loadModel_Units()`, takes its settings from its top
(`niter` 500, `noise_u` 0.5 to 3 by 0.1, `nobs` 2000; the experiments' means were 2300 in Exp1
and 2072 in Exp2), and saves no file. Nothing has been run to the end from this folder yet
(stage B2 of `scratch/PLAN_REFACTOR.md`).
