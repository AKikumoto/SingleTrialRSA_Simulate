# Dependencies: proj_rsa_sim

What the analysis needs, so it can be run on another machine. Paths are in `paths.R`, not here.

## Software

- R, run with `analysis/` as the working folder
- R packages: data.table, tidyverse, broom, foreach, doMC, doParallel, scales, forcats, stringr, psych, lazyeval, caret, MASS

## Helpers from outside this repository

- `basic_lib.R`, `basic_theme.R` from the lab's `CFDLab_projects/resources/lib_R/`
- `Dir_R` is set from `configs/paths_local.R` if present, otherwise from `../../lib_R`; where neither
  holds the libraries (a clone of the public repository), from `lib_R/` here
- `lib_R/` holds only the functions the scripts call, copied verbatim from the lab's `basic_lib.R`,
  `conj_simulation_lib.R` and `basic_theme.R` on 2026-12-06 (PI); each file's header names its parent
  and the parent's md5. Fix the parent and copy again, never edit the copy. They call data.table,
  dplyr, caret, pROC, narray, rlist and ggplot2
- The PI's working copies of the libraries are in `w_ONGOINGRFILES/w_OTHERS/`
- `R/Conj_Sim_Envs.R` is the project's own local functions, kept here
- `conj_simulation_lib.R` from the same `lib_R/`, for `sim_axes_by_cosine()` and `sim_trials_on_axes()`
  (`R/SingleTrialRSA_Alignment_Simulate.R`); `basic_lib.R` gives `gram_logprob()`, `factorial_contrasts()` and
  `gram_cosine()`
- `R/SingleTrialRSA_Alignment12_Simulate.R` reads proj_rule_seq's `analysis/derivatives/beh/HISTORY_AR/group/` and
  `analysis/derivatives/eeg/HISTORY_AR/A*/DATASETS/*_SEQTPOS_pda_W4_GBLOCK_STIM_pred.rds`: the AR
  participants' blocks, sequences and classes

## Run order

Each script runs on its own, from `analysis/` (`Rscript R/<script>.R`). It reads its model set
from `configs/rsa_models/<MODEL>/` with `loadModel_Units()`, takes its settings from its top
(`niter` 500, `noise_u` 0.5 to 3 by 0.1, `nobs` 2000; the experiments' means were 2300 in Exp1
and 2072 in Exp2), and saves no file. Nothing has been run to the end from this folder yet.

The four scripts copied on 2026-12-01 (`FoldRSA_`, `Alignment_`, `Alignment12_`, `SingleTrialRSA_RuleFamily_Simulate.R`),
and `SingleTrialRSA_ClassSize_Simulate.R`, written the same day from proj_rule_seq's in a generic form, run the same way, read no `loadModel_Units()`, and write to `derivatives/sim/<name>/`. None has been
run here; their runs are in the projects they came from (`manuscripts/singletrial_RSA_crossnobis.md`,
Findings from other projects).
