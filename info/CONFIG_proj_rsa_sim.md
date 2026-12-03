# CONFIG: proj_rsa_sim (SingleTrial_DecodeEncode_RSA_Simulate)

There is no task, so nothing here concerns a rig. The lines keep the form every project
uses; the ones that apply say what the analysis assumes about the machine.

- **Display**: none (no task).
- **Path**: every script starts with `Dir_HERE <- getwd()` (or `Dir_M`), so it is run with
  `analysis/` as the working folder (`Rscript R/<script>.R`), and finds its model set in
  `configs/rsa_models/`; where it needs a
  library it sources `configs/paths.R`, which sets `Dir_R` from `configs/paths_local.R`
  (untracked; this machine's is written) or, failing that, `../../lib_R`. R with the packages
  listed in the README; RStudio is no longer needed.
- **Startup prompts**: none (no task).
- **Eye tracker**: none.
- **EEG trigger**: none.
- **Other devices**: none.
- **Response device**: none.
- **Images**: none.
- **Data**: the model matrices under `analysis/configs/rsa_models/`; see `protocol/PROTOCOL_proj_rsa_sim.md`.
- **Randomisation**: no seed is set in the scripts read so far (noise is drawn fresh each run).

## Adaptations

The light tidy-up of 2026-10-06 (PI's word) changed names only: `Conjunction_Simulate.R` and
`Conjunction_Simulate_F.R` (their model folders `CONJ_v2`, `CONJ_v1` do not exist) went to
`analysis/z_old/` (now `analysis/R/z_legacy/`, the lab's name for kept code, since 2026-12-01); `Conjunction_Simulate_F_Expand(3rules).R` and `(4rules)` became
`_Expand_3rules.R` and `_Expand_4rules.R`; four `.Rhistory` files were deleted. No file's
content was changed.

Stage B1, the same day: in the four current scripts and the two in `z_old/`,
`Dir_HERE<-dirname(rstudioapi::getSourceEditorContext()$path)` became `Dir_HERE <- getwd()`;
in `Conjunction_Simulate_F_Expand_4rules.R` the `setwd("~/Dropbox/w_ONGOINGRFILES/w_OTHERS");
source('basic_theme.R')` pair became `source(configs/paths.R)` plus `source(file.path(Dir_R,
"basic_theme.R"))` (no `setwd`, so later relative writes stay in the working folder); in
`z_old/Conjunction_Simulate.R` the `Dir_R`/`Dir_M` pair and the two `setwd` plus `source`
pairs became the same form. `configs/paths.R` and `configs/paths_local.example.R` were
added. Nothing else in any script was changed; none has been run to the end.

On 2026-12-03 the four current scripts took the name of the model set they use (PI):
`Conjunction_Simulate_F_Congruency.R` became `SingleTrialRSA_TSNCONJ_Simulate.R`,
`_Expand_3rules.R` `SingleTrialRSA_CONJ_E_Simulate.R` (its matrices are CONJ_E's, though it
pointed at `CONJ/`), `_Expand_4rules.R` `SingleTrialRSA_PTSRCONJ_Simulate.R`, and
`SimonTask_Simulate.R` `SingleTrialRSA_SIMON_Simulate.R`. Only a first line naming the former
name was added. The same day two were fixed (PI): `SingleTrialRSA_CONJ_E_Simulate.R` now reads
`CONJ_E/` and names its models from the file names, and `SingleTrialRSA_SIMON_Simulate.R` reads
its model files from `Dir_RSAMODEL` rather than from the working folder. Also that day (PI), the
four and `SingleTrialRSA_RuleFamily_Simulate.R` keep only the predictions at the chosen lambda
(`m$bestTune`) before averaging, as `summary_decode()` does; they had averaged over all three
lambdas of caret's pda grid, which `savePredictions = TRUE` keeps.

## Open points

- **Nothing has been run from this folder.** The paths above have to be moved first.
- **`Conj_Sim_Envs.R` and the lab's `lib_R/conj_simulation_lib.R` are near-copies** (180
  lines each; `sort_decode` takes `(ds, m, varL)` here and `(m, varL)` there). Which one the
  lab's other analyses source, and whether the two should become one, is a stage B question.
- **`CONJ_v1` and `CONJ_v2`**, the model folders two scripts point at, are not in the project;
  `CONJ/` may be one of them, unverified.
