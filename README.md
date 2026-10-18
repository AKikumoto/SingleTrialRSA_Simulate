# Single-trial RSA simulation

How reliably the lab's single-trial decode-then-RSA procedure recovers feature and
conjunction information from trial-by-trial patterns generated with known structure, as a
function of noise and the number of trials.

| | |
|---|---|
| Status | Dormant since 2025-10; method work, no participants |
| Lead | <name> |
| Paper | The method is Kikumoto & Mayr (2020, PNAS); the false-positive problem and the expanded-space fix are in the Supplementary Information of Kikumoto, Sameshima & Mayr (2022, Psychological Science). No paper of its own. |

## Overview

Trial-by-trial patterns are generated from a set of RSA model matrices (rule, stimulus,
response and their conjunctions, one `*_M.txt` per feature) with noise, then put through the
same steps the lab applies to EEG: a decoder trained with cross-validation, its single-trial
outputs turned into a similarity structure, and that structure regressed on the model
matrices. The regression weights across noise levels and trial counts say how much
conjunction signal the procedure can recover, and whether it leaks between features. One
model set per task: the conjunction tasks of the credit and error studies, their position
variants, the target-distractor task and the Simon task. It ran on the PI's machine (2020 to
2025).

What the simulation is for: when the RSA model of interest (the conjunction) is the same thing
as the label the decoder is trained on, the single-trial procedure can produce false
positives, and does so when several lower-order representations (stimulus, response, rule)
coexist. The fix the `_Expand` scripts test is to express the models in an expanded task
space: a factor nobody cares about (odd versus even trials, for instance) is added, the
classification becomes 18-way instead of 9-way, and the conjunction model stops being the
identity matrix, so it is no longer equivalent to the target label. `_Expand_3rules` applies
this to Experiment 1 of the 2020 paper, `_Expand_4rules` to Experiment 2 (where several
conjunctions can be tested). The second regression step can also use Mahalanobis distance
instead of logit-transformed probabilities (with LDA in the first step, log probabilities are
closely related to it). A comparison with an encoding approach was planned and not written.

The aim is in `protocol/DESIGN_proj_rsa_sim.md`; there is no session to run, and
`protocol/PROTOCOL_proj_rsa_sim.md` says what the inputs and outputs are.

## Experiments

No task is run. Each script simulates one model set; the names are the folder names the
scripts use.

| Script (`analysis/R/`) | Model set (`analysis/configs/rsa_models/`) | Last edited |
|---|---|---|
| `z_old/Conjunction_Simulate.R` | `CONJ_v2` in the old HAL2017_BI folder (not here; see Known constraints) | 2020-10 |
| `z_old/Conjunction_Simulate_F.R` | `CONJ_v1` (not here either; `CONJ/` is the nearest) | 2024-07 |
| `Conjunction_Simulate_F_Congruency.R` | `TSNCONJ/` | 2024-07 |
| `Conjunction_Simulate_F_Expand_3rules.R` | `CONJ/` | 2025-09 |
| `Conjunction_Simulate_F_Expand_4rules.R` | `PTSRCONJ/` | 2025-03 |
| `SimonTask_Simulate.R` | `SIMON/` | 2025-10 |

`CONJ_E/`, `PTSRCONJ_E/` and `TDSCONJ/` are model sets no script here points at.

## Repository layout

| Folder | Holds |
|---|---|
| `protocol/` | `DESIGN_proj_rsa_sim.md` (the question and the manipulations) and `PROTOCOL_proj_rsa_sim.md` (inputs and outputs; no session) |
| `info/` | `CONFIG_proj_rsa_sim.md` |
| `task/` | Empty: this project runs no task |
| `data/` | Empty: everything is simulated |
| `analysis/` | The analysis code in `R/`: `Conj_Sim_Envs.R` (the local functions: `loadModel_Units`, `genData`, `sort_decode`, `modelRSAFit`, `extendToMatch`), the four simulation scripts whose model set exists, `testing_multiclass.R` (a check of how `caret` returns class probabilities, on `iris`), `z_old/` (the two whose model set is gone); `configs/` (`paths.R`, this machine's `paths_local.R`, untracked, with `paths_local.example.R`; `rsa_models/`, the seven model sets the scripts read: `CONJ/`, `CONJ_E/`, `PTSRCONJ/`, `PTSRCONJ_E/`, `SIMON/`, `TDSCONJ/`, `TSNCONJ/`); `derivatives/` (what the code computes, a simulation's in `sim/<analysis>/`; untracked except each folder's `PROVENANCE.md`; empty, no output was kept) |
| `manuscripts/` | Empty: `figures_stats/` (the compiled figures as PDF with a PNG preview each and the indexes `README_figures.md` and `README_tables.md`; the panels, the tables and the numbers they drew in `sim/`) and `resources/` |
| `scratch/` | `PLAN_REFACTOR.md` (the migration plan, tracked while the migration lasts); everything else here is trial and error, untracked |

Nothing that identifies a participant, and no absolute path, goes in this repository.

## Reproducing the analysis

Run every script with `analysis/` as the working folder (`Rscript R/<script>.R` from there, or
RStudio's Set Working Directory): each starts with `Dir_HERE <- getwd()` (or `Dir_M`), finds its
model set in `configs/rsa_models/`, and, where it needs a library, reads `configs/paths.R`, which sets `Dir_R` (the
lab's `lib_R`) from `configs/paths_local.R` if present and otherwise from `../../lib_R`. In a
clone of this project, copy `configs/paths_local.example.R` to `configs/paths_local.R` and
write where `CFDLab_projects/resources/lib_R` is; in the lab's reference copy nothing is
needed. Nothing has been run to the end from this folder yet (stage B2 of `scratch/PLAN_REFACTOR.md`).
Each script is self-contained:

1. Libraries: `basic_lib.R`, `basic_theme.R` from the lab's `CFDLab_projects/resources/lib_R/`
   (the PI's working copies are in `w_ONGOINGRFILES/w_OTHERS/`), and `R/Conj_Sim_Envs.R` here.
   R packages: data.table, tidyverse, broom, foreach, doMC, doParallel, scales, forcats,
   stringr, psych, lazyeval, caret.
2. A model set: a folder of `*_M.txt` matrices in `configs/rsa_models/`, read by `loadModel_Units()`.
3. Settings at the top of the script: `niter` (500), `noise_u` (0.5 to 3 by 0.1), `nobs`
   (2000; the comment gives the experiments' means, Exp1 2300 and Exp2 2072).
4. Output: `<sess>_simulatedDimScore.rds` in the working folder (none was kept) and the
   figures the script draws.

Paths are read from `analysis/configs/`: copy nothing from another machine, and write this
machine's paths in `analysis/configs/paths_local.*` (untracked). The settings a script needs
for one use go in `analysis/configs/`, one file per use, in the language that reads it. Make
one when a second use appears, not before; with a single use the settings stay at the top of
the script.

## Data

Simulated. The inputs are the model matrices under `analysis/configs/rsa_models/`, small text files tracked in
git. No output was kept in the old folder.

## Lab records

| | |
|---|---|
| Slug | `proj_rsa_sim`: the Notion tag; no Slack channel, no Box folder |
| GitHub | https://github.com/AKikumoto/SingleTrialRSA_Simulate (private; `SingleTrial_DecodeEncode_RSA` until 2026-10-06): this folder's repository, with the history of the 2023 to 2025 copy of the scripts that lived there. Its branch `mcf` (Michael Freund, 2024-07, three commits, never merged) holds a function-based rewrite (`utils.R`, `params.R`, `example.R`: simulation of single-trial RSA against an encoding approach); left as it is, not merged (PI, 2026-10-07) |
| Notion | https://app.notion.com/p/3f14e7ead438819fb4adef829d253bc5 |
| IRB | None: simulation, no participants |
| Run package | None: this project runs no task. The lab's reference copy is `CFDLab_projects/resources/Simulation/SingleTrialRSA/` |
| Before | Dropbox `w_SCRIPTS/P.MethodTest/SingleTrial_DecodeEncode_RSA_Simulate/` (moved here whole on 2026-10-06; that folder is frozen, see its `MOVED_TO.md`) |

This folder is the project: the analysis is run here. Its git repository is the GitHub one
above: on 2026-10-06 that repository's history was taken over, and the project layout with
the newer scripts was committed on top of it (PI's decision), so the 2024 versions of the
scripts and model sets remain in the history. The migration plan is in `scratch/PLAN_REFACTOR.md`.

### Where the w_SCRIPTS files went

Everything under `w_SCRIPTS/P.MethodTest/SingleTrial_DecodeEncode_RSA_Simulate/` came here on
2026-10-06: 55 files, each checked by checksum. Then, the same day and on the PI's word, a
light tidy-up: four `.Rhistory` files deleted, the two scripts whose model set no longer
exists moved to `analysis/z_old/` (now `analysis/R/z_old/`), and `(3rules)`/`(4rules)` in two script names written
`_3rules`/`_4rules`. No file's content was changed. Later the same day, stage B1: the path
lines at the top of every script were replaced (see `info/CONFIG_proj_rsa_sim.md`), and
nothing else. On 2026-10-18 the lab's common layout moved the scripts to `analysis/R/`, the model
sets to `analysis/configs/rsa_models/` and `PLAN_REFACTOR.md` to `scratch/`; in the scripts only
the lines naming those folders changed.

| Was | Is now |
|---|---|
| `w_Simulation_DecodeRSA/*.R` (seven scripts) | `analysis/R/`; `Conjunction_Simulate.R` and `Conjunction_Simulate_F.R` in `analysis/R/z_old/`; `Conjunction_Simulate_F_Expand(3rules).R` and `(4rules)` are `_Expand_3rules.R`, `_Expand_4rules.R` |
| `.Rhistory` (four) | Deleted |
| GitHub `SingleTrialRSA_Simulate` (then `SingleTrial_DecodeEncode_RSA`) (2024 copies of the four `Conjunction_Simulate*.R`, `CONJ/`, `CONJ_E/`, `PTSRCONJ/`, `PTSRCONJ_E/`, `README.md`, `testing_multiclass.R`) | Its history is this repository's; the newer w_SCRIPTS versions replaced the scripts and the two model sets that differed (`CONJ/`, `PTSRCONJ_E/`); `testing_multiclass.R` is in `analysis/R/`; the README's science is in this README and in `protocol/DESIGN_proj_rsa_sim.md` |
| `w_Simulation_DecodeRSA/<MODEL>/` (seven model-set folders) | `analysis/configs/rsa_models/<MODEL>/`, same names (beside the scripts in `analysis/` until 2026-10-18); the scripts find them with `file.path(Dir_HERE, "configs", "rsa_models", "<MODEL>")` |

`task/` and `data/` are empty: this project runs no task and has no raw data.

### How things move

No task runs from this project, so nothing goes to a rig or to Box. The lab's copy in
`CFDLab_projects/resources/Simulation/SingleTrialRSA/` is refreshed from `analysis/` by hand.
