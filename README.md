<!--
The project's README, which GitHub shows on the repository's front page (PI, 2026-10-06).
The table right below the Overview holds what only the lab needs and is trimmed when the
repository is made public; the rest is written for a reader outside the lab.
A section with nothing to say yet says "Not written yet." and stays. This comment does not
show on GitHub.
-->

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
that distance; see below). A comparison with an encoding approach was planned and not written.

The aim is in `protocol/DESIGN_proj_rsa_sim.md`; there is no session to run, and
`protocol/PROTOCOL_proj_rsa_sim.md` says what the inputs and outputs are.

| | |
|---|---|
| Slug | `proj_rsa_sim`: the Notion tag; no Slack channel, no Box folder |
| Notion | https://app.notion.com/p/3f14e7ead438819fb4adef829d253bc5 |
| GitHub | https://github.com/AKikumoto/SingleTrialRSA_Simulate (private; `SingleTrial_DecodeEncode_RSA` until 2026-10-06): this folder's repository, with the history of the 2023 to 2025 copy of the scripts that lived there. Its branch `mcf` (Michael Freund, 2024-07, three commits, never merged) holds a function-based rewrite (`utils.R`, `params.R`, `example.R`: simulation of single-trial RSA against an encoding approach); left as it is, not merged (PI, 2026-10-07) |
| IRB | None: simulation, no participants |
| Run package | None: this project runs no task. The lab's reference copy is `CFDLab_projects/resources/Simulation/SingleTrialRSA/` |
| Before | Dropbox `w_SCRIPTS/P.MethodTest/SingleTrial_DecodeEncode_RSA_Simulate/` (moved here whole on 2026-10-06; that folder is frozen, see its `MOVED_TO.md`) |

## What the single-trial RSA measures

With a decoder of the linear discriminant family (LDA, or the penalized discriminant analysis the
lab uses), the log probability a held-out trial receives for each class is, up to a term shared by
all classes, minus half its squared Mahalanobis distance to that class's training centroid.
Single-trial RSA on log probabilities is therefore RSA on single-trial cross-validated Mahalanobis
(crossnobis) distances. Logit probabilities are not distances, and they produce conjunction weights
even from a decoder that reads the features independently; the 2020 paper used logit probabilities,
and with log probabilities its results are the same (PI, 2026-10-21). The derivation, and the
method's strengths and weaknesses, are in `manuscripts/singletrial_RSA_crossnobis.md`.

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

## Layout notes

- `task/` and `data/`: empty, this project runs no task and has no raw data
- `analysis/R/`: `Conj_Sim_Envs.R` (local functions: `loadModel_Units`, `genData`, `sort_decode`, `modelRSAFit`, `extendToMatch`)
- `analysis/R/testing_multiclass.R`: a check of how `caret` returns class probabilities, on `iris`
- `analysis/R/z_old/`: the two scripts whose model set is gone
- `analysis/configs/rsa_models/`: the seven model sets the scripts read
- `analysis/configs/`: `paths.R`, `paths_local.*`; `DEPENDENCIES.md` lists the software, the helpers and the run order
- `analysis/derivatives/`: empty, no output was kept
- `manuscripts/singletrial_RSA_crossnobis.md`: why single-trial RSA on log probabilities is single-trial crossnobis, and the method's strengths and weaknesses
- `scratch/`: `PLAN_REFACTOR.md` (the migration plan, tracked while the migration lasts)

## Data

Simulated. The inputs are the model matrices under `analysis/configs/rsa_models/`, small text files tracked in
git. No output was kept in the old folder.

## How things move

No task runs from this project, so nothing goes to a rig or to Box. The lab's copy in
`CFDLab_projects/resources/Simulation/SingleTrialRSA/` is refreshed from `analysis/` by hand.
