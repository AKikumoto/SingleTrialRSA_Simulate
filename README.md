<!--
The project's README, which GitHub shows on the repository's front page (PI, 2026-10-06).
Copy AItools/templates/TEMPLATE_PROJECT/ to w_PROJECTS/P.<Program>/proj_SLUG/, replace SLUG
in the file names and inside the files, fill the brackets, then git init. The slug comes
from the Notion project page; never invent one.

The sections are agent-infra's project README (agent_docs/template-readme.md), fitted to the
lab (PI, 2026-11-01). Everything above Lab records is written for a reader outside the lab;
Lab records holds what only the lab needs and is deleted when the repository is made public.
Nothing about a grant (an application, its aims, number, dates or plans) goes anywhere in
it (PI, 2026-11-02).
Write in the present tense and the active voice. How It Works and Data are prose, and each
paragraph opens with its claim (agent_docs/writing-style.md, Paragraph Structure). Each
section has one job and repeats no other. The software, the helpers, the setup and the run
order are in analysis/configs/DEPENDENCIES.md (PI, 2026-10-21), so Usage gives only the main
commands. A section with nothing to say yet says "Not written yet." and stays; a section that
cannot apply (Experiments in a modelling project, Attribution with no outside code) is
deleted. No other heading is added. This comment does not show on GitHub.
-->

# Single-trial RSA simulation

The simulation asks how reliably the lab's single-trial decode-then-RSA procedure recovers
feature and conjunction information from trial-by-trial patterns generated with known
structure, as a function of noise and the number of trials.

| | |
|---|---|
| Status | Dormant since 2025-10; method work, no participants |
| Lead | Not recorded yet |
| Paper | The method is Kikumoto & Mayr (2020, PNAS); the false-positive problem and the expanded-space fix are in the Supplementary Information of Kikumoto, Sameshima & Mayr (2022, Psychological Science). No paper of its own. |

## How It Works

The research calibrates the single-trial RSA weights under known ground truth, so that the
conjunction weights seen in EEG can be read against what pure feature codes and conjunctive
codes produce at the experiments' trial counts and noise. Why it matters is not written yet.
The approach generates trials from RSA model matrices with noise, decodes them with
cross-validation, regresses the single-trial similarity structure on the models, and repeats
this over noise levels and trial counts.

The model matrices code rule, stimulus, response and their conjunctions for the conjunction
tasks of the credit and error studies, their position variants, the target-distractor task and
the Simon task. An expanded task space adds a factor nobody cares about (odd versus even
trials, for instance), so that the classification becomes 18-way instead of 9-way and the
conjunction model stops being the identity matrix, no longer equivalent to the target label.
The steps are those the lab applies to EEG, with the similarity structure built from the
decoder's log probabilities (logit-transformed in the 2020 paper). The regression weights say how
much conjunction signal the procedure can recover, and whether it leaks between features.

Single-trial RSA on the log probabilities of a linear discriminant decoder is RSA on single-trial
crossnobis distances (Walther et al., 2016): each log probability is, up to a term shared by all
classes, minus half the trial's squared Mahalanobis distance to that class's training centroid
(`manuscripts/singletrial_RSA_crossnobis.md`, which derives it). Whether a property is a strength or
a weakness depends on what the method is set against, and three alternatives answer the same
questions: condition-level crossnobis RSA, a decoder for each feature, and single-trial crossnobis
computed directly from the training means and a shrinkage covariance, with no decoder. The note gives
each point with its evidence and what helps against it.

| Compared with | Pro | Con |
|---|---|---|
| Condition-level crossnobis RSA | A value for every trial, to relate to RT, accuracy or another signal | A model equal to the decoder's label measures the trial's fit to its own label; the expanded class space fixes it |
| | Trial history and trial-level covariates, such as overall decodability, in mixed-effects models | Every coefficient carries the trial's signal-to-noise |
| | One decoder for all trials; subsets (congruent, errors, early trials) compared afterwards, without splitting the data | An offset shared by all trials biases mean coefficients where centroid norms differ, and means over a subset of classes mix in the alignment between axes |
| | Error trials read with a decoder trained on correct ones | Needs a decoder of the LDA family, and a single trial's values are noisy |
| A decoder for each feature | One decoder and one metric for every model, so coefficients compare across features | More classes leave fewer trials per class than a decoder of one feature, which pools them |
| | Joint regression separates a pure rule code from rule information carried by a conjunctive code | Only structure that is a function of the decoder's classes can be tested |
| | Models added after decoding, without retraining | |
| Single-trial crossnobis computed directly | Comes with the decoding outputs, in the metric of the decoding reported beside it | A round trip through probabilities: the log of their mean, the floor for zeros, the priors (fixable, below) |
| | The decoder's K - 1 discriminant dimensions may give less noisy distances when features outnumber trials (not checked) | The metric moves with the penalty chosen per subject, time and fold; a fold at the penalty's upper bound measures almost nothing |

Three more weaknesses are shared with any cross-validated decoding or regression-based RSA, so they
are no reason to prefer one method, but each has bitten a lab analysis: nested models measure only
relative strength; a factor left out of the models moves its weight onto correlated models; and random
folds by trial let slow drift through as conjunction weight. Four are fixable within the method:
average log probabilities, not probabilities, over the repeats of the cross-validation, since the
log of averaged probabilities is biased by folds of whole blocks and, where classes differ in trials,
favours the larger ones (`summary_decode()`'s `GEO` option does this); take log
probabilities from the discriminant variates rather than floored probabilities; equalize priors by
down-sampling; and summarize coefficients rather than per-trial t. The note also compares pda with LDA
and lists the known issues of Kikumoto & Mayr (2020), the logit scale among them.

## Project Structure

```text
proj_rsa_sim/
├── protocol/
│   ├── DESIGN_proj_rsa_sim.md                       the aim
│   └── PROTOCOL_proj_rsa_sim.md                     inputs and outputs; there is no session
├── analysis/
│   ├── R/
│   │   ├── Conj_Sim_Envs.R                          functions the simulations share
│   │   ├── SingleTrialRSA_TSNCONJ_Simulate.R        model set TSNCONJ, congruency; Conjunction_Simulate_F_Congruency.R until 2026-12-03; last edited 2024-07
│   │   ├── SingleTrialRSA_CONJ_E_Simulate.R         model set CONJ_E (it still reads CONJ/), the 2020 paper's Experiment 1 expanded; Conjunction_Simulate_F_Expand_3rules.R until 2026-12-03; 2025-09
│   │   ├── SingleTrialRSA_PTSRCONJ_Simulate.R       model set PTSRCONJ, Experiment 2, several conjunctions testable; Conjunction_Simulate_F_Expand_4rules.R until 2026-12-03; 2025-03
│   │   ├── SingleTrialRSA_SIMON_Simulate.R          model set SIMON; SimonTask_Simulate.R until 2026-12-03; last edited 2025-10
│   │   ├── SingleTrialRSA_FoldRSA_Simulate.R        log of the mean probability under block folds; from proj_rule_seq, 2026-11
│   │   ├── SingleTrialRSA_Alignment_Simulate.R      the Gram estimator on two rule roles; from proj_rule_seq, 2026-11
│   │   ├── SingleTrialRSA_Alignment12_Simulate.R    three rule roles on AR's trials, block folds; from proj_rule_seq, 2026-11
│   │   ├── SingleTrialRSA_RuleFamily_Simulate.R     a factor left out of the models; from proj_conj_eegmri, 2026-10
│   │   ├── SingleTrialRSA_ClassSize_Simulate.R      unequal classes, down-sampling and the log of the mean; generic form of proj_rule_seq's, 2026-12
│   │   ├── testing_multiclass.R                     how caret returns class probabilities, on iris
│   │   └── z_legacy/                                the two earlier versions, kept and not run: their model sets are gone
│   │       ├── Conjunction_Simulate.R               CONJ_v2, in the old HAL2017_BI folder; 2020-10
│   │       └── Conjunction_Simulate_F.R             CONJ_v1, not here, CONJ/ the nearest; 2024-07
│   └── configs/rsa_models/                          the seven model sets the scripts read
│       └── CONJ_E/, PTSRCONJ_E/, TDSCONJ/           model sets no script here points at
├── manuscripts/singletrial_RSA_crossnobis.md        log-probability RSA as crossnobis; strengths, weaknesses, findings from other projects
└── scratch/PLAN_REFACTOR.md                         the migration plan, tracked while the migration lasts
```

## Data

The data are simulated, and there are no raw data. The inputs are the model matrices under
`analysis/configs/rsa_models/`, small text files tracked in git, one `*_M.txt` per feature. No
output was kept in the old folder. The four scripts copied from other projects in 2026-12 write to
`analysis/derivatives/sim/<name>/`, untracked, and `SingleTrialRSA_Alignment12_Simulate.R` also reads the trial
structure of the AR experiment's participants from proj_rule_seq, without writing there.

## Usage

Each simulation runs on its own from `analysis/`, with its settings at the top of its script.

```bash
Rscript R/SingleTrialRSA_SIMON_Simulate.R
Rscript R/SingleTrialRSA_PTSRCONJ_Simulate.R
```

The software, the setup and the run order are in `analysis/configs/DEPENDENCIES.md`.

## Lab records

| | |
|---|---|
| Slug | `proj_rsa_sim`: the Notion tag; no Slack channel, no Box folder |
| Notion | https://app.notion.com/p/3f14e7ead438819fb4adef829d253bc5 |
| GitHub | https://github.com/AKikumoto/SingleTrialRSA_Simulate (private; `SingleTrial_DecodeEncode_RSA` until 2026-10-06): this folder's repository, with the history of the 2023 to 2025 copy of the scripts that lived there. Its branch `mcf` (Michael Freund, 2024-07, three commits, never merged) holds a function-based rewrite (`utils.R`, `params.R`, `example.R`: simulation of single-trial RSA against an encoding approach), left as it is (PI, 2026-10-07) |
| Run package | None: this project runs no task. The lab keeps a reference copy in `CFDLab_projects/resources/Simulation/SingleTrialRSA/` |
| Before | Dropbox `w_SCRIPTS/P.MethodTest/SingleTrial_DecodeEncode_RSA_Simulate/`, where it ran on the PI's machine from 2020 to 2025; moved here whole on 2026-10-06, and that folder was deleted on 2026-11-04 |
| Flow | Nothing goes to a rig or to Box. The reference copy is refreshed from `analysis/` by hand |
