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

Single-trial RSA (Kikumoto & Mayr, 2020) asks whether EEG carries a conjunctive code of rule,
stimulus and response beyond the codes of each feature. A decoder is trained, with cross-validation,
on classes that combine the features, and gives every held-out trial a probability for each class.
Each trial's vector of log probabilities (logit probabilities in the 2020 paper) is then regressed on
model matrices, one for each feature and one for their conjunction, so every trial gets a weight for
every model.

This repository simulates the procedure from an RSA design. The design's model matrices, one per
feature or conjunction, set the structure of trial-by-trial patterns; noise is added, and the
patterns go through the steps the lab applies to EEG: the cross-validated decoder, the log
probabilities and the per-trial regression. Because the truth is known, the weights show what the
procedure recovers: how much of each model's signal survives a given noise level and trial count,
whether a weight appears for a code the data do not have, and whether weight leaks from one model to
another. A design can thus be checked before an experiment, and the procedure's own choices (the
class space, the folds, how probabilities are averaged) can be tested the same way.

With a decoder of the linear discriminant family, the weights measure distances. Each log
probability is, up to a term shared by all classes, minus half the trial's squared Mahalanobis
distance to that class's training centroid, so the method is RSA on single-trial crossnobis
distances (Walther et al., 2016; derived in `manuscripts/singletrial_RSA_crossnobis.md`). The
identity breaks when (1) the decoder is not of that family (an SVM, a random forest, or multinomial
logistic regression, which is linear but not Mahalanobis); (2) the logit replaces the log; (3) the
log is taken of probabilities averaged over the repeats of the cross-validation rather than averaged
itself; (4) zero probabilities are floored, which caps the largest distances; or (5) the priors
differ between classes, which adds their log to each class. With a penalty, as in penalized
discriminant analysis, the distance is in the penalized metric, chosen anew with the penalty.

Two problems bias the weights. First, a model that equals the decoder's label, as the conjunction
model does when the classes are the conjunctions, also measures how well the trial fits its own
label, so conjunction weights appear without a conjunctive code. Adding a factor of no interest, such
as odd versus even trials, doubles the classes so that the conjunction model is no longer the label
(Supplementary Information of Kikumoto, Sameshima & Mayr, 2022). Second, the steps between the
distances and the regression, from the 2020 paper's logit scale to how probabilities are averaged
and floored, shift the weights.

Three other methods answer the same questions: decoding each task feature independently,
condition-level (averaged) crossnobis RSA, and single-trial crossnobis computed directly from the
training means and a shrinkage covariance, with no decoder. The table sets the method against each; the note gives the evidence for every point and
what helps against it.

| Compared with | Pro | Con |
|---|---|---|
| Decoding with independent task features | One decoder and one metric for every model, so coefficients compare across features | More classes leave fewer trials per class than a decoder of one feature, which pools them |
| | Joint regression separates a pure rule code from rule information carried by a conjunctive code | Only structure that is a function of the decoder's classes can be tested |
| | Models added after decoding, without retraining | |
| Condition-level (averaged) crossnobis | A value for every trial, to relate to RT, accuracy or another signal | A model equal to the decoder's label measures the trial's fit to its own label; the expanded class space fixes it |
| | Trial history and trial-level covariates, such as overall decodability, in mixed-effects models | Every coefficient carries the trial's signal-to-noise |
| | One decoder for all trials; subsets (congruent, errors, early trials) compared afterwards, without splitting the data | An offset shared by all trials biases mean coefficients where centroid norms differ, and means over a subset of classes mix in the alignment between axes |
| | Error trials read with a decoder trained on correct ones | Needs a decoder of the LDA family, and a single trial's values are noisy |
| Single-trial crossnobis | Comes with the decoding outputs, in the metric of the decoding reported beside it | A round trip through probabilities: the log of their mean, the floor for zeros, the priors (fixable, below) |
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
├── analysis/
│   ├── R/
│   │   ├── Conj_Sim_Envs.R                          functions the simulations share
│   │   ├── SingleTrialRSA_TSNCONJ_Simulate.R        model set TSNCONJ, congruency; Conjunction_Simulate_F_Congruency.R until 2026-12-03; last edited 2024-07
│   │   ├── SingleTrialRSA_CONJ_E_Simulate.R         model set CONJ_E, the 2020 paper's Experiment 1 expanded; Conjunction_Simulate_F_Expand_3rules.R until 2026-12-03; 2025-09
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
│   └── configs/rsa_models/                          the seven model sets
│       └── CONJ/, PTSRCONJ_E/, TDSCONJ/             model sets no script here reads (CONJ/CONJ_M.txt is not the 2024 matrix)
└── manuscripts/singletrial_RSA_crossnobis.md        log-probability RSA as crossnobis; strengths, weaknesses, findings from other projects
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
