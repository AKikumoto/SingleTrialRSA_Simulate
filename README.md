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

This repository simulates the procedure for any RSA design. Model matrices, one per factor or
combination of factors, set the structure of simulated trials; noise is added, and the trials go
through the decoder, the log probabilities and the per-trial regression. Because the truth is known,
a design can be checked before any data are collected.

### What the simulation shows

- how much of each model's signal survives the noise and trial count
- whether a model gains weight the data do not carry
- whether weight leaks from one model to another
- how the class space, folds and averaging change all three

### Log probabilities as single-trial crossnobis

With a decoder of the linear discriminant family, each log probability is, up to a term shared by
all classes, minus half the trial's squared Mahalanobis distance to that class's training centroid
(in the penalized metric, when the decoder has a penalty). The method is therefore RSA on
single-trial crossnobis distances (Walther et al., 2016; derived in
`manuscripts/singletrial_RSA_crossnobis.md`).

### When the identity breaks

The weights shift when:

- the decoder is outside that family (SVM, random forest, multinomial logit)
- the logit replaces the log
- probabilities, not their logs, are averaged over repeats
- zero probabilities are floored, capping the largest distances
- class priors differ, adding their log to each class

Three of these are fixed within the method: average the log probabilities over the repeats, not the
probabilities; take log probabilities from the discriminant variates rather than from floored
probabilities; and equalize priors by down-sampling.

### Compared with other methods

| Compared with | Pro | Con |
|---|---|---|
| Decoding with independent task features | One decoder and one metric for every model, so coefficients compare across features | More classes leave fewer trials per class than a decoder of one feature, which pools them |
| | Joint regression separates a pure rule code from rule information carried by a conjunctive code | Only structure that is a function of the decoder's classes can be tested |
| | Models added after decoding, without retraining | |
| Condition-level (averaged) crossnobis | A value for every trial, to relate to RT, accuracy or another signal | A model equal to the decoder's label measures the trial's fit to its own label; the expanded class space fixes it |
| | Trial history and trial-level covariates, such as overall decodability, in mixed-effects models | Every coefficient carries the trial's signal-to-noise |
| | One decoder for all trials; subsets (congruent, errors, early trials) compared afterwards, without splitting the data | An offset shared by all trials biases mean coefficients where centroid norms differ, and means over a subset of classes mix in the alignment between axes |
| | Error trials read with a decoder trained on correct ones | Needs a decoder of the LDA family, and a single trial's values are noisy |
| Single-trial crossnobis, no decoder | Comes with the decoding outputs, in the metric of the decoding reported beside it | A round trip through probabilities: the log of their mean, the floor for zeros, the priors (fixable, above) |
| | The decoder's K - 1 discriminant dimensions may give less noisy distances when features outnumber trials (not checked) | The metric moves with the penalty chosen per subject, time and fold; a fold at the penalty's upper bound measures almost nothing |

The note gives the evidence for each point, compares pda with LDA and lists the known issues of
Kikumoto & Mayr (2020).

### Other known issues

#### A model equal to the decoder's label

Such a model measures, on each trial, how well that trial is decoded, so its trial-wise values track
the trial's signal-to-noise. Where probabilities saturate, the floor, averaging before the log and the
logit leave little in a trial's vector beyond its own label, and this model takes the other models'
weight. Crossing the classes with a factor of no interest (odd versus even trials, for instance)
keeps the conjunction model from equalling the label (Supplementary Information of Kikumoto,
Sameshima & Mayr, 2022).

#### Nested models

When feature models are nested in conjunction models, a weight is the difference between a contrast
and the contrasts that contain it; when every contrast is equally strong, only the most specific
model carries weight.

#### A factor left out of the models

A factor the data carry but the models leave out moves its weight onto the models correlated with
it, and can turn them negative. Every factor the design varies has to be modelled, wanted or not.

#### Folds by trial

Random folds by trial put trials of one block in both training and test, so slow drift shows as
conjunction weight. Folds of whole blocks prevent it, at the price of detecting only what is not
specific to a block.

#### Coefficient or t per trial

The per-trial t needs residual degrees of freedom, is heavy-tailed with the one or two a design
usually leaves, and is not linear in the trial's pattern; the coefficient is the one to summarize.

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
│   ├── lib_R/                                       the lab's functions the scripts call, copied verbatim; used outside the lab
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

Outside the lab, the scripts take the lab's functions they call from `analysis/lib_R/`. The
software, the setup and the run order are in `analysis/configs/DEPENDENCIES.md`.

## FAQ and Common Issues I Experienced

### Why do you use the t-value instead of the beta?

That was my own ignorance. Use the beta, the per-trial coefficient. The per-trial t exists only when
the fit leaves residual degrees of freedom, and with the one or two a design usually leaves it is
heavy-tailed, so a mean of t is ruled by the trials that happen to fit best. It also divides by the
trial's residual standard deviation, so it is not linear in the trial's pattern, and it rescales the
models against each other. The beta is linear in the log probabilities, so averages and regressions
over trials keep their meaning.

### Why did you take the logit and then switch to the log?

That was my own ignorance too. Take the log. With a decoder of the linear discriminant family, the
log probability of each class is, up to a term shared by all classes, minus half the trial's squared
Mahalanobis distance to that class, so the regression is on distances. The logit adds
$-\log(1 - p)$, which grows without bound as a probability nears one: it is not a distance, it
inflates the trial's own class, and it produces conjunction weights from decoders that read the
features independently. The 2020 paper's results are the same with the log.

### Is time-frequency analysis necessary for single-trial RSA?

No. In fact, I always do both, and they often agree. But time-frequency analysis gives the decoder
different features, so each has its pros and cons.

### Isn't decoding the conjunction the same as decoding the class identity?

In some designs, yes: when the classes are the conjunctions, the conjunction model is the identity
matrix and equals the decoder's label. It differs in two cases. When the regression includes the
other models, the conjunction weight is what a class carries beyond its features. When the
conjunction is a submatrix of a larger class space, as with an odd-even split, each conjunction spans
several classes and no longer equals the label.

### My RSA coefficients are negative. What should I check?

I would first look at the baseline period, where you expect no information. If the coefficients are
negative there too, the cross-validation very likely drives them: with folds of whole blocks,
averaging probabilities over the repeats before taking the log pushes the models tied to blocks below
zero, and averaging the logs or using folds of block sets removes this. Then I would check whether the
RSA models are correlated with each other, and simulate the design. A third factor the models leave
out, such as difficulty, can also make coefficients negative, because its weight moves onto the
models correlated with it.
