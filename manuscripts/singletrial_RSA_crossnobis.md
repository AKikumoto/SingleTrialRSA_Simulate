---
status: draft
verified: "2026-10-21, the posterior against the source of mda::predict.fda (in a proj_dist_hold session); the logit artefact in proj_dist_hold (analysis/derivatives/eeg/group/PROVENANCE.md, 2026-10-14); the derivation not checked by a second reader; nothing in this note was run in this project. 2026-12-01: the numbers of Findings from other projects checked against the records and output files each one names; the t figures of Coefficient or t aggregated that day from proj_rule_seq's saved FoldRSA runs, no simulation run; Finding 5 against proj_rule_seq's RESULTS.md and classsize/PROVENANCE.md of the same day"
---

# Single-trial RSA on log probabilities is single-trial crossnobis

With a decoder of the linear discriminant family, the log probability that a held-out trial
receives for each class is, up to a term that is the same for every class, minus half the
squared Mahalanobis distance from that trial to the class's training centroid. Single-trial RSA
on log probabilities therefore regresses, trial by trial, cross-validated Mahalanobis distances on
the columns of the model matrices: it is RSA on single-trial crossnobis distances. Logit
probabilities are not distances, which is why the logit version produced conjunction weights from
decoders that read the features independently. The 2020 paper (Kikumoto & Mayr, PNAS) used logit
probabilities; with log probabilities its results are the same (PI, 2026-10-21).

## Setting and notation

A decoder is trained on $K$ classes and returns, for each held-out trial $x \in \mathbb{R}^p$, a
probability $p_j(x)$ for every class $j$. Single-trial RSA regresses, for each trial, the vector
$\big(\log p_1(x), \ldots, \log p_K(x)\big)$ on an intercept and the columns of $M$ model matrices
that belong to the trial's true class. When $M + 1 < K$ this is a least-squares fit with
$K - M - 1$ residual degrees of freedom; when $M + 1 = K$ (for example $K = 8$ classes of a
$2 \times 2 \times 2$ design with seven nested models) the fit is exact.

Within a cross-validation fold, $m_j$ is the training centroid of class $j$, $\bar m$ the mean of the
centroids, $\pi_j$ the prior of class $j$, and $\Sigma_W$ the within-class covariance of the training
trials. Penalized discriminant analysis (Hastie, Buja & Tibshirani, 1995), the lab's decoder
(`caret` method `pda`, `mda::fda` with a generalized ridge penalty), is linear discriminant
analysis in the regularized metric
$$
\tilde\Sigma = \Sigma_W + \lambda\,\Omega ,
$$
with $\lambda = 0$ giving ordinary LDA. Its discriminant variates $z = A^\top x$,
$A \in \mathbb{R}^{p \times (K-1)}$, are in canonical scale, $A^\top \tilde\Sigma A = I_{K-1}$, and the
prediction routine (`predict.fda`) uses all $K - 1$ of them:
$$
p_j(x) = \frac{\pi_j \exp\!\left(-\tfrac12 \lVert z - \mu_j \rVert^2\right)}
{\sum_{k} \pi_k \exp\!\left(-\tfrac12 \lVert z - \mu_k \rVert^2\right)},
\qquad \mu_j = A^\top m_j .
$$

## Derivation

Taking the logarithm,
$$
\log p_j(x) = -\tfrac12 \lVert z - \mu_j \rVert^2 + \log \pi_j + c(x),
\qquad c(x) = -\log \sum_{k} \pi_k\, e^{-\frac12 \lVert z - \mu_k \rVert^2},
$$
where $c(x)$ depends on the trial alone. The squared distance in the discriminant space is a
Mahalanobis distance in $\tilde\Sigma$. Writing $A = \tilde\Sigma^{-1/2} Q$, with the columns of $Q$ an
orthonormal basis of the whitened span of the centroid differences
$\tilde\Sigma^{-1/2}\operatorname{span}\{m_j - \bar m\}$, the product $A A^\top$ acts on every centroid
difference as the inverse metric,
$$
A A^\top (m_j - \bar m) = \tilde\Sigma^{-1} (m_j - \bar m),
$$
and expanding the distance gives
$$
\log p_j(x) = (x - \bar m)^\top \tilde\Sigma^{-1} (m_j - \bar m)
\;-\; \tfrac12 (m_j - \bar m)^\top \tilde\Sigma^{-1} (m_j - \bar m)
\;+\; \log \pi_j \;+\; c'(x),
$$
with $c'(x)$ again constant across classes. The trial enters only through its whitened inner
product with each centroid, that is, through $-\tfrac12$ times its squared Mahalanobis distance to
each centroid, less a part shared by all classes.

The distances are cross-validated. The held-out trial is $x = m^\ast_i + e$, the true mean of its class
plus trial noise $e$, and $e$ is independent of the noise in the training centroids. The trial's own
noise adds the same amount, $\lVert A^\top e \rVert^2$, to the distance to every class and is removed
by the intercept of the per-trial regression; the relative distances to the $K$ centroids are
therefore unbiased by the trial's noise. The noise in the centroids adds, in expectation, a
class-specific amount that is the same for every trial, which equalizes across classes when they
have equal numbers of training trials and otherwise joins the shared offset discussed below. This
is the single-trial form of the crossnobis estimator (Walther et al., 2016),
in which one side of each distance is a trial rather than a condition mean from an independent
partition, and the metric is the decoder's regularized covariance within its $K - 1$ discriminant
dimensions rather than the full noise covariance.

The logit is not a distance. Since $\operatorname{logit} p_j = \log p_j - \log \sum_{k \neq j} p_k$, the
second term couples every class nonlinearly, and the per-trial vector is no longer linear in the
trial's pattern. On the logit scale a decoder that reads the features independently already
produces a positive weight on the conjunction model, growing with how sharply it reads them; on the
log scale it does not (checked in proj_dist_hold, `analysis/derivatives/eeg/group/PROVENANCE.md`,
2026-10-14).

## Strengths and weaknesses of single-trial RSA

Whether a property is a strength or a weakness depends on what the method is set against. Three
alternatives answer the same questions: condition-level crossnobis RSA, which measures the distances
between condition means estimated in independent partitions; decoding each feature with a decoder of
its own; and single-trial crossnobis computed directly, as each held-out trial's Mahalanobis distance
to the training means of the classes under a shrinkage estimate of the noise covariance, with no
decoder. The method is the last of these with a decoder's metric and a round trip through
probabilities. After the three comparisons come the weaknesses all of them share, and those that can
be fixed within the method.

### Against condition-level crossnobis RSA

Against condition-level crossnobis RSA, the method's strength is a value for every trial, which can be
related to RT, accuracy or any other signal recorded with that trial. Trial history (the previous
trial, a switch or a repeat, the position in a block) then enters as trial-level predictors, and
trial-level covariates, such as the trial's overall decodability, enter mixed-effects models. Because
one decoder is trained on all trials, subsets can be compared afterwards (congruent and incongruent,
correct and error, early and late), whereas condition-level distances need the data split first; in
the same way, error trials can be read with a decoder trained on correct ones.

These single-trial values come at a cost, and the first two costs come from the trial's own label. A
model equal to the identity of the decoder's classes, or close to it, also measures how well the
trial fits its own label, which tracks the trial's signal-to-noise; condition-level RSA avoids this
circularity by leaving the diagonal out. Expanding the class space with a factor of no interest (for
example odd versus even trials) helps, because the model of interest is then no longer the label (the
`_Expand` scripts). The trial's signal-to-noise also causes a broader problem. On a trial with
stronger signal every coefficient grows in proportion to its mean, so the models' trial-wise values
are correlated, and a high-dimensional code, in which every contrast is equally strong, cannot be told
from an explicit code of the most specific model. Two things help: the trial's overall decodability as
a covariate in trial-level models, and, for the mean structure, the Gram diagonal.

A third cost is an offset shared by all trials. The term
$-\tfrac12 \lVert m_j - \bar m \rVert^2_{\tilde\Sigma^{-1}} + \log \pi_j$ enters every trial's vector
and is not removed by the per-trial intercept, so it biases mean coefficients when centroid norms
differ, as they do with unequal priors, unbalanced designs or factor axes that are aligned. Equal
priors, by down-sampling in training, help; so might centring each class column over all trials before
the per-trial regression, which has not yet been tested. The same offset makes subset means mix in
alignment: averaging coefficients over the trials of some true classes only (for example the
congruent trials) adds terms from the alignment between factor axes. This is derived but not yet
checked numerically; subset differences are therefore best interpreted with the Gram matrix, or after
the column-centring above.

The method also requires a decoder of the LDA family. Condition-level crossnobis needs no decoder,
whereas here only classes that share a Gaussian covariance give log probabilities that are distances:
SVM or random-forest probabilities carry no such geometry, and multinomial logistic regression is
linear but not Mahalanobis. The first step must therefore stay LDA or penalized discriminant analysis,
unless the distances are computed directly. Finally, one side of each distance is a single trial, so a
trial's values are far noisier than a distance between condition means; averages over trials, or
trial-level models with enough trials, compensate for this.

### Against decoding each feature separately

Against decoding each feature with a decoder of its own, the method's strength is that one decoder
and one metric serve every model, so coefficients compare across features. Joint regression also
separates a pure rule code from rule information carried by a conjunctive code, which a decoder of the
rule alone would read as well. Models can be added after decoding, without retraining, as long as they
are functions of the class labels, and several models are fitted at once; with $M + 1 < K$ each trial
also has residual variance and hence standard errors.

The price is paid in trials and in what can be tested. The decoder of the full design has more classes
than a decoder of one feature, which pools the trials of the other features, so its centroids are
noisier and its regularization stronger. The class design should therefore be chosen for the models
needed, and the class space expanded only where the circularity requires it. Moreover, only structure
that is a function of the decoder's classes can be seen, so the class design fixes what can be tested
and has to be planned together with the models.

### Against single-trial crossnobis computed directly

Against single-trial crossnobis computed directly, the method offers three strengths, the last two
not checked. It comes with the decoding outputs, in the metric of the decoding reported beside it. The
decoder's $K - 1$ discriminant dimensions may make the distances less noisy when the features
outnumber the trials of a class. And the penalty, chosen per subject and time, adapts the metric to
the signal-to-noise, although its other side is the second weakness below.

The direct computation, in turn, avoids two weaknesses. The first is a round trip through
probabilities: the log of probabilities averaged over repeats, the floor for zero probabilities and
the priors all enter between the distances and the regression, and none of them arises when the
distances are computed directly; each can be fixed within the method (below). The second is a metric
that moves with the penalty. The penalty, and with it the metric and the scale of every coefficient,
is chosen per subject, time and fold, and a fold at the upper bound of the penalty measures almost
nothing (pda or lda). LDA where the features are few, a fixed penalty or a shrinkage estimate where
they are many, and cosines, which do not depend on the scale, all help.

A simulation that sets the two side by side, on the same data and with the same folds, is a candidate
to propose; it would test the two unchecked strengths.

### Shared with any cross-validated decoding or regression-based RSA

Three weaknesses are shared with any cross-validated decoding or regression-based RSA. They are no
reason to prefer one method over another, but each one has bitten a lab analysis. First, nested models
measure relative strength. When feature models are nested in conjunction models, a coefficient is the
difference between a contrast and the contrasts that contain it, and when every contrast is equally
strong, only the most specific model carries weight. Orthogonal factorial contrasts avoid this, as
does reading the strength of each contrast directly as the diagonal of the cross-validated Gram matrix
of the factor axes. Second, a factor the data code but the models leave out moves its weight onto the
models correlated with it: a rule-family code made the stimulus-response conjunction weight negative
and RULE's three times its size (Findings from other projects, 3). Every factor the design varies has
to be modelled, wanted or not; a random control vector in its place does not help. Third, random folds
by trial put trials of one block or episode in both training and test, so slow drift decodes whatever
that block makes frequent, and it shows as conjunction or action weight (Findings, 4). Folds of whole
blocks or episodes (`groupV` in `preprop_decode`) prevent this, at the price of detecting only what is
not specific to an episode.

### Fixable within the method

Four weaknesses can be fixed within the method. The first is the log of the mean probability.
Averaging probabilities over cross-validation repetitions before the logarithm (A) does more than make
the identity approximate: with folds of whole blocks it pushes every model tied to the blocks negative
(RULE by 0.05 to 0.09 in a simulation), gives false negative overlaps in the alignment measure, and
shrinks every coefficient once there is signal (Findings, 1). Where classes differ in trials,
down-sampling makes the larger classes' probabilities vary, and A favours them, by 0.1 per 10 trials in
AR (Findings, 5). The fix is the mean of the per-repetition log probabilities (B), unbiased with any
folds and any balancing. `summary_decode(..., GEO = TRUE)` in `basic_lib.R` (2026-12-01) gives it as
the geometric mean renormalized per trial, whose log differs from B by a constant per trial that the
per-trial intercept removes (derived). Where A is kept, folds of block sets (`setV` in
`preprop_decode`), each holding out one block of every class, and a balanced subset drawn once rather
than in every repeat both help.

The second is the floor for zero probabilities. It caps the distances of the most confident trials,
compressing the very trials with the strongest signal, and where LDA's probabilities saturate it
reverses the order of the farthest classes (pda or lda). Log probabilities from the discriminant
variates avoid the floor; failing that, a floor far below the probabilities that occur keeps it out of
the way. The third, unequal priors, adds $\log \pi_j$ to the offset shared by all trials, which equal
priors, by down-sampling in training, remove. The last is the choice between the coefficient and the
t per trial. The per-trial t exists only with residual degrees of freedom, is heavy-tailed with the
one or two a design usually leaves, and is not linear in the trial's pattern (Coefficient or t). The
coefficient should therefore be summarized; where t is used, its median should be taken, with the
coefficient kept beside it.

## Extension: the alignment of coding axes

Averaging the log probabilities of held-out trials by true class and centring the resulting
$K \times K$ table over both true and predicted classes removes the class offsets and the trial
constants alike, leaving the inner products between held-out class means and training centroids in the
metric $\tilde\Sigma^{-1}$. Projecting this table onto the contrasts of a factorial design gives the
cross-validated Gram matrix of the factor axes: its diagonal is the strength of each axis and its
off-diagonal entries the alignment between axes. The derivation and its validation by simulation are
in proj_dist_hold, `manuscripts/supp_alignment_method.qmd` and `analysis/simulation/`; the
validations are summarized in Findings from other projects, 2. The estimator is `gram_logprob()` in
`basic_lib.R`.

## pda or lda

The lab decodes with penalized discriminant analysis (`caret` method `pda`), which is LDA in the
metric $\Sigma_W + \lambda\Omega$, and $\lambda = 0$ is LDA. The penalty sets the metric of every
distance, and so the scale of every coefficient: whether it is near zero, fixed, or chosen anew per
fold decides what an average over trials, folds or subjects means. The evidence so far is from
proj_conj_eegmri (`scratch/PLAN_MRIDECODE.md`, 2026-10-23 to 2026-10-27).

- EEG has few features for its trials (100 to 155 in the lab's decoders). Its decoders
  take `caret`'s default grid (0, 1e-4 and 0.1) and choose by accuracy with oneSE, which counts a
  smaller penalty as simpler, so they sit close to LDA.
- MRI has more voxels than training trials (a median of 309 voxels per parcel against 248 training
  betas), so $\Sigma_W$ is singular. LDA's probabilities saturate: in the median of 48 files, 70% of the class
  probabilities fell below 1e-10, and 82% of the predictions had a maximum above 0.99. The distances
  run to hundreds or thousands, and the 1e-10 floor moves the farthest classes nearer than the median
  one, reversing their order.
- With the penalty chosen per fold by log loss from 1e3 to 1e9, it moved by orders of magnitude. All
  32 folds of a cell chose the same penalty in only 26% and 43% of the cells, in two variants; 46% and
  33% of the cells spanned two orders or more; 48% and 36% reached the upper bound in some fold. The
  spread of the log probabilities across classes fell about tenfold for each tenfold penalty, and the
  rows at the upper bound had a spread near 1e-5, with almost uniform probabilities. Since the
  coefficients scale with it, an average over rows of different penalties mixes scales, and the PI
  decided not to give such predictions to RSA as log probabilities (2026-10-26).
- The alternatives tried there are a shrinkage LDA, with the within-class covariance shrunk to
  $(1 - \alpha) S_W + \alpha\,\mathrm{diag}(S_W)$, $\alpha$ by the formula of Schäfer and Strimmer
  (2005), no inner cross-validation, and the log probabilities computed without rounding; and its
  diagonal form ($\alpha = 1$). A shrinkage classifier in `basic_lib.R` is on hold (PI, 2026-10-25).
  Whitening by the first-level residuals before pda gives the distances of a pda whose penalty matrix
  is the residual covariance (derived there, not tried).
- In that project's step 9 EEG decoding (`Decode.R`) the penalty is chosen in the same folds that give
  the predictions, not in nested ones; its step 10 chooses within each fold's training trials.

For single-trial RSA: cosines and other ratios do not depend on the scale, coefficients do. Absolute
coefficients are compared across subjects, times and folds only where the penalty is near zero or
fixed; with many features, a fixed shrinkage is the safer metric than a penalty tuned per fold.

## Known issues in Kikumoto & Mayr (2020)

The 2020 paper introduced the method, and four of its choices have since been revised or remain to be
checked.

- **The logit scale.** Logit probabilities are not distances. On the logit scale a decoder that reads
  the features independently already gives a conjunction weight, growing with how sharply it reads
  them; on the log scale it does not (proj_dist_hold, `analysis/derivatives/eeg/group/PROVENANCE.md`,
  2026-10-14). With log probabilities the paper's results are the same (PI, 2026-10-21).
- **The conjunction model equal to the label.** In the nine-way classification the conjunction model
  is the identity of the classes, so it also measures each trial's fit to its own label and gives false
  positives when lower-order codes coexist. Kikumoto, Sameshima and Mayr (2022, Psychological Science,
  Supplementary Information) moved the models into an expanded class space, the `_Expand` scripts here.
- **The log of the mean probability.** If the paper averaged the probabilities over the repeats before
  the transform (A), two routes bias it: folds of whole blocks push the block-tied models negative
  (Findings, 1), and where classes differ in trials, down-sampling gives the larger classes higher log
  probabilities (Findings, 5), 0.1 per 10 trials in AR. When this would matter for the 2020 data is not
  known: only if its classes differed in trials and its coefficients were split by condition, or a
  predictor such as RT correlated with a class's size, for the second; only with block folds, for the
  first. The mean of the log probabilities (B) avoids both. Whether the paper used A is not checked.
- **Not yet checked against the paper's code:** whether folds were drawn by trial where the design was
  blocked (Findings, 4), and whether per-trial t or coefficients were summarized (Coefficient or t).
  This project's script of that period, `analysis/R/z_legacy/Conjunction_Simulate.R` (2020-10), takes
  the logit and summarizes the per-trial t.

## Findings from other projects

Five results of simulations and checks run in other projects from October to December 2026 hold for
single-trial RSA in general, whatever the task. Their scripts are copied to `analysis/R/` here
(2026-12-01, not run here); their runs and records stay in the projects named. Each summarizes the
mean of the per-trial coefficients unless said otherwise, and decodes with pda, oneSE and
down-sampling, as the lab's EEG.

### 1. The log of the mean probability biases block-tied models under block folds

With folds that hold out whole blocks, the log of the class probabilities averaged over the
cross-validation repeats (A, what `summary_decode` saves and `L1Model_RSA.R` and `gram_logprob` read)
pushes every model tied to the blocks negative; the mean of the per-repeat log probabilities (B) does
not. The record's account (proj_rule_seq `RESULTS.md`, 2026-11-29): B is the average of single-repeat
analyses, so its expectation does not depend on the number of repeats; A is at least B, and more so for
classes whose probability varies more across repeats; with folds of whole blocks the test trial's own
block is out of training in every repeat, so the classes sharing its block vary less. The variance
itself was not measured.

proj_rule_seq's simulation (`R/SingleTrialRSA_FoldRSA_Simulate.R` here, from its
`analysis/simulation/HAL2017_HISTORY_AR_FoldRSA_Simulate.R`; outputs in
`analysis/derivatives/sim/foldrsa/`) made the 8 PTSRCONJ classes with noise, 300 trials in
blocks of five that each hold one rule's two classes, decoded with 5 folds repeated 20 times, 20 runs at
each of three signal levels (accuracy .13, .15 and .24; chance .125). RULE's A minus B in the same fit:

| Signal | Folds of blocks | 15 folds, one block of each rule | Folds of block sets |
|---|---|---|---|
| 0 | -0.054 | -0.065 | 0.002 |
| 1 | -0.064 | -0.068 | 0.001 |
| 2 | -0.088 | -0.081 | -0.009 |

With no signal, A's RULE coefficient was -0.069 with folds of blocks and 0.013 with block sets (B:
-0.015 and 0.012). At signal 2, RULE's t over runs was 3.9, 3.8 and 4.8 with A and 5.1, 5.0 and 4.8 with
B, and the A of every model with signal (RULE, STIM, RESP, SRCONJ) lay 0.01 to 0.09 below its B in
every scheme. The PI adopted folds of block sets (`setV` in `preprop_decode`) for the AR and HR decoders
(2026-11-29); why A was kept rather than B is not recorded. Not modelled: slow drift, and AR's 48
classes.

The same gap appears in the alignment measure. On AR's own trials and folds of blocks (`R/SingleTrialRSA_Alignment12_Simulate.R`,
2026-11-27; 32 simulated participants, 48 classes, 100 features), data with no pattern gave A a
negative previous-rule strength (t -3.7) and a negative previous-next overlap (t -4.0), and two nulls
no scenario codes went to t -13.7 and -6.0; with B these were 0.9, 1.7, -1.4 and -0.3. With the three
roles in orthogonal planes, A found a previous-next overlap of cos -0.38 (t -5.2), B one of -0.04
(t -0.7). The 12-condition decoder was hardly affected. This result is in the run's log only
(proj_rule_seq `analysis/derivatives/sim/alignment12/`), and the run was not repeated with block sets.

### 2. The Gram estimator recovers set alignments, and its cosine needs a gate

Two simulations set the angle between factor axes and read it back with `gram_logprob()` from A, with
random folds:

| | proj_dist_hold, 2026-10-20 | proj_rule_seq, 2026-11-15 |
|---|---|---|
| Script | its `analysis/simulation/TDSCONJ_Alignment_Simulate.R` | `R/SingleTrialRSA_Alignment_Simulate.R` here |
| Classes | 8 (TDSCONJ, 2 x 2 x 2) | 9 (current x previous rule, 3 x 3) |
| Features, trials | 155; 100 per class | 100; 340 per repeat cell, 170 per switch cell |
| Noise | accuracy .145 (chance .125) | current-rule accuracy .38 (chance .33) |
| Simulated participants | 160 per angle | 160 per scenario |
| Set cosine | 0, 0.2, 0.5 | 1, 0, -0.5 |
| Group cosine | 0.08, 0.19, 0.53 | 1.003, -0.017, -0.520 |
| Without noise | exact | exact |
| Nulls | 61 orthogonal pairs: t centred on 0, SD 0.74 to 0.90, none beyond 1.96 | \|t\| at most 1.19 |
| Record | its `manuscripts/supp_alignment_method.qmd`; `analysis/derivatives/sim/alignment/PROVENANCE.md` | its `RESULTS.md`, 2026-11-15 |

At proj_dist_hold's accuracy the expected t of a cosine of 0.2 is 1.05, 1.48 and 2.93 at 20, 40 and 157
participants, and of a cosine of 0.5 2.27, 3.22 and 6.37: an alignment of 0.5 is detectable in one
experiment, one of 0.2 only pooled. With no pattern in either role the cosine came out as 2.15, a ratio
of two strengths near zero; the PI's rule (2026-11-17, proj_rule_seq) is to report a cosine only where
both strengths are significant.

Roles whose indicators are correlated are estimated together. In AR the previous rule is tied to both
labels of a nine-cell decoder, so contrasts read one role at a time mix in the others; the three roles'
indicators have full rank in the 12 conditions, and `R/SingleTrialRSA_Alignment12_Simulate.R` regresses them together
through their pseudo-inverse (Dorrell et al. 2026, version 1, Appendix E.4; proj_rule_seq `RESULTS.md`,
2026-11-27).

The functions are in the lab's `lib_R` since 2026-12-01: `gram_logprob()`, `factorial_contrasts()` and
`gram_cosine()` in `basic_lib.R`, `sim_axes_by_cosine()` and `sim_trials_on_axes()` in
`conj_simulation_lib.R` (proj_dist_hold's `design_contrasts()`, `gram_cos()`, `make_axes()` and
`gen_axes_data()`, renamed).

### 3. A factor left out of the models moves its weight onto correlated models

proj_conj_eegmri's simulation (`R/SingleTrialRSA_RuleFamily_Simulate.R` here, from its
`analysis/simulation/EEGMRI_RuleAction_Simulate_RuleFamily.R`, 2026-10-26; outputs in its
`analysis/derivatives/simulation/sim_rule_family_noise2.5.csv`, read in `scratch/PLAN_MRIDECODE.md`;
its PROVENANCE says "Verified: not yet") was built from this project's `Conjunction_Simulate_F_Expand_4rules.R` (now `SingleTrialRSA_PTSRCONJ_Simulate.R`):
8 PTSRCONJ classes, 2000 trials, 5 folds repeated 10 times, A, noise 2.5, 10 replicates per scenario, and
a rule-family code that pairs the rules two by two (V-H and CW-CCW). Means over replicates, with each
replicate's t over its 2000 trials:

| Scenario | Fit | RULE | SRMAP |
|---|---|---|---|
| Family, no S-R code | 5 models | 2.01 (t 28.8) | -1.37 (t -15.6) |
| Family, no S-R code | 5 models + a random control | 2.12 (16.5) | -1.52 (-9.3) |
| Family, no S-R code | 5 models + FAMILY | 0.67 (11.0) | -0.04 (-0.5) |
| Family and S-R code | 5 models | 2.01 (28.4) | -0.70 (-6.7) |
| Family and S-R code | 5 models + FAMILY | 0.68 (10.7) | 0.63 (6.4) |
| S-R code, no family | 5 models | 0.68 (15.1) | 0.56 (6.5) |
| S-R code, no family | 5 models + FAMILY | 0.67 (10.9) | 0.58 (6.1) |

The S-R rows are at the middle of the three S-R strengths, where the S-R code is as strong as the
others. Left out, the family code triples RULE and turns SRMAP negative even with no S-R code; modelled,
it returns both, and costs SRMAP almost nothing where there is no family (t 6.5 to 6.1) though it costs
RULE some (15.1 to 10.9). At equal strength SRMAP's t (6.5) is a third to a half of the other models'
(15 to 19, as the record gives them), since SRMAP contrasts one class with one class.

The first run averaged each trial's probabilities over all three lambdas of caret's pda grid (0, 1e-4
and 0.1), which `savePredictions = TRUE` keeps, rather than taking the chosen lambda alone as
`summary_decode()` does (the original script's line 56; found 2026-12-03). proj_conj_eegmri fixed the
original and ran it again the same day at the chosen lambda, with the same seed
(`sim_rule_family_bestlambda_noise2.5.csv`). Over all 170 rows (scenario, fit and replicate) the
accuracy is identical, and the weights differ by at most 4.2e-5 and the t by at most 1.6e-4, so the
table holds for either. Probably, with 2000 trials against a few dozen features, the three lambdas
barely change the probabilities; the run does not save which lambda was chosen, so this is unchecked.

### 4. Folds by trial leak slow drift into conjunction weights

This one is a check on real data, not a simulation (proj_credit_gllc `RESULTS.md`, section 2,
2026-10-13). In that task the state-to-action mapping is fixed within an episode, so random folds by
trial put an episode's trials in both training and test, and slow drift that identifies the episode
decodes the conjunctions or actions it makes frequent. On one participant (A510), the conjunction weight
was .122 to .143 in four windows; with the labels shuffled across the session it was -.005 to .021, and
shuffled within blocks .080 to .122. STATE fell from .45 to .01 with the within-block shuffle. Folds by
episode (`groupV` in `preprop_decode`) were adopted for the study. The check's code was not kept. No
simulation in this project can show the leak, since every one draws independent noise for each trial; a
simulation with drifting noise, comparing folds by trial with folds by block, is a candidate to propose.

### 5. Down-sampling with the log of the mean favours the classes with more trials

When the decoder's classes differ in their numbers of trials, A gives the larger classes higher log
probabilities. Down-sampling in `caret`, and `preprop_decode`'s `balanceV`, draw a new subset of every
larger class in each repeat, while the smallest class trains on the same trials every time; a larger
class's probability therefore varies across the repeats and the smallest's does not, and A exceeds B
the more a probability varies. A class at 0.04 in all 20 repeats has A = B = -3.22; one at 0.03 in 15
repeats and 0.10 in 5 has B = -3.21 but A = -3.05. It is the second route to the gap of Finding 1:
there the folds made the variation differ between classes, here the balancing does.

proj_rule_seq found it in AR's data (`RESULTS.md`, 2026-12-01): in the 24 SQPTCONJ classes, of 57 to 94
trials, a class's mean log probability over all trials followed its trials (r 0.78; 0.096 per 10
trials), and split by sequence type and position it showed as the BSPOS, SEQCAT and SEQCAT x BSPOS
coefficients; TSCONJ's classes, near equal in trials, showed none. Its simulation
(`analysis/simulation/HAL2017_HISTORY_AR_ClassSize_Simulate.R`, 2026-12-01; outputs and record in
`analysis/derivatives/sim/classsize/`) decoded noise only, 100 features, on the trials, classes, blocks
and folds of 8 AR participants, two draws each, as `Decode.R` does:

| Balancing | Way | Bias per 10 trials | t | Spread of BSPOS over conditions |
|---|---|---|---|---|
| None (`Decode.R`'s down-sampling) | A | 0.100 | 13.6 | 0.49 |
| None | B | 0.000 | -0.1 | 0.25 |
| A subset redrawn in every repeat (`balanceV`) | A | 0.100 | 12.7 | 0.51 |
| A subset redrawn in every repeat | B | 0.000 | 0.1 | 0.24 |
| One subset drawn once | A | 0.012 | 1.3 | 0.26 |
| One subset drawn once | B | 0.011 | 1.2 | 0.26 |

The data had 0.096 per 10 trials and a BSPOS spread of 0.45. B, or a balanced subset drawn once,
removes the bias; redrawing a subset in every repeat does not. Since that day `summary_decode()` in
`basic_lib.R` takes `GEO = TRUE` for B. A subset drawn once costs trials (AR's
SQPTCONJ keeps 79%, 66% at least), and what B or that subset costs in power was not simulated.
`R/SingleTrialRSA_ClassSize_Simulate.R` here is a generic form of the simulation (2026-12-01, not run): the 8 PTSRCONJ
classes made with set sizes, folds by trial, and a layout whose class sizes follow the stimulus, to see
whether the bias then shows as the stimulus model.

When it matters: only where the classes differ in trials and A is used. Then it appears when
coefficients are split by conditions whose classes differ in size, and in any predictor that correlates
with a class's size; in the simulation, pooled over all conditions, no model's mean differed from zero
(\|t\| at most 1.8) except the class RT's (t -4.9 and -5.0), which took up the bias. Pooled over
conditions of balanced classes it mostly cancels.

## Coefficient or t

The per-trial summary differs between the scripts. This project's `_CONJ_E_`, `_PTSRCONJ_`
and `_TSNCONJ_` scripts read each trial's t; `SingleTrialRSA_SIMON_Simulate.R` reads the coefficient, though its
axis says t-values; FoldRSA, RuleFamily and the lab's EEG RSA (`L1Model_RSA.R`, as FoldRSA's header
says) read the mean of the per-trial coefficients; the alignment measures fit no per-trial regression.

The per-trial t divides the coefficient by the trial's residual standard deviation and a constant of the
design, $t_j = \beta_j / (\hat\sigma \sqrt{c_{jj}})$, with $c_{jj}$ the diagonal of $(X^\top X)^{-1}$,
the same for every trial of a class. Four consequences follow; they are derived, and checked
numerically only where said:

- It exists only with residual degrees of freedom, $K - M - 1$, which are few: 2 for PTSRCONJ (8
  classes, 5 models), 1 with FAMILY added, none in a saturated design. A t with 2 degrees of freedom has
  no variance and one with 1 no mean, so a mean of per-trial t is ruled by the trials that happen to fit
  best; FoldRSA summarized the median.
- It is unchanged when the trial's whole vector is scaled, so a shrinkage of every model at once
  cancels and a bias in one model does not. FoldRSA's saved per-run medians of the per-trial t
  (`HAL2017_HISTORY_AR_FoldRSA_Simulate_runs.csv`, column `tmed`; A minus B per run, then the mean and
  t over the 20 runs, computed 2026-12-01) show both. RULE's A minus B with folds of blocks was -0.024
  (t -4.2), -0.020 (-5.0) and -0.033 (-4.9) at signals 0, 1 and 2, and with block sets 0.002, -0.002
  and -0.002 (\|t\| at most 0.4). At signal 2 with folds of blocks, STIM's, RESP's and SRCONJ's A minus B
  was -0.011 to 0.008 (\|t\| at most 1.6), against -0.08 to -0.09 (t -5.7 to -7.8) on coefficients. The
  block bias survives t; the shrinkage does not.
- It is not linear in the trial's pattern, since $\hat\sigma$ is not, so the log scale's strength, that
  averages and regressions keep their meaning, is lost; a t is not a distance.
- $c_{jj}$ differs between models, larger for a contrast of few classes (SRMAP, one class against one),
  so t rescales the models against each other by a constant.

Not checked: whether the mean t and the mean coefficient differ in power or false positives in any other
setting. Comparing the two summaries on the same runs is a candidate; RuleFamily keeps only coefficients
and their t over trials.

## References

<!-- Listed from memory; volumes and pages left out until each entry is checked against its source. -->

Dorrell, W., et al. (2026). Version 1, Appendix E (as cited in proj_rule_seq `RESULTS.md`; not checked here).

Hastie, T., Buja, A., & Tibshirani, R. (1995). Penalized discriminant analysis. *Annals of Statistics*.

Kikumoto, A., & Mayr, U. (2020). Conjunctive representations that integrate stimuli, responses, and rules are critical for action selection. *PNAS*.

Walther, A., et al. (2016). Reliability of dissimilarity measures for multi-voxel pattern analysis. *NeuroImage*.
