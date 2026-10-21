---
status: draft
verified: "2026-10-21, the posterior against the source of mda::predict.fda (in a proj_dist_hold session); the logit artefact in proj_dist_hold (analysis/derivatives/eeg/group/PROVENANCE.md, 2026-10-14); the derivation not checked by a second reader; nothing in this note was run in this project"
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

The strengths follow from the identity above. The method yields a representational measure for every
trial, which can be related to trial-by-trial behaviour or to other neural signals, something
condition-level RSA cannot do. Its per-trial distances are cross-validated and noise-normalized by the
decoder's covariance, which suits the correlated noise of EEG. Models can be added after decoding,
without retraining, as long as they are functions of the class labels, and several models are fitted
at once; with $M + 1 < K$ each trial also has residual variance and hence standard errors. On the log
scale every per-trial value is linear in the trial's pattern, so averaging and regression keep their
meaning.

| Weakness | What it does | What helps |
|---|---|---|
| Circularity with the decoder's label | A model equal to the identity of the decoder's classes, or close to it, also measures how well the trial fits its own label, which tracks the trial's signal-to-noise | Expand the class space with a factor of no interest (for example odd versus even trials), so that the model of interest is no longer the label (the `_Expand` scripts) |
| Nested models measure relative strength | When feature models are nested in conjunction models, a coefficient is the difference between a contrast and the contrasts that contain it; when every contrast is equally strong, only the most specific model carries weight | Read the strength of each contrast directly, as the diagonal of the cross-validated Gram matrix of the factor axes |
| Trial signal-to-noise | On a trial with stronger signal every coefficient grows in proportion to its mean, so the models' trial-wise values are correlated, and a high-dimensional code (every contrast equally strong) cannot be told from an explicit code of the most specific model | Overall decodability of the trial as a covariate in trial-level models; the Gram diagonal for the mean structure |
| An offset shared by all trials | $-\tfrac12 \lVert m_j - \bar m \rVert^2_{\tilde\Sigma^{-1}} + \log \pi_j$ enters every trial's vector, is not removed by the per-trial intercept, and biases mean coefficients when centroid norms differ (unequal priors, unbalanced designs, or factor axes that are aligned) | Equal priors (down-sampling in training); centring each class column over all trials before the per-trial regression (not yet tested) |
| Subset means mix in alignment | Averaging coefficients over the trials of some true classes only (for example congruent trials) adds, through the offset above, terms from the alignment between factor axes (derived, not yet checked numerically) | Interpret subset differences with the Gram matrix, or column-centre as above |
| Requires a decoder of the LDA family | Only classes that share a Gaussian covariance give log probabilities that are distances; SVM or random-forest probabilities carry no such geometry, and multinomial logistic regression is linear but not Mahalanobis | Keep LDA or penalized discriminant analysis in the first step |
| Handling of probabilities | Probabilities averaged over cross-validation repetitions before the logarithm make the identity approximate; the floor for zero probabilities caps the distances of the most confident trials, compressing the very trials with the strongest signal | Store per-repetition log probabilities; keep the floor far below the probabilities that occur |

Three further limits are shared with any decoding analysis rather than specific to this method: only
structure that is a function of the decoder's classes can be seen, so the class design fixes what can
be tested; more classes allow richer models but leave fewer trials per class, noisier centroids and
stronger regularization; and structure left out of the models goes to the residual or onto correlated
models. A fourth is shared with any time-resolved decoding: the regularization, and hence the metric,
is tuned per subject and time bin, so absolute values are compared across subjects and times with
care.

## Extension: the alignment of coding axes

Averaging the log probabilities of held-out trials by true class and centring the resulting
$K \times K$ table over both true and predicted classes removes the class offsets and the trial
constants alike, leaving the inner products between held-out class means and training centroids in the
metric $\tilde\Sigma^{-1}$. Projecting this table onto the contrasts of a factorial design gives the
cross-validated Gram matrix of the factor axes: its diagonal is the strength of each axis and its
off-diagonal entries the alignment between axes. The derivation and its validation by simulation are
in proj_dist_hold, `manuscripts/supp_alignment_method.qmd` and `analysis/simulation/`.

## References

<!-- Listed from memory; volumes and pages left out until each entry is checked against its source. -->

Hastie, T., Buja, A., & Tibshirani, R. (1995). Penalized discriminant analysis. *Annals of Statistics*.

Kikumoto, A., & Mayr, U. (2020). Conjunctive representations that integrate stimuli, responses, and rules are critical for action selection. *PNAS*.

Walther, A., et al. (2016). Reliability of dissimilarity measures for multi-voxel pattern analysis. *NeuroImage*.
