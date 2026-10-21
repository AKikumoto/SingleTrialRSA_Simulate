# DESIGN: proj_rsa_sim (SingleTrial_DecodeEncode_RSA_Simulate)

How reliably does the lab's single-trial decode-then-RSA procedure recover feature and
conjunction information from patterns with known structure? Written on 2026-10-06 from the
scripts' headers and settings; what they do not say is left unwritten. There is no session to
run: `PROTOCOL_proj_rsa_sim.md` says what the inputs and outputs are.

## Aim

- **What the research will achieve**: a calibration of the single-trial RSA weights under
  known ground truth, so that the conjunction weights seen in EEG can be read against what
  pure feature codes and conjunctive codes produce at the experiments' trial counts and noise
- **Why it matters**: Not written yet.
- **Approach**: generate trials from RSA model matrices with noise, decode with
  cross-validation, regress the single-trial similarity structure on the models, and repeat
  over noise levels and trial counts

## Background

The procedure is the single-trial RSA of Kikumoto & Mayr (2020, PNAS): a decoder is trained on
the trial labels, its single-trial outputs (logit-transformed probabilities) are regressed on
RSA models of the task's features and their conjunctions, and the conjunction weight is the
evidence for a conjunctive code. As the Supplementary Information of Kikumoto, Sameshima &
Mayr (2022, Psychological Science) discusses, when the model of interest is equivalent to the
decoder's target label the method can produce false positives, and does so when several
lower-order representations (stimulus, response, rule) coexist. The remedy tested here is an
expanded task space: a factor of no interest (odd versus even trials) is added, the
classification becomes 18-way instead of 9-way, and the conjunction model is no longer the
identity matrix, so it stops being equivalent to the target label. (From the README of the
project's GitHub repository, 2024 to 2025.) The logit transform is a second source of false
positives: log probabilities, not logits, are distances in the decoder's space, so that
single-trial RSA on log probabilities is single-trial crossnobis
(`manuscripts/singletrial_RSA_crossnobis.md`); with log probabilities the 2020 results are the
same (PI, 2026-10-21).

## Task design

No task is run. The model sets are the lab's tasks as RSA matrices: the conjunction task
(`CONJ`, `CONJ_E` with hierarchy and odd-even models), its position variant (`PTSRCONJ`,
`PTSRCONJ_E`), the target-distractor task (`TDSCONJ`), a congruency variant (`TSNCONJ`) and
the Simon task (`SIMON`: colour, location, response, congruency, conflict).

## Conditions and assignment

Manipulated across runs: the model set; noise in units (`noise_u`, 0.5 to 3 by 0.1); the
number of trials (`nobs`, 2000, chosen near the experiments' means); iterations (500).

## Measures

The RSA regression weights per model (feature and conjunction), and decoding accuracy, across
noise and trial counts.

## Planned comparisons

Conjunction against feature weights as noise grows; the expanded (three- and four-rule) spaces
against the basic one (Experiments 1 and 2 of the 2020 paper); congruency against the pure
features; Mahalanobis distance against logit probabilities in the second step; and, planned but
not written, the decoding approach against an encoding approach.

## Open design questions

- The script for the basic conjunction set points at model folders (`CONJ_v2`, `CONJ_v1`)
  that are not in the project; whether `CONJ/` is the same set is not verified.
- Which paper or analysis each variant was written for is not recorded.

## Context

The neighbouring `proj_dim_sim` simulates the dimensionality score on the same kinds of
codes. The real-data counterparts are the EEG conjunction projects in `P.HAL2017` and
`P.DistractorRelate`.
