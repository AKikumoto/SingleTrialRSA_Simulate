# PROTOCOL: proj_rsa_sim (SingleTrial_DecodeEncode_RSA_Simulate)

No session is run in this project: the work is simulation only. This file says what the
inputs and outputs are, in the place where every project says how its data come to be.

## Before the session

None: no session.

## Session flow

None: no session.

## Data

Inputs: the model-set folders under `analysis/configs/rsa_models/`, each a set of `*_M.txt` RSA model matrices
read by `loadModel_Units()` in `analysis/R/Conj_Sim_Envs.R`: `CONJ/` (4 files), `CONJ_E/` (6),
`PTSRCONJ/` (5), `PTSRCONJ_E/` (7), `SIMON/` (5), `TDSCONJ/` (10), `TSNCONJ/` (7). They are
tracked in git.

Outputs: each run writes `<sess>_simulatedDimScore.rds` into its working folder and draws its
figures on screen; none was kept in the old folder, so there is no old output to match. New
runs write to `analysis/derivatives/` (on disk only, with a `PROVENANCE.md`).
