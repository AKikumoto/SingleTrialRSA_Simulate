# SingleTrialRSA_Alignment_Simulate.R: copied on 2026-12-01 from proj_rule_seq analysis/simulation/HAL2017_HISTORY_AR_Alignment_Simulate.R (PI, 2026-12-01), with only the places it reads
# and writes changed; its runs and their record (analysis/derivatives/sim/alignment/PROVENANCE.md, RESULTS.md) stay in that project. Not run here.
# HAL2017_HISTORY_AR_Alignment_Simulate (PLAN_TSSUBSPACE.md §5, analysis 1): written in scratch/ as
# alignment3_sim.R and run on 2026-11-15; moved here on 2026-11-27 (PI) with only its places changed
# Can the overlap of the current-rule and previous-rule subspaces (3 rules each) be read from the
# held-out log probabilities of one decoder of the 9 cells (TASK x L1TASK)?
# Patterns: each role's three rules are an equilateral triangle of unit vectors in a 2-D plane of N
# dimensions; the 9 cell means are current + previous; isotropic Gaussian noise. Four scenarios set
# the previous-rule triangle: shared (the same vectors, cos 1), orth (another plane, cos 0), cyclic
# (rule k takes rule k+1's vector, cos -0.5), none (no pattern in either role).
# Decoded as AR's Decode.R (pda, 5-fold CV repeated 20 times, oneSE, down-sampling), without block
# folds; probabilities averaged over repeats, zero probabilities set to 1e-10, then gram_logprob()
# with the 9 x 6 centred indicators of the two roles. Strength of a role = trace of its 3 x 3 block;
# overlap = sum of the 3 entries pairing the same rule in the two roles; cos = overlap / sqrt(product
# of strengths). The group test is a one-sample t of the overlap across subjects.
# Derived from proj_dist_hold analysis/simulation/TDSCONJ_Alignment_Simulate.R; gram_logprob(),
# make_axes() and gen_axes_data() sourced from its alignment_sim_lib.R.
# Run from analysis/: Rscript R/SingleTrialRSA_Alignment_Simulate.R. Since 2026-12-01 make_axes() and gen_axes_data()
# are lab_R's sim_axes_by_cosine() and sim_trials_on_axes() (conj_simulation_lib.R), and gram_logprob() is basic_lib.R's
# =============================================================
graphics.off()
rm(list = ls(all = TRUE))

Dir_M <- getwd()                                   # run with analysis/ as the working folder
source(file.path(Dir_M, "configs", "paths.R"))

library(data.table)
library(tidyverse)
library(caret)
library(doMC)

setwd(Dir_R)
source('basic_lib.R')
source('conj_simulation_lib.R')
setwd(Dir_M)

# Settings ======================================================
nunit <- 100        # features, as AR's EEG (5 bands x 20 channels)
ntrial_rep <- 340   # trials per repeat cell (TASK == L1TASK), AR's median 343
ntrial_sw <- 170    # trials per switch cell, AR's median 170
sd_noise <- 4       # marginal current-rule accuracy about .38 (chance .333), AR's TASK .34 to .39
nsub <- 160         # simulated subjects per scenario
nL <- 32            # group size of AR
strength <- 1       # length of every rule vector, the same in both roles
scen <- data.table(scenario = c("shared", "orth", "cyclic", "none"), cos_true = c(1, 0, -.5, NA))
runs <- CJ(scenario = seq_len(nrow(scen)), sub = seq_len(nsub))

# Decoding as AR's Decode.R (pda, 5-fold CV repeated 20 times, oneSE, down-sampling), without block folds
control <- trainControl(method = "repeatedcv", number = 5, repeats = 20,
                        selectionFunction = "oneSE", sampling = "down",
                        classProbs = TRUE, allowParallel = TRUE, savePredictions = TRUE)
registerDoMC(6)

# Design of the 9 cells (classes 1-9 = A-I) and the centred indicators of the two roles (9 x 6)
design <- CJ(CUR = 1:3, PREV = 1:3)
C <- cbind(sapply(1:3, function(k) (design$CUR == k) - 1/3), sapply(1:3, function(k) (design$PREV == k) - 1/3))
colnames(C) <- c(paste0("CUR", 1:3), paste0("PREV", 1:3))
cls <- LETTERS[seq_len(nrow(C))]
ntrial <- ifelse(design$CUR == design$PREV, ntrial_rep, ntrial_sw)
th <- 2 * pi * (0:2) / 3                           # the triangle's angles
dir_out <- file.path(DIR_DERIV, "sim", "alignment")
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

# Simulate: one Gram matrix per subject ==========================
out <- lapply(seq_len(nrow(runs)), function(k) {
  set.seed(612 + k)
  i <- runs$scenario[k]
  Q <- sim_axes_by_cosine(nunit, diag(4))                   # four orthonormal axes
  A <- Q[, 1:2] %*% rbind(cos(th), sin(th))        # current rules 1-3
  B <- switch(scen$scenario[i], shared = A, orth = Q[, 3:4] %*% rbind(cos(th), sin(th)),
              cyclic = A[, c(2, 3, 1)], none = A)  # previous rules 1-3
  U <- cbind(A, B); colnames(U) <- colnames(C)
  s <- setNames(rep(fifelse(scen$scenario[i] == "none", 0, strength), ncol(C)), colnames(C))
  M <- C %*% (s * t(U))                            # noise-free cell means
  ds <- sim_trials_on_axes(C, U, s, ntrial, sd_noise)
  m <- train(LABEL ~ ., data = ds, method = "pda", metric = "Accuracy", trControl = control)
  rp <- summary_decode(m, NULL, list(PRED = TRUE))$r_prob   # probabilities averaged over the repeats
  P <- as.matrix(rp[, cls, with = FALSE])
  obs <- as.integer(ds$LABEL[rp$rowIndex])
  lp <- log(pmax(P, 1e-10))
  if (k %% 40 == 0) cat(format(Sys.time()), "run", k, "of", nrow(runs), "\n")
  list(acc = mean(rp$acc),
       acc_cur = mean(max.col(sapply(1:3, function(r) rowSums(P[, design$CUR == r]))) == design$CUR[obs]),
       acc_prev = mean(max.col(sapply(1:3, function(r) rowSums(P[, design$PREV == r]))) == design$PREV[obs]),
       trunc = mean(P < 1e-10), nonfinite = sum(!is.finite(lp)),
       G = gram_logprob(lp, obs, C),
       G0 = gram_logprob(M %*% t(M), seq_len(nrow(C)), C))   # noise-free: inner products of the cell means
})
saveRDS(list(runs = runs, scen = scen, out = out), file.path(dir_out, "HAL2017_HISTORY_AR_Alignment_Simulate_runs.rds"))

# Measures per subject: role strengths (traces), overlap (same-rule entries across roles), cos ======
res_sub <- rbindlist(lapply(seq_len(nrow(runs)), function(k) {
  o <- out[[k]]
  data.table(scenario = scen$scenario[runs$scenario[k]], sub = runs$sub[k],
             acc = o$acc, acc_cur = o$acc_cur, acc_prev = o$acc_prev, trunc = o$trunc, nonfinite = o$nonfinite,
             str_cur = sum(diag(o$G)[1:3]), str_prev = sum(diag(o$G)[4:6]), overlap = sum(o$G[cbind(1:3, 4:6)]),
             cos0 = sum(o$G0[cbind(1:3, 4:6)]) / sqrt(sum(diag(o$G0)[1:3]) * sum(diag(o$G0)[4:6])))
}))

# Test per scenario and measure: one-sample t across the simulated subjects, and the t expected at AR's n
res <- melt(res_sub, id.vars = c("scenario", "sub"), measure.vars = c("str_cur", "str_prev", "overlap"),
            variable.name = "measure")[, .(mean = mean(value), sd = sd(value), d = mean(value) / sd(value),
                                          t = mean(value) / (sd(value) / sqrt(.N))), by = .(scenario, measure)]
res[, (paste0("t_n", nL)) := d * sqrt(nL)]
# Cosine from the group means, only where both roles' mean strengths are positive; noise-free cosine
res_cos <- res_sub[, .(acc = mean(acc), acc_cur = mean(acc_cur), acc_prev = mean(acc_prev),
                       trunc = mean(trunc), nonfinite = sum(nonfinite),
                       cos_grp = fifelse(mean(str_cur) > 0 & mean(str_prev) > 0,
                                         mean(overlap) / sqrt(mean(str_cur) * mean(str_prev)), NA_real_),
                       cos0 = mean(cos0)), by = scenario][scen, on = "scenario"]
# Measures whose expectation is zero: false positives
res_null <- res[(measure == "overlap" & scenario %in% c("orth", "none")) | scenario == "none"]

print(res_cos, digits = 3)
print(res, digits = 3)
print(res_null, digits = 3)
saveRDS(list(res_sub = res_sub, res = res, res_cos = res_cos, res_null = res_null),
        file.path(dir_out, "HAL2017_HISTORY_AR_Alignment_Simulate.rds"))
