# SingleTrialRSA_RuleFamily_Simulate.R: copied on 2026-12-01 from proj_conj_eegmri analysis/simulation/EEGMRI_RuleAction_Simulate_RuleFamily.R (PI, 2026-12-01), with only the places it reads
# and writes changed, and (2026-12-03, PI) its probabilities taken at the chosen lambda only, where the original averages
# over all three; its runs and their record (analysis/derivatives/simulation/PROVENANCE.md, scratch/PLAN_MRIDECODE.md) stay in that project. Not run here.
# EEGMRI_RuleAction_Simulate_RuleFamily
# Does a rule-family code (V-H, CW-CCW) make SRMAP negative in single-trial RSA? (scratch/PLAN_MRIDECODE.md)
# Data and analysis as proj_rsa_sim/analysis/R/Conjunction_Simulate_F_Expand_4rules.R (now SingleTrialRSA_PTSRCONJ_Simulate.R; 8 PTSRCONJ
# classes, 2000 trials, one 8-unit block per feature from the model matrices plus noise, pda with
# 5-fold CV repeated 10 times, probabilities averaged over repeats, log, lsfit per trial), with:
#   A  rule + stim + resp + SR conjunction            (that script's data)
#   B  rule + stim + resp
#   C  rule + stim + resp + rule family (class positions {1,2} and {3,4}: V-H and CW-CCW in both groups)
#   D  rule + stim + resp + rule family + SR conjunction (can a fit with FAMILY still find SRMAP?
#      PI, 2026-10-26: SRMAP near 0 in the MRI fit with EASY/HARD)
# Every scenario is fitted with the five models and with FAMILY added; C also with a control vector
# (8 random z values per replicate, in place of a per-condition accuracy). The noise is raised from
# that script's .5, at which the decoder is near perfect, to SIM_NOISE (2.5 unless set); the
# conjunction's is SR times that (A and D at each of SR: .5 as there, then weaker).
# Each scenario is repeated 10 times; per replicate, the mean of the per-trial coefficients and its
# t over trials (mean / SE), as the MRI fit's estimates are summarised.
# Run with analysis/ as the working folder (SIM_NOISE=1.5 Rscript R/SingleTrialRSA_RuleFamily_Simulate.R); the
# models are configs/rsa_models/PTSRCONJ (byte for byte proj_conj_eegmri's, checked 2026-12-01);
# the results go to analysis/derivatives/sim/rulefamily/
# =============================================================
library(data.table)
library(caret)
library(doParallel)

Dir_M <- getwd()
source(file.path(Dir_M, "configs", "paths.R"))
DIR_RSAMODEL <- file.path(DIR_RSAMODELS, "PTSRCONJ")
DIR_OUT <- file.path(DIR_DERIV, "sim", "rulefamily")
dir.create(DIR_OUT, recursive = TRUE, showWarnings = FALSE)
registerDoParallel(makePSOCKcluster(max(1, detectCores() - 2)))

# Models, and the units of each feature as the simulation script makes them (x/x)
M <- lapply(c(RULE = "RULE_M", STIM = "STIMPOS_M", RESP = "RESP_M", SRMAP = "SRMAP_M", RSRMAP = "RSRMAP_M"),
            function(f) as.matrix(read.table(file.path(DIR_RSAMODEL, paste0(f, ".txt")))))
ind <- lapply(M, function(x) (x > 0) * 1)
fam <- rep(c(1, 1, 2, 2), 2); ind$FAMILY <- outer(fam, fam, "==") * 1
M$FAMILY <- ind$FAMILY / 4 # scaled as STIM (4 classes share it)
control <- trainControl(method = "repeatedcv", number = 5, repeats = 10, p = 0.75, selectionFunction = "oneSE",
                        classProbs = TRUE, allowParallel = TRUE, savePredictions = TRUE)
ntrial <- 2000; nc <- 8
FIVE <- c("RULE", "STIM", "RESP", "SRMAP", "RSRMAP")
NOISE <- as.numeric(Sys.getenv("SIM_NOISE", "2.5"))
SR <- c(.5, 1, 2)
scen <- c(setNames(lapply(SR, function(r) list(f = c("RULE", "STIM", "RESP", "SRMAP"), s = NOISE * c(1, 1, 1, r))), paste0("A", SR)),
          list(B = list(f = c("RULE", "STIM", "RESP"), s = NOISE * c(1, 1, 1)),
               C = list(f = c("RULE", "STIM", "RESP", "FAMILY"), s = NOISE * c(1, 1, 1, 1))),
          setNames(lapply(SR, function(r) list(f = c("RULE", "STIM", "RESP", "FAMILY", "SRMAP"), s = NOISE * c(1, 1, 1, 1, r))), paste0("D", SR)))

# Trials from the features' units plus noise, decoded; the held-out log probabilities
simulate <- function(feats, sds) {
  lab <- rep(1:nc, length.out = ntrial)
  X <- do.call(cbind, Map(function(f, s) ind[[f]][lab, ] + matrix(rnorm(ntrial * nc, 0, s), ntrial), feats, sds))
  colnames(X) <- paste0("u", seq_len(ncol(X)))
  d <- data.frame(LABEL = LETTERS[lab], X)
  m <- suppressWarnings(train(LABEL ~ ., data = d, method = "pda", metric = "Accuracy", trControl = control))
  p <- as.data.table(m$pred)[lambda == m$bestTune$lambda, c("rowIndex", LETTERS[1:nc]), with = FALSE][, lapply(.SD, mean), by = rowIndex][order(rowIndex)]
  P <- as.matrix(p[, LETTERS[1:nc], with = FALSE]); P[P == 0] <- 1e-10; P[P == 1] <- 1 - 1e-10
  list(L = log(P), lab = lab[p$rowIndex], acc = mean(max.col(P) == lab[p$rowIndex]))
}

# Per trial the coefficients of the models (and of a control, if given); their mean and t over trials
fit <- function(s, models, ctr = NULL) {
  B <- t(sapply(seq_len(nrow(s$L)), function(i) {
    X <- sapply(M[models], function(x) x[, s$lab[i]]); if (!is.null(ctr)) X <- cbind(X, CTR = ctr)
    coef(lsfit(X, s$L[i, ]))[models]
  }))
  c(setNames(colMeans(B), paste0(models, "_b")), setNames(colMeans(B) / (apply(B, 2, sd) / sqrt(nrow(B))), paste0(models, "_t")))
}

set.seed(2026)
out <- rbindlist(lapply(names(scen), function(k) rbindlist(lapply(1:10, function(rep) {
  s <- simulate(scen[[k]]$f, scen[[k]]$s)
  rows <- list(data.table(scenario = k, fit = "5 models", rep = rep, acc = s$acc, t(fit(s, FIVE))),
               data.table(scenario = k, fit = "5 + FAMILY", rep = rep, acc = s$acc, t(fit(s, c(FIVE, "FAMILY")))))
  if (k == "C") rows[[3]] <- data.table(scenario = k, fit = "5 + CTR", rep = rep, acc = s$acc, t(fit(s, FIVE, as.numeric(scale(rnorm(nc))))))
  rbindlist(rows, fill = TRUE)
}), fill = TRUE)), fill = TRUE)
fwrite(out, file.path(DIR_OUT, sprintf("sim_rule_family_noise%s.csv", NOISE)))

# Summary: mean over the 10 replicates
options(width = 200)
cat("== noise", NOISE, ": mean over 10 replicates; t = mean coefficient / SE over 2000 trials\n")
print(out[, c(list(acc = round(mean(acc), 3)), lapply(.SD, function(x) round(mean(x), 2)),
              list(SRMAP_t_neg = sum(SRMAP_t < -2), SRMAP_t_pos = sum(SRMAP_t > 2))),
          by = .(scenario, fit), .SDcols = c(paste0(FIVE, "_t"), "FAMILY_t")])
print(out[, lapply(.SD, function(x) signif(mean(x), 2)), by = .(scenario, fit), .SDcols = c(paste0(FIVE, "_b"), "FAMILY_b")])
