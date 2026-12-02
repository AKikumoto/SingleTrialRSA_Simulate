# SingleTrialRSA_Alignment12_Simulate.R: copied on 2026-12-01 from proj_rule_seq analysis/simulation/HAL2017_HISTORY_AR_Alignment12_Simulate.R (PI, 2026-12-01), with only the places it reads
# and writes changed; its runs and their record (analysis/derivatives/sim/alignment12/PROVENANCE.md, the run's log) stay in that project. Not run here.
# HAL2017_HISTORY_AR_Alignment12_Simulate (PLAN_TSSUBSPACE.md §5, analysis 1, redone from the three roles)
# Can the subspaces of the previous, current and next rule be read together from a decoder of AR's
# trials, folds holding out whole blocks as AR's Decode.R does, and do those folds bias the reading?
# Each simulated participant takes one AR participant's trials as Decode.R kept them for SEQTPOS
# (stimulus-locked): its blocks, sequences and classes. A trial's pattern is the sum of its three
# roles' rule vectors (switch: previous = DTASK, next = TASK; repeat: previous = TASK, next = DTASK),
# each role's three rules an equilateral triangle of unit vectors in a 2-D plane of N dimensions, plus
# isotropic Gaussian noise (and, with sd_block > 0, one Gaussian offset per block). Scenarios: none (no
# pattern), orth (the three roles in orthogonal planes, cos 0), shared (one plane, cos 1).
# The same trials are decoded twice with Decode.R's folds and classifier (preprop_decode: whole blocks,
# each sequence's blocks dealt evenly, seed 612; pda, 5 folds repeated 20 times, oneSE, down-sampling):
# the 48 classes of SEQTPOS and the 12 conditions of TASK x DTASK x SWITCH. Each trial's log probability
# over the 20 repeats, two ways (zero set to 1e-10): meanP, the log of the mean probability, as
# summary_decode() saves it and the RSA reads it; meanlogP, the mean of the log probabilities (2026-11-27,
# PI: the first run, meanP only, gave negative strengths with no pattern). Then gram_logprob() with
# X+' x classes, X the centred indicators of
# the three roles' rules (classes x 9): the roles regressed together (Dorrell et al. 2026 v1, Appendix
# E.4), held out, so no noise term to remove (E.6). Strength of a role = trace of its 3 x 3 block;
# overlap = sum of the 3 entries pairing the same rule in two roles; cos = overlap / sqrt(product of
# strengths). Nulls, which no scenario codes (strength, regressed the same way): SEQT within its rule
# set and SEQCAT (48 classes), the 5 dimensions of the 12 conditions outside the roles.
# NOTE:
# -written from simulation/HAL2017_HISTORY_AR_Alignment_Simulate.R (2026-11-15; PI, 2026-11-27)
# -Run from analysis/: Rscript R/SingleTrialRSA_Alignment12_Simulate.R [number of participants]
# =============================================================
graphics.off()
rm(list = ls(all = TRUE))

EXP <- "HISTORY_AR"
Dir_M <- getwd()                                   # run with analysis/ as the working folder
source(file.path(Dir_M, "configs", "paths.R"))
# The AR participants' trials it borrows (blocks, sequences, classes), read from proj_rule_seq, never written
DIR_RULESEQ <- file.path(DIR_PROJECT, "..", "..", "P.HAL2017", "proj_rule_seq")
Dir_BDATA <- file.path(DIR_RULESEQ, "analysis", "derivatives", "beh", EXP, "group")
Dir_EDATA <- file.path(DIR_RULESEQ, "analysis", "derivatives", "eeg", EXP)

library(data.table)
library(dplyr)                                     # summary_decode() uses %>%
library(caret)
library(doMC)
library(MASS)

setwd(Dir_R)
source('basic_lib.R')
setwd(Dir_M)

# Settings ======================================================
nunit <- 100        # features, as AR's EEG (5 bands x 20 channels)
sd_noise <- 4       # as the 2026-11-15 simulation
sd_block <- 0       # sd of each block's offset (0: none)
strength <- 1       # length of every rule vector, the same in the three roles
scen <- data.table(scenario = c("none", "orth", "shared"), cos_true = c(NA, 0, 1))
nsub <- 32          # simulated participants, one per AR participant (its trials)
argL <- commandArgs(trailingOnly = TRUE)
if (length(argL) >= 1) {nsub <- as.integer(argL[1])}

# Decoding as AR's Decode.R
control <- trainControl(method = "repeatedcv", number = 5, repeats = 20,
                        selectionFunction = "oneSE", sampling = "down",
                        classProbs = TRUE, allowParallel = TRUE, savePredictions = TRUE)
registerDoMC(6)
dir_out <- file.path(DIR_DERIV, "sim", "alignment12")
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

# Trials: each participant's, as Decode.R kept them for SEQTPOS (stimulus-locked) ==========
b <- fread(file.path(Dir_BDATA, "HAL2017_HISTORY_AR_BehP.txt"),
           select = c("SUBID", "BLOCK", "TRIAL", "SEQTPOS", "SEQT", "SEQCAT", "TASK", "DTASK", "SWITCH"))
b[, `:=`(PREV = fifelse(SWITCH == 1, DTASK, TASK), NEXT = fifelse(SWITCH == 1, TASK, DTASK))]
fs <- Sys.glob(file.path(Dir_EDATA, "A*", "DATASETS", "A*_SEQTPOS_pda_W4_GBLOCK_STIM_pred.rds"))[seq_len(nsub)]
trL <- lapply(fs, function(f) {
  p <- readRDS(f)
  b[unique(p[time == time[1], .(SUBID, BLOCK, TRIAL)]), on = .(SUBID, BLOCK, TRIAL)]
})

# The two decoders: classes, their roles, and the contrasts ======
k48 <- unique(b[, .(SEQTPOS, SEQT, SEQCAT, TASK, DTASK, SWITCH, PREV, NEXT)])[order(SEQTPOS)][, LABEL := SEQTPOS]
k12 <- unique(b[, .(TASK, DTASK, SWITCH, PREV, NEXT)])[order(TASK, DTASK, SWITCH)][, LABEL := .I]
stopifnot(nrow(k48) == 48, all(k48$SEQTPOS == 1:48), nrow(k12) == 12)
roleV <- c(PREV = "Previous", TASK = "Current", NEXT = "Next")
decL <- lapply(list(SEQTPOS = k48, COND = k12), function(k) {
  X <- do.call(cbind, lapply(names(roleV), function(r) sapply(1:3, function(j) (k[[r]] == j) - 1/3)))
  list(k = k, X = X, Xr = t(ginv(X)) * nrow(k))
})
Xset <- sapply(1:3, function(j) (6 - k48$TASK - k48$DTASK == j) - 1/3)
Xws <- sapply(1:12, function(j) (k48$SEQT == j) - 1/12)
Xws <- Xws - Xset %*% ginv(Xset) %*% Xws          # SEQT within its rule set (9 dimensions)
I12 <- diag(12) - 1/12
I12 <- I12 - decL$COND$X %*% ginv(decL$COND$X) %*% I12   # the 12 conditions outside the roles (5 dimensions)
decL$SEQTPOS$null <- list(SEQT_in_set = t(ginv(Xws)) * 48, SEQCAT = t(ginv(as.matrix(k48$SEQCAT - 1.5))) * 48)
decL$COND$null <- list(COND_resid = t(ginv(I12)) * 12)
cat("rank of the roles:", sapply(decL, function(d) qr(d$X)$rank), " SEQT within set:", qr(Xws)$rank,
    " conditions outside the roles:", qr(I12)$rank, "\n")
iR <- list(Previous = 1:3, Current = 4:6, Next = 7:9)
pairV <- list(c("Current", "Previous"), c("Current", "Next"), c("Previous", "Next"))
termV <- c(names(iR), sapply(pairV, paste, collapse = "-"))

# Simulate: one Gram matrix per participant, scenario and decoder ==========
runs <- CJ(sub = seq_len(nsub), scenario = seq_len(nrow(scen)))
th <- 2 * pi * (0:2) / 3                           # the triangle's angles
out <- lapply(seq_len(nrow(runs)), function(i) {
  tr <- trL[[runs$sub[i]]]
  sc <- scen$scenario[runs$scenario[i]]
  set.seed(612 + i)
  Q <- qr.Q(qr(matrix(rnorm(nunit * 6), nunit)))  # six orthonormal axes
  Tri <- lapply(1:3, function(j) Q[, 2 * j - 1:0] %*% rbind(cos(th), sin(th)))
  U <- switch(sc, none = lapply(Tri, `*`, 0), orth = Tri, shared = Tri[c(1, 1, 1)])  # previous, current, next
  names(U) <- names(roleV)
  blocks <- unique(tr$BLOCK)
  Xf <- strength * Reduce(`+`, lapply(names(roleV), function(r) t(U[[r]])[tr[[r]], , drop = FALSE])) +
    matrix(rnorm(nrow(tr) * nunit, sd = sd_noise), nrow(tr)) +
    matrix(rnorm(length(blocks) * nunit, sd = sd_block), length(blocks))[match(tr$BLOCK, blocks), , drop = FALSE]
  r <- lapply(names(decL), function(dn) {
    dc <- decL[[dn]]
    ds <- copy(tr)
    if (dn == "SEQTPOS") {ds[, LABEL := SEQTPOS]} else {ds[dc$k, LABEL := i.LABEL, on = .(TASK, DTASK, SWITCH)]}
    prepSet <- list(filtIDX = rep(TRUE, nrow(ds)), modelV = "LABEL", balanceV = NA, groupV = "BLOCK",
                    strataV = "SEQT", cutV = NA, controlL = control)
    pp <- preprop_decode(ds, NULL, prepSet)                # [[1]] the trials, labels as letters; [[4]] the folds
    ds <- pp[[1]]; foldsL <- pp[[4]]
    ctrl <- control; ctrl[["index"]] <- foldsL; ctrl[["indexOut"]] <- attr(foldsL, "indexOut")
    d <- data.table(LABEL = ds$LABEL, data.table(Xf))
    m <- train(LABEL ~ ., data = d, method = "pda", metric = "Accuracy", trControl = ctrl)
    rp <- summary_decode(m, NULL, list(PRED = TRUE))$r_prob    # probabilities averaged over the repeats
    cls <- levels(d$LABEL)
    P <- as.matrix(rp[, cls, with = FALSE])
    obs <- as.integer(d$LABEL[rp$rowIndex])
    pr <- data.table(m$pred)[get(names(m$bestTune)[1]) == m$bestTune[[1]]]   # each repeat's prediction
    lpm <- pr[, lapply(.SD, function(x) mean(log(pmax(x, 1e-10)))), by = rowIndex, .SDcols = cls][order(rowIndex)]
    stopifnot(identical(lpm$rowIndex, rp$rowIndex))
    lpL <- list(meanP = log(pmax(P, 1e-10)), meanlogP = as.matrix(lpm[, cls, with = FALSE]))
    M <- strength * Reduce(`+`, lapply(names(roleV), function(r) t(U[[r]])[dc$k[[r]], , drop = FALSE]))
    GL <- c(lapply(lpL, function(lp) gram_logprob(lp, obs, dc$Xr)),
            list(nonoise = gram_logprob(M %*% t(M), seq_len(nrow(dc$k)), dc$Xr)))  # noise-free: the class means' inner products
    rbind(rbindlist(lapply(GL, function(Gi) {
            data.table(term = termV, G = c(sapply(iR, function(j) sum(diag(Gi)[j])),
                                           sapply(pairV, function(p) sum(Gi[cbind(iR[[p[1]]], iR[[p[2]]])]))))
          }), idcol = "est"),
          rbindlist(lapply(lpL, function(lp) {
            data.table(term = names(dc$null), G = sapply(dc$null, function(C) sum(diag(gram_logprob(lp, obs, C)))))
          }), idcol = "est"))[
      , `:=`(decoder = dn, acc = mean(rp$acc), trunc = mean(P < 1e-10), nonfinite = sum(!is.finite(lpL$meanP)), ntrial = nrow(d))]
  })
  cat(format(Sys.time()), "run", i, "of", nrow(runs), "\n")
  rbindlist(r)[, `:=`(sub = runs$sub[i], SUBID = tr$SUBID[1], scenario = sc)]
})
res_sub <- rbindlist(out)
saveRDS(res_sub, file.path(dir_out, "HAL2017_HISTORY_AR_Alignment12_Simulate_runs.rds"))

# Group: one-sample t across the simulated participants; cos from the group means where both
# strengths' t pass .05 (two-sided) ==========
res <- res_sub[, .(n = .N, G = mean(G), SE = sd(G) / sqrt(.N), acc = mean(acc), trunc = mean(trunc),
                   nonfinite = sum(nonfinite)), by = .(scenario, decoder, est, term)]
res[, `:=`(t = G / SE, tcrit = qt(.975, n - 1))]
res[, cos := {
  a <- match(sub("-.*", "", term), term); z <- match(sub(".*-", "", term), term)
  fifelse(grepl("-", term) & (est == "nonoise" | (t[a] >= tcrit[a] & t[z] >= tcrit[z])), G / sqrt(G[a] * G[z]), NA_real_)
}, by = .(scenario, decoder, est)]
res <- scen[res, on = "scenario"]
saveRDS(res, file.path(dir_out, "HAL2017_HISTORY_AR_Alignment12_Simulate.rds"))
options(width = 200)
print(dcast(res, scenario + decoder + est ~ factor(term, unique(res$term)), value.var = "G"), digits = 2)
print(dcast(res[est != "nonoise"], scenario + decoder + est ~ factor(term, unique(res$term)), value.var = "t"), digits = 2)
print(dcast(res[grepl("-", term)], scenario + decoder + est ~ factor(term, unique(res$term[grepl("-", res$term)])),
            value.var = "cos"), digits = 2)
print(unique(res[est == "meanP", .(scenario, decoder, acc, trunc, nonfinite)]), digits = 3)
