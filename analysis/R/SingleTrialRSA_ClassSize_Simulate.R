# SingleTrialRSA_ClassSize_Simulate: with no signal, does the decoder give each class a log probability that follows the
# class's number of trials, through A (the log of the probability averaged over the CV repeats, as
# summary_decode saves it) or B (the mean of the log probabilities)? Which balancing removes it: none
# (caret's down-sampling alone), redraw (preprop_decode's balanceV: a balanced training subset drawn again
# in every repeat) or fixed (one balanced subset drawn once, the other trials left out)? And where the class
# sizes follow a factor of the design, does the bias show as that factor's model?
# Model: proj_rule_seq analysis/simulation/HAL2017_HISTORY_AR_ClassSize_Simulate.R (2026-12-01; its run and
# record in that project's analysis/derivatives/sim/classsize/). Changed, to a generic form (PI, 2026-12-01):
# the trials are made here, not taken from AR: the 8 PTSRCONJ classes of SingleTrialRSA_FoldRSA_Simulate.R, each with the
# number of trials a layout sets, in random order; folds by trial, caret's own stratified ones (and, for
# redraw, preprop_decode's without groupV), so that the block folds of the note's Finding 1 do not enter;
# two layouts, "spread",
# whose class sizes are balanced over rule, stimulus and response, and "aligned", whose sizes follow the
# stimulus; the RSA on the five PTSRCONJ models, plus, in "spread", the class's size (CN, scaled) in place
# of AR's class RT (in "aligned" CN equals the stimulus model and is left out); read out the class bias
# against the class's trials and each model's coefficient pooled over trials. Not run yet (2026-12-01).
# Run from analysis/: nohup Rscript R/SingleTrialRSA_ClassSize_Simulate.R > <log> 2>&1 &
# =============================================================
#Removing evrything from workspace
graphics.off()
rm(list = ls(all = TRUE))

#Setting up directory
Dir_M <- getwd()                                   # run with analysis/ as the working folder
source(file.path(Dir_M, "configs", "paths.R"))

# Load libraries
library(data.table)
library(foreach)
library(doMC)
library(caret)
source(file.path(Dir_R, "basic_lib.R"))

# Classification setting, as the lab's Decode.R
method<-'pda';
formula<-as.formula('LABEL ~ .')
metric<-"Accuracy";
control<-trainControl(method="repeatedcv",
                      number=5,repeats=20,
                      selectionFunction = "oneSE", sampling = "down",
                      classProbs=TRUE,allowParallel=TRUE,savePredictions=TRUE)

# Settings ======================================================
# Trials per class, in PTSRCONJ's order: classes 1-4 are rules 1-4 with stimulus 1, classes 5-8 with stimulus 2
layouts <- list(spread  = c(40, 60, 70, 90, 90, 70, 60, 40),   # 130 a rule, 260 a stimulus, 260 a response
                aligned = c(90, 90, 90, 90, 40, 40, 40, 40))   # stimulus 1's classes the larger
useCN <- c(spread = TRUE, aligned = FALSE)  # the class size as a model; in "aligned" it equals STIMPOS (rank checked 2026-12-01)
nrun <- 10                          # noise draws per layout
nfeat <- 100                        # features, as AR's 5 bands x 20 electrodes
schemes <- c("none", "redraw", "fixed")
nCores <- 6
dir_out <- file.path(DIR_DERIV, "sim", "classsize")
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

#======================================================================================================
#Load RSA Models
#======================================================================================================
md <- file.path(DIR_RSAMODELS, "PTSRCONJ")
mlist <- list.files(md, pattern = "_M[.]txt$")
mL <- lapply(mlist, function(f) as.matrix(read.table(file.path(md, f), header = FALSE)))
names(mL) <- sub("_M[.]txt$", "", mlist)
nclass <- nrow(mL[[1]])

registerDoMC(nCores)
biasL <- list(); coefL <- list(); runL <- list()
for (lay in names(layouts)) {
  n_full <- layouts[[lay]]
  stopifnot(length(n_full) == nclass)
  CN <- scale(n_full)[, 1]                         # the class's size as a model over the classes, as AR's class RT

  for (run in seq_len(nrun)) {
#======================================================================================================
# Generate data: Gaussian noise, no signal, the classes' trials in random order
#======================================================================================================
    set.seed(1000 * match(lay, names(layouts)) + run)
    tr <- data.table(LABEL = sample(rep(seq_len(nclass), n_full)))[, idx := .I]
    X <- matrix(rnorm(nrow(tr) * nfeat), nrow(tr))
    # The fixed subset: each class cut to the smallest class's trials, drawn once
    keep <- sort(tr[, .(i = idx[sample(.N, min(n_full))]), by = LABEL]$i)

    for (sc in schemes) {
#======================================================================================================
# #Run classification, folds by trial
#======================================================================================================
      rows <- if (sc == "fixed") keep else tr$idx
      d0 <- tr[rows]
      pp <- preprop_decode(data.table(LABEL = d0$LABEL), NULL,
                           list(filtIDX = rep(TRUE, nrow(d0)), modelV = "LABEL",
                                balanceV = if (sc == "redraw") "LABEL" else NA,
                                groupV = NA, cutV = NA, controlL = control))
      stopifnot(identical(match(as.character(pp[[1]]$LABEL), LETTERS), d0$LABEL))
      # Folds: without groupV or balanceV preprop_decode returns none, and caret's own stratified folds are
      # used; with balanceV (redraw) it returns each repeat's folds of a balanced subset, and caret predicts
      # the trials left out of that subset in every fold of the repeat (its default indexOut)
      ctl <- control
      if (length(pp[[4]]) > 0) {ctl$index <- pp[[4]]}
      d <- data.table(LABEL = pp[[1]]$LABEL, data.table(X[rows, ]))
      m <- train(formula, data = d, method = method, metric = metric, trControl = ctl)

      # A and B per trial, for the chosen lambda only (summary_decode)
      pr <- as.data.table(m$pred)[lambda == m$bestTune$lambda]
      cls <- levels(d$LABEL)
      WL <- list(A = pr[, lapply(.SD, function(v) log(max(mean(v), 1e-10))), by = rowIndex, .SDcols = cls],
                 B = pr[, lapply(.SD, function(v) mean(log(pmax(v, 1e-10)))), by = rowIndex, .SDcols = cls])
      for (way in names(WL)) {
        W <- WL[[way]][order(rowIndex)]
        obs <- d0$LABEL[W$rowIndex]
        Y <- as.matrix(W[, ..cls])
        b <- colMeans(Y); b <- b - mean(b)           # the class bias, centred over the classes
        tag <- paste(lay, run, sc, way)
        biasL[[tag]] <- data.table(layout = lay, run = run, scheme = sc, way = way, class = seq_len(nclass),
                                   n_full = n_full, n_used = tabulate(obs, nclass), bias = b)
#======================================================================================================
# RSA: each trial's log probabilities on its class's models (and, in "spread", the class size)
#======================================================================================================
        co <- rbindlist(lapply(seq_len(nclass), function(cc) {
          i <- which(obs == cc)
          Xc <- sapply(mL, function(mm) mm[, cc])
          if (useCN[[lay]]) {Xc <- cbind(Xc, CN = CN)}
          Bc <- lsfit(Xc, t(Y[i, , drop = FALSE]))$coefficients[-1, , drop = FALSE]
          data.table(class = cc, model = rownames(Bc), coef = rowMeans(Bc), ntr = length(i))
        }))
        coefL[[tag]] <- co[, .(coef = weighted.mean(coef, ntr)), by = model
                           ][, `:=`(layout = lay, run = run, scheme = sc, way = way)]
        runL[[tag]] <- data.table(layout = lay, run = run, scheme = sc, way = way, trials = nrow(d0),
                                  r_bias_n = cor(b, n_full), slope10 = 10 * unname(coef(lm(b ~ n_full))[2]),
                                  sd_bias = sd(b), acc = mean(pr$pred == pr$obs))
      }
      cat(format(Sys.time()), lay, "run", run, sc, "trials", nrow(d0), "accuracy", round(mean(pr$pred == pr$obs), 4), "\n")
    }
  }
}

#======================================================================================================
# Summary over runs
#======================================================================================================
runs <- rbindlist(runL); bias <- rbindlist(biasL); coefs <- rbindlist(coefL)
fwrite(runs, file.path(dir_out, "SingleTrialRSA_ClassSize_Simulate_runs.csv"))
fwrite(bias, file.path(dir_out, "SingleTrialRSA_ClassSize_Simulate_bias.csv"))
fwrite(coefs, file.path(dir_out, "SingleTrialRSA_ClassSize_Simulate_coef.csv"))
options(width = 200)
# The class bias against the class's trials (AR's data: 0.096 per 10 trials), each layout, balancing and way
res_bias <- runs[, .(r_bias_n = mean(r_bias_n), slope10 = mean(slope10), t_slope = mean(slope10) / sd(slope10) * sqrt(.N),
                     sd_bias = mean(sd_bias), acc = mean(acc), n = .N), by = .(layout, scheme, way)]
# Each model's coefficient pooled over trials, its mean and t over runs; with no signal every one should be 0
res_coef <- coefs[, .(coef = mean(coef), t = mean(coef) / sd(coef) * sqrt(.N), n = .N),
                  by = .(layout, scheme, way, model)][order(layout, model, scheme, way)]
fwrite(res_bias, file.path(dir_out, "SingleTrialRSA_ClassSize_Simulate_summary_bias.csv"))
fwrite(res_coef, file.path(dir_out, "SingleTrialRSA_ClassSize_Simulate_summary_coef.csv"))
print(res_bias, digits = 3)
print(res_coef, digits = 3)
