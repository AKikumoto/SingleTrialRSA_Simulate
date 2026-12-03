# SingleTrialRSA_FoldRSA_Simulate.R: copied on 2026-12-01 from proj_rule_seq analysis/simulation/HAL2017_HISTORY_AR_FoldRSA_Simulate.R (PI, 2026-12-01), with only the places it reads
# and writes changed; its runs and their record (analysis/derivatives/sim/foldrsa/PROVENANCE.md, RESULTS.md) stay in that project. Not run here.
# HAL2017_HISTORY_AR_FoldRSA_Simulate: with A (the log of the probability averaged over the CV
# repeats, as summary_decode saves it and L1Model_RSA.R logs it), which folds remove the bias that
# AR's folds of whole blocks give the block-tied model, and keep its power? Folds of one block per
# rule (run 1, 2026-11-29), and folds of block sets, each set the j-th block of every rule (run 2).
# Model: proj_rsa_sim analysis/R/Conjunction_Simulate_F_Expand_4rules.R (SingleTrialRSA_PTSRCONJ_Simulate.R since 2026-12-03; commit 046b592, md5 c4bf1fa7),
# the lab's single-trial RSA simulation of 8 classes (4 rules x 2 stimuli, PTSRCONJ). Changed: the
# settings below; each block holds one rule's two classes; folds of whole blocks from preprop_decode,
# each fold taking the blocks of each rule evenly (Decode.R's groupV and strataV); the chosen lambda
# only, as summary_decode; the RSA on A and on B (the mean of the log probabilities); 20 runs of each
# signal, each decoded with both fold counts; the data made in order (%do%), so that a seed repeats them.
# Run from analysis/: Rscript R/SingleTrialRSA_FoldRSA_Simulate.R
# =============================================================
#Removing evrything from workspace
graphics.off()
rm(list = ls(all = TRUE))

#Setting up directory
Dir_M <- getwd()                                   # run with analysis/ as the working folder
source(file.path(Dir_M, "configs", "paths.R"))
Dir_RSAMODEL <- file.path(DIR_RSAMODELS, "PTSRCONJ")

# Load libraries
library(data.table)
library(tidyverse)
library(broom)
library(foreach)
library(doMC)
library(scales)
library(forcats)
library(stringr)
library(psych)
library(caret)
source(file.path(Dir_R, "basic_lib.R"))

# Classification setting, as Decode.R
method<-'pda';
formula<-as.formula(paste('LABEL ~ .'))
metric<-"Accuracy";
control<-trainControl(method="repeatedcv",
                      number=5,repeats=20,p=0.75,
                      selectionFunction = "oneSE", sampling = "down",
                      classProbs=TRUE,allowParallel=TRUE,savePredictions=TRUE)

# Settings ======================================================
nsd <- 16           # noise sd x 16: accuracy just above chance (.125)
sigV <- c(0, 1, 2)  # 0: no signal; 1, 2: the units of RULE, STIM, RESP and SRCONJ (2: RULE strong enough to detect)
ntrial <- 300       # 37.5 trials per class; AR 30 to 44 per class of SEQTPOS
blen <- 5           # 2.5 trials of each class per block, as AR (10 trials of a sequence's 4 classes)
nrule <- 4          # blocks dealt to the rules in turn: 15 blocks per rule, as AR's 15 per sequence
# Folds: block, Decode.R's; block15, one block of each rule per fold; set, whole block sets
foldT <- data.table(scheme = c("block", "block15", "set"), k = c(5, 15, 5),
                    groupV = c("BLOCK", "BLOCK", "BSET"), strataV = c("BRULE", "BRULE", NA))
nrun <- 20          # runs of each signal, each decoded with each fold scheme
dir_out <- file.path(DIR_DERIV, "sim", "foldrsa")
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

# Local functions
is.nanM <- function(x)do.call(cbind, lapply(x, is.nan))

#======================================================================================================
#Load RSA Models (adjusted for different decoding variables)
#======================================================================================================
setwd(Dir_RSAMODEL)

# Models
mlist <- list.files(pattern = ".txt")
mL<-lapply(as.list(mlist),function(f){read.table(f,header = F)})
for (m in 1:length(mlist)){assign(gsub(".txt","",mlist)[m],mL[[m]])}

# Hypothetical units
mL_S<-lapply(mL,function(x){x<-x/x;x[is.nanM(x)]<-0;x});# put all units in a same range of activation
names(mL_S)<-c("RESP","RSRCONJ","RULE","SRCONJ","STIM")
for (v in names(mL_S)){names(mL_S[[v]])<-paste0(v,"_",names(mL_S[[v]]))}
setwd(Dir_M)

# Blocks: each holds one rule, its two stimuli in turn (the turn carried across the rule's blocks)
BLOCK <- ceiling(seq_len(ntrial) / blen); BRULE <- rep(1:nrule, length.out = max(BLOCK))[BLOCK]
LABEL <- BRULE + 4 * (rowid(BRULE) %% 2)
BSET <- rowid(BRULE[!duplicated(BLOCK)])[BLOCK]   # block set j: the j-th block of every rule
ncontext<-dim(RESP_M)[1];

registerDoMC(6)
outL <- list()
for (sig in sigV) {
  for (run in seq_len(nrun)) {
#======================================================================================================
# Generate data using hypothetical units (8 units for each feature = 32 units)
#======================================================================================================
set.seed(100 * sig + run)
ds<-data.table(LABEL=LABEL)

r<-foreach(i=1:ntrial) %do%{
  # 8 hypothetical units (V1~V8) for each feature
  cl <- ds$LABEL[i] #cl <- sample(ds$LABEL,1);# permutation test
  rule_s <- sig * mL_S[["RULE"]][cl,] + rnorm(ncontext,0,.5 * nsd);
  stim_s <- sig * mL_S[["STIM"]][cl,] + rnorm(ncontext,0,.5 * nsd);
  resp_s <- sig * mL_S[["RESP"]][cl,] + rnorm(ncontext,0,.5 * nsd);
  conj_low_s <- sig * mL_S[["SRCONJ"]][cl,] + rnorm(ncontext,0,.25 * nsd);
  obs <- cbind(rule_s,stim_s,resp_s,conj_low_s); # signal (Adjust this part!)
}

ds <- cbind(ds,bind_rows(r))
ds[, LABEL:=LETTERS[ds$LABEL]]

for (sc in seq_len(nrow(foldT))) {
k <- foldT$k[sc]
#======================================================================================================
# #Run classification
#======================================================================================================
# Folds of whole blocks or block sets (preprop_decode sets its own seed, so the folds are the same in every run)
set.seed(10000 * k + 100 * sig + run)
control$number <- k
pp <- preprop_decode(data.table(LABEL = ds$LABEL, BLOCK = BLOCK, BRULE = BRULE, BSET = BSET), NULL,
                     list(filtIDX = rep(TRUE, ntrial), modelV = "LABEL", balanceV = NA, groupV = foldT$groupV[sc],
                          strataV = foldT$strataV[sc], cutV = NA, controlL = control))
stopifnot(identical(as.character(pp[[1]]$LABEL), as.character(ds$LABEL)))
control$index <- pp[[4]]; control$indexOut <- attr(pp[[4]], "indexOut")
m <- train(formula, data=ds, method=method, metric=metric, trControl=control);

# #Summarize results, for the chosen lambda only (summary_decode)
rrL <- list()
for (way in c("A", "B")) {  # A: log of the mean P over the repeats (summary_decode); B: mean of log P
pred<-m$pred %>% data.table();
pred <- pred[lambda == m$bestTune$lambda]
pred[,acc:=(pred==obs)*1]
if (method=="pda"){pred[,c("pred","obs","lambda","Resample"):=NULL]}
if (way == "B") {pred[, (levels(m$pred$obs)) := lapply(.SD, function(x) log(pmax(x, 1e-10))), .SDcols = levels(m$pred$obs)]}
pred<-pred[,lapply(.SD, mean),by="rowIndex"][order(rowIndex)]

# #Reshape data and prepar
mesVs <- colnames(pred)[colnames(pred) %in% LETTERS]
idVs <- colnames(pred)[!colnames(pred) %in% c(mesVs,"acc")]
castF1 <- paste0("CLASS~",paste0(idVs[!idVs %in% c("SUBID")],collapse="+"))
pred <- data.table::melt(pred,id.vars = idVs,measure.vars=mesVs,variable.name="CLASS",value.name="PP")
pred <- merge(rowid_to_column(ds,'rowIndex')[,c("rowIndex","LABEL")],pred,by="rowIndex")

# # Logit transform
pred[,obs:=as.numeric(as.factor(pred$LABEL))]
if (way == "A") {
pred[PP==0,PP:=1e-10]
pred[PP==1,PP:=1-(1e-10)]
pred[,PP:=log(PP)]
}

#======================================================================================================
# RSA
#======================================================================================================
cc<-1
clist <-unique(pred$obs)

results<-
  foreach(cc=clist) %dopar% {
    d<-pred[obs==cc,];
    predF<-data.table::dcast(d,castF1, value.var="PP")

    # TSRCCONJ: Cue x rule x stim/resp
    predF$RULE_RSA<-RULE_M[,cc];#RULE MODEL
    predF$STIM_RSA<-STIMPOS_M[,cc];#STIM MODEL
    predF$RESP_RSA<-RESP_M[,cc];#RESP MODEL
    predF$SRCONJ_RSA<-SRMAP_M[,cc];#stim-resp conjunction
    predF$RSRCONJ_RSA<-RSRMAP_M[,cc];#rule-stim-resp MODEL

    # Regression all trials at once (but individually)!
    dvIdx<-grepl("CLASS|*._RSA$",names(predF))
    Y<-as.matrix(predF[,which(!dvIdx),with=FALSE]);#DVs(this indexing takes time...)
    X<-as.matrix(predF[,which(dvIdx)[-1],with=FALSE]);#IVs(first var is CLASS!)
    r<-ls.print(lsfit(X,Y),print.it=F);#includes intercept!

    # Summarize results!
    names(r$coef.table)<-colnames(predF)[!dvIdx]
    estList<-rownames(r$coef.table[[1]]);#list of vars for estimates
    r<-rbindlist(lapply(r$coef.table,as.data.frame),idcol=TRUE)
    setnames(r,old=c(".id","t-value","Pr(>|t|)","Std.Err"),new=c("rowIndex","tvalue","pvalue","SE"))
    r[,vars:=rep(estList,dim(r)[1]/length(estList))]
    r<-r[vars!="Intercept",c("rowIndex","vars","tvalue","Estimate"),with=F]

    return(r)
  }

# Summarize
rr<-data.table(do.call(rbind,results))
rr[,vars:=factor(gsub("_RSA","",vars))]
rr[,vars:=fct_relevel(vars,c("RULE","STIM","RESP","SRCONJ","RSRCONJ"))]
rrL[[way]] <- rr[, way := way]
}
rr <- rbindlist(rrL)

# One row per model and way: the mean coefficient over trials, as each participant's in L1Model_RSA.R
o <- rr[, .(coef = mean(Estimate), tmed = median(tvalue)), by = .(way, vars)]
pb <- data.table(m$pred)[lambda == m$bestTune$lambda]
o[, `:=`(sig = sig, run = run, scheme = foldT$scheme[sc], folds = k, acc = mean(pb$pred == pb$obs))]
outL[[length(outL) + 1]] <- o
cat(format(Sys.time()), "sig", sig, "run", run, foldT$scheme[sc], "accuracy", round(o$acc[1], 3), "\n")
}
  }
}

#======================================================================================================
# Summary over runs
#======================================================================================================
out <- rbindlist(outL)
fwrite(out, file.path(dir_out, "HAL2017_HISTORY_AR_FoldRSA_Simulate_runs.csv"))
options(width = 200)
# Each way: the mean coefficient over runs, and its t over runs
res <- out[, .(coef = mean(coef), sd = sd(coef), t = mean(coef) / (sd(coef) / sqrt(.N)), acc = mean(acc), n = .N),
           by = .(sig, scheme, way, vars)][order(sig, vars, scheme, way)]
# A minus B in the same fit
res_ab <- dcast(out, sig + scheme + vars + run ~ way, value.var = "coef")[
  , .(AminusB = mean(A - B), t = mean(A - B) / (sd(A - B) / sqrt(.N)), n = .N), by = .(sig, scheme, vars)][order(sig, vars, scheme)]
fwrite(res, file.path(dir_out, "HAL2017_HISTORY_AR_FoldRSA_Simulate_summary.csv"))
fwrite(res_ab, file.path(dir_out, "HAL2017_HISTORY_AR_FoldRSA_Simulate_AminusB.csv"))
print(res, digits = 3)
print(res_ab, digits = 3)
