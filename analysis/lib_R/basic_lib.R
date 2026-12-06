# basic_lib.R, a subset: the functions of the lab's basic_lib.R that this repository's scripts call,
# copied verbatim with the comments above each, on 2026-12-06 from CFDLab_projects/resources/lib_R/basic_lib.R
# (md5 e0e2b64ce6253e1cf7d04e50d6578eb4). That file is the parent: fix it there and copy again, never edit here.
# configs/paths.R reads this folder only where the lab's lib_R is not found.
# Functions: dimAdj, idxDR, LETTERS_ex, best_pda, preprop_decode, summary_decode, gram_logprob, factorial_contrasts, gram_cosine, prep_cond_avg, weight2topo
# Packages they call: data.table, dplyr, caret, pROC, narray, rlist

## dimAdj~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Adjust dimension of matrixes
# I = (d=n dimentional matrix,dc=dimensions to collapse) 
dimAdj<-function(d,dc){
  dims<-dim(d);
  ndim<-length(dims);
  dp<-aperm(d,c((1:ndim)[-dc],dc))#force requested dims to be last
  dim(dp)<-c(dims[-dc],prod(dims[dc]))
  return(dp)
}

## idxDR~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# index function for nd array/matrix by an indexer(logical) and a dimension to apply
# this works but it is old and it uses "eval, use %idxDR% if possible
idxDR <- function(d,idxL,dim2act){
  # basic settings
  ndim<-length(dim(d))
  a <- rep("",1,ndim);
  b<-paste(rep(",",1,ndim))
  if (length(idxL)!=length(dim2act)){stop("list of index must match # of dimensions to act!")}
  
  # Prepare parser
  for (dd in 1:length(dim2act)){a[dim2act[dd]]<-paste0("idxL",sprintf("[[%d]]",dd))}
  dimF <- paste(head(c(rbind(a,b)),-1),collapse="")
  parser <- paste("d[",dimF,"]",collapse = "")
  
  # Index
  d_p <- eval(parse(text=parser))
  return(d_p)
}

# LETTERS_ex:~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# adjuted LETTER function compatible for any number of levels
LETTERS_ex <- function(n) {
  unlist(Reduce(paste0, replicate(n %/% length(LETTERS), 
                                  LETTERS, simplify=FALSE),
                init=LETTERS,accumulate=TRUE))[1:n] 
}

# best_(whatever)---------------------------------------------------------------
# lazy way to exctract best tuned parameters
best_pda<-function(m){m$results$lambda==as.character(m$bestTune)};

# preprop_decode----------------------------------------------------------------
# applies 1) filtering, 2) cutting, 3) balancing(ignores fold size), and 4) factorization
# 2) - 3) are optional, step 1) and 4) are always performed. 
# ds = template ds (e.g., beh data) to be merged to neural data
# dsN = neural data (eeg) assuming [trial,time,freq,elec] <- fix this eventually
# pset = setting for preprocessing 
preprop_decode <- function(ds,dsN,pset) {
  # Setting
  set.seed(612)
  modelV = pset$modelV;
  filtIDX = pset$filtIDX;
  cutV = pset$cutV;
  balanceV = pset$balanceV;
  crossV = pset$crossV;
  if (length(crossV) == 0 || all(is.na(crossV))) crossV <- NULL
  groupV = pset$groupV; # optional: hold out whole groups (e.g., EPISODE) per fold
  if (length(groupV) == 0 || all(is.na(groupV))) groupV <- NULL
  strataV = pset$strataV; # optional, with groupV: each fold gets the groups of each level of strataV (e.g., SEQT) evenly
  if (length(strataV) == 0 || all(is.na(strataV))) strataV <- NULL
  setV = pset$setV; # optional, with groupV, without strataV: hold out sets of groups, set j holding the j-th group of each level of setV (groupV BLOCK, setV SEQT: set 1 is the first block of each sequence)
  if (length(setV) == 0 || all(is.na(setV))) setV <- NULL
  foldsL = list();
  
  # Filtering: filter out observations condition
  #Trial,Time,Frequency,Electrode or Trial,Time,Electrode: still assume 1=trial
  ds[, filtIDX := filtIDX]
  if (!is.null(dsN)){dsN<-idxDR(dsN,list(filtIDX),1);}else{dsN=filtIDX}
  ds<-ds[filtIDX==T]
  ds[,rowIndex:=.I]
  
  #Cutting: adjust # of observations at a fixed value
  if (!is.na(cutV)){
    if (dim(ds)[1] < cutV) {cutV = dim(ds)[1]}
    ind<-sample(1:dim(ds)[1],cutV)
    ds<-slice(ds,ind);
    if (!is.null(dsN)){dsN<-dsN[ind,,,]}
    print(paste0("Data set is cut off to be ", cutV));
  }
  
  #Factorize to-be-modeled variable (and use arbitrary characters for each level)
  for (v in modelV){
    ALPHABETS <- LETTERS_ex(length(unique(ds[[v]])))  
    if (is.character(ds[[v]])) ds[[v]] <- as.numeric(as.factor(ds[[v]]))
    if (min(ds[[v]]) == 0) ds[[v]] <- ds[[v]] + 1
    ds[[v]] <- ALPHABETS[as.matrix(ds[[v]])]
    ds[[v]] <- factor(unlist(ds[[v]]), levels = ALPHABETS)
    ds[[v]]<-droplevels(ds[[v]])
  }
  
  # (Old)Balancing: equalize # of trials levels of a set of variables
  #if (any(!is.na(balanceV))){
  # #Prepare index to merge back to the original data after sub-sampling with lowest # of data
  # set.seed(612);#Get same sets of trials for each subject
  # ds[,`:=`(balanceID=.GRP, balanceN=.N,obsID=.I),by=balanceV]
  # ind<-ds[,.SD[sample(.N, min(min(ds$balanceN),.N))],by=balanceID]
  # setorderv(ind,c(colnames(ds),"obsID"))
  # if (!is.null(dsN)){dsN<-dsN[ind$obsID,,,]};#Trial,Time,Frequency,Electrode
  # ds<-ind[,-c("balanceID","balanceN","obsID")];#CAUTION!! ALWAYS FILTER dsN first!!!
  # print(paste0("Data set is balanced by ", paste0(balanceV,collapse="_")," variable...!!"));
  #}
  
  # ---- crossV が指定されていて balanceV が未指定なら、balanceV = crossV ----
  if (!is.null(crossV) && !any(!is.na(balanceV))) { balanceV <- crossV }
  
  # ---- crossV を安全化（仕様1：意味を変えない） ----
  suppressWarnings(ds[,crossV_eff:=1L])
  if  (!is.null(crossV)){ds[,crossV_eff:=get(crossV)]}

  # ---- balanceID: each trial's balance group, numbered in order of appearance, as in the old
  # method; read by Decode_APPLY(mcca) scripts and prep_cond_avg (restored 2026-10-25) ----
  if (any(!is.na(balanceV))) ds[, balanceID := .GRP, by = c(balanceV, "crossV_eff")]

  # ---- Grouped folds: whole groups go to one fold, holdout set via indexOut ----
  # Rows dropped by balancing are still predicted only when their group is held out
  if (!is.null(groupV)) {
    if (!is.null(setV)) {
      stopifnot(is.null(strataV)) # each set holds every level of setV, so the folds are even without strataV
      gs <- unique(ds[, c("crossV_eff", groupV, setV), with = FALSE])
      stopifnot(!anyDuplicated(gs[, c("crossV_eff", groupV), with = FALSE])) # each group lies in one level of setV
      gs[, groupSET := rowid(crossV_eff, get(setV))]
      ds[gs, groupSET := i.groupSET, on = c("crossV_eff", groupV)]
      print(sprintf("Folds hold out sets of %s groups, set j the j-th %s group of each %s level.", groupV, groupV, setV))
      groupV <- "groupSET"
    }
    ds[, obsID := 1:.N, by = crossV_eff]
    dsL <- split(ds, ds[["crossV_eff"]])
    k <- pset$controlL$number
    repeats <- pset$controlL$repeats
    foldsL <- list()

    for (g in seq_along(dsL)) {
      lev <- names(dsL)[g]
      d <- dsL[[g]]
      grps <- unique(d[[groupV]])
      trainL <- list(); testL <- list()

      for (r in 1:repeats) {
        # Assign groups to folds, then subsample training rows by balanceV
        if (is.null(strataV)) {
          grp_fold <- sample(rep(1:k, length.out = length(grps)))
        } else {
          # Each level's groups dealt to the folds in turn, from a random fold order, then shuffled
          gs <- unique(d[, c(groupV, strataV), with = FALSE])
          stopifnot(!anyDuplicated(gs[[groupV]])) # each group lies in one level of strataV
          gs[, fold := {v <- sample.int(k)[rep(1:k, length.out = .N)]; v[sample.int(.N)]}, by = strataV]
          grp_fold <- gs$fold[match(grps, gs[[groupV]])]
        }
        fold_id <- grp_fold[match(d[[groupV]], grps)]
        if (any(!is.na(balanceV))) {
          dsB <- d[, .SD[sample(.N, min(d[, .N, by = balanceV]$N))], by = balanceV]
        } else {dsB <- d}

        for (i in 1:k) {
          nm <- paste0("Fold", i, ".Rep", r)
          testL[[nm]] <- d$obsID[fold_id == i]
          trainL[[nm]] <- setdiff(dsB$obsID, testL[[nm]])
        }
      }
      attr(trainL, "indexOut") <- testL
      foldsL[[lev]] <- trainL
    }
    # Notification
    crossV_label <- if (is.null(crossV)) "ALL" else crossV
    print(sprintf("Folds hold out whole %s groups (k=%d) within %s.", groupV, k, crossV_label))
    if (!is.null(strataV)) print(sprintf("Each fold gets the %s groups of each %s level evenly.", groupV, strataV))
    print(ds[, .(nGroup = uniqueN(get(groupV)), N = .N), by = crossV_eff])
  }

  # ---- Balancing folds ----
  if (any(!is.na(balanceV)) && is.null(groupV)) {
    ds[, obsID := 1:.N, by = crossV_eff]
    dsL <- split(ds, ds[["crossV_eff"]])
    k <- pset$controlL$number
    repeats <- pset$controlL$repeats
    foldsL <- list()
    
    for (g in seq_along(dsL)) {
      lev <- names(dsL)[g]
      foldsL[[lev]] <- list()

      for (r in 1:repeats) {
        dsB <- dsL[[g]][,.SD[sample(.N, min(dsL[[g]][,.N,by=balanceV]$N))],by=balanceV]
        fold_id <- dsB[, sample(rep(1:k, length.out = .N)), by = balanceV]$V1
        
        for (i in 1:k) {
          test_idx  <- dsB$obsID[fold_id == i]
          train_idx <- setdiff(dsB$obsID, test_idx)
          nm <- paste0("Fold", i, ".Rep", r)
          foldsL[[lev]][[nm]] <- train_idx
        }
      }
    }
    # Notification
    first_lev <- names(foldsL)[1]
    first_fold <- names(foldsL[[first_lev]])[1]
    n_train <- length(foldsL[[first_lev]][[first_fold]])
    crossV_label <- if (is.null(crossV)) "ALL" else crossV
    print(sprintf("Dataset is balanced by %s within %s.", balanceV, crossV_label))
    print(sprintf("Each training fold contains %d trials.",n_train))
    print(ds[, .N, by = c("crossV_eff", balanceV)])
  }
  # # OLD METHOD
  # if (any(!is.na(balanceV))) {
  #   
  #   ds[, `:=`(balanceID=.GRP, balanceN=.N, obsID=.I), by=c(balanceV, crossV_eff)]
  #   cellN <- ds[, .N, by = c(balanceV, crossV_eff)] %>% print()
  #   
  #   k <- pset$controlL$number
  #   repeats <- pset$controlL$repeats
  #   repeatsL <- paste("Rep", gsub(" ", "0", format(1:repeats)), sep = "")
  #   foldsN <- paste("Fold", gsub(" ", "0", format(1:k)), sep = "")
  #   labels <- do.call(paste0, expand.grid(foldsN, ".", repeatsL))
  #   foldsL <- vector("list", length(labels)); names(foldsL) <- labels
  #   
  #   # ★変更点：常に cross 単位で fold を作る
  #   # cross が無い場合は全体で1グループになる
  #   outer_by <- if (!is.null(crossV)) c(crossV_eff) else NULL
  #   
  #   for (i in seq_along(foldsL)) {
  #     set.seed(i)
  #     
  #     ind <- ds[
  #       , {
  #         tgt <- .SD[, .N, by = balanceV][, min(N)]
  #         .SD[, .SD[sample.int(.N, min(.N, tgt))], by = balanceV]
  #       },
  #       by = outer_by
  #     ]
  #     
  #     if (is.null(crossV)) {
  #       samples <- sort(ind$obsID)
  #     } else {
  #       samples <- lapply(split(ind$obsID, ind[, get(crossV_eff)]), sort)
  #     }
  #     
  #     foldsL[[i]] <- samples
  #   }
  #   
  #   # Notifications
  #   crossV_label <- if (is.null(crossV)) "ALL" else crossV
  #   idx <- if (is.null(crossV)) foldsL[[1]] else foldsL[[1]][[1]]
  #   
  #   print(sprintf("Dataset is balanced within each %s level across %s.", crossV_label, balanceV))
  #   print(sprintf(
  #     "Each fold contains %d trials.", length(idx)))
  # }

  # For Cross-condition decoding, split the parent data
  foldsL <- if (length(foldsL) == 1) foldsL[[1]] else foldsL
  #if (!is.null(crossV)) {ds <- split(ds, ds[[crossV]])}
  return(list(data.table(ds),dsN,list(filtIDX),foldsL)) # put filtIDX in list 
}

# summary_decode----------------------------------------------------------------
# summarizes model outputs for 1) overall decoding accuracy, 2) posterior probability, 3) cm, 4) ROC
summary_decode <- function(m,varL,set) {
  #Default setting(using rlist package)
  set<-rlist::list.merge(list(PRED=F,CM=F,IMP=F,ROC=F,COEF=F,GEO=F),set)
  
  #Overall accuracy
  d<-m$trainingData # rowIndex is added within caret
  r_acc<-m$results %>% data.table()
  if (m$method=="pda"){r_acc<- m$results[best_pda(m),] %>% data.table()}
  
  #Posterior probability (be careful to use data.table... rowIndex?)
  if (set$PRED) {
    r_prob <- data.table(m$pred)
    paramName <- names(m$bestTune)[1]
    paramValue <- m$bestTune[[paramName]]
    r_prob <- r_prob[get(paramName) == paramValue]
    r_prob[, acc := (pred == obs) * 1L]
    caseC <- unique(m$levels)
    #caseC <- names(r_prob)[names(r_prob) %in% LETTERS_ex]

    # Average over CV and detect missing rows; with GEO, each class's probability is the geometric mean
    # over the repeats (the mean of the log, floored at 1e-10), renormalized to sum to 1 per trial, so
    # that a class whose probability varies more over the repeats gains nothing (2026-12-01)
    r_prob <- r_prob[, c("rowIndex", "acc", caseC), with = FALSE]
    if (set$GEO) r_prob[, (caseC) := lapply(.SD, function(x) log(pmax(x, 1e-10))), .SDcols = caseC]
    r_prob <- r_prob[, lapply(.SD, mean), by = "rowIndex"][order(rowIndex)]
    if (set$GEO) {
      r_prob[, (caseC) := lapply(.SD, exp), .SDcols = caseC]
      r_prob[, (caseC) := lapply(.SD, `/`, rowSums(.SD)), .SDcols = caseC]
    }
    miss_idx <- setdiff(seq_len(nrow(m$trainingData)), r_prob$rowIndex)
    
    # # Old method
    # r_prob<-m$pred %>% data.table(); 
    # r_prob[,acc:=(r_prob$pred==r_prob$obs)*1]
    # # keep simple accuracy 
    # caseC<-names(r_prob)[names(r_prob) %in% LETTERS] 
    # r_prob<-r_prob[,c("rowIndex","acc",caseC),with=F] 
    # r_prob<-r_prob[,lapply(.SD, mean),by="rowIndex"][order(rowIndex)] 
  }
    
  #Confusion matrix
  if (set$CM) {
    r_cm<-confusionMatrix(m$pred$pred,m$pred$obs);
    if (is.vector(r_cm$byClass)){r_cm$byClass<-t(as.matrix(r_cm$byClass))}
    r_acc$Accuracy_B <- mean(r_cm$byClass[,"Balanced Accuracy"]);# keep balanced accuracy in r_acc
    r_cm<-sweep(r_cm$table, 2, colSums(r_cm$table),FUN="/");
    r_cm<-data.table(r_cm);
  } else {r_cm=data.table()}
  
  #Feature selection & Activation map 
  if (set$IMP) {r_imp <- weight2topo(m,d,varL)}else{r_imp=data.table()}
  
  #ROC curve
  #ROC surface
  if (set$ROC) {
    r<-as.numeric(d[[".outcome"]]);
    p<-as.numeric(predict(m, d, type = 'raw'))
    r_roc<-multiclass.roc(r, p)
    r_acc$AUC<-as.numeric(r_roc$auc)
    #r_roc needs to be tidied up?(until then just a copy of r_acc)
    r_roc = r_acc;
  }else{r_roc=data.table()}
  
  #Weight(coefficient) of the best model
  if (set$COEF){
    r_coef<-coef(m$finalModel,m$bestTune) 
    r_coef<-data.table(t(r_coef)) # comparion x features
    r_coef[,COEFID:=1:.N] # Keep ID
  }else{r_coef=data.table()}
  
  #Final outputs
  r <- list(r_acc=r_acc,r_prob=r_prob,r_cm=r_cm,r_imp=r_imp,r_roc=r_roc,r_coef=r_coef)
  r <- r[sapply(r, function(x) dim(x)[1]) > 0];# remove empty slots
  return(r)
}

# gram_logprob (Gram matrix of coding axes from held-out log probabilities)-----
# Cross-validated Gram matrix of the factor axes, read from a decoder's held-out log probabilities.
# For an LDA-type decoder log p_j(trial) = z . mu_j - |mu_j|^2 / 2 + (a constant over classes), so the
# mean over the trials of true class i, centred over both classes, is (z_i - z) . (mu_j - mu): inner
# products of held-out class means and training class centres in the discriminant space.
# lp: [trials x classes] log probabilities, columns in class order; obs: true class index of each row;
# C: [classes x terms] contrast codes. Returns the [terms x terms] Gram matrix, symmetrized
gram_logprob <- function(lp, obs, C) {
  L <- rowsum(lp, obs) / as.vector(table(obs))
  L <- sweep(L, 1, rowMeans(L))
  L <- sweep(L, 2, colMeans(L))
  G <- crossprod(C, L %*% C) / nrow(C)^2
  G <- (G + t(G)) / 2
  return(G)
}

# factorial_contrasts (contrast codes of a two-level factorial)-----
# Contrast codes of a full factorial of two-level factors: one +-1 column per main effect and
# interaction, rows in the order of the design's rows (the decoder's classes); the C of gram_logprob()
# design: data.frame, one column per factor, two levels each
# (from proj_dist_hold's analysis/simulation/alignment_sim_lib.R, design_contrasts(); PI, 2026-12-01)
factorial_contrasts <- function(design) {
  X <- lapply(design, function(v) ifelse(v == min(v), 1, -1))
  terms <- unlist(lapply(seq_along(X), function(k) combn(names(X), k, paste, collapse = "x")))
  C <- sapply(terms, function(tm) Reduce(`*`, X[strsplit(tm, "x")[[1]]]))
  return(C)
}

# gram_cosine (cosines from a Gram matrix)-----
# Cosines from a Gram matrix such as gram_logprob()'s (NaN where a diagonal is not positive)
# (from proj_dist_hold's analysis/simulation/alignment_sim_lib.R, gram_cos(); PI, 2026-12-01)
gram_cosine <- function(G) {
  return(G / sqrt(outer(diag(G), diag(G))))
}

prep_cond_avg <- function(d, blIDX, grpIDX) {
  # [XnL] = prep_cond_avg(d, blIDX, grpIDX)
  # Condition-averaged data per balance fold → list of [N x T] matrices
  #
  # XnL : list of matrices [N x T], one per balance fold, in the order of sort(unique(blIDX))
  #
  # d      : array [n_trial x n_time x N]
  # blIDX  : balance fold ID per trial (ds_bl[["balanceID"]]); any number of folds
  # grpIDX : condition label per trial (ds_bl[[modelV]]); every fold must hold the same conditions
  # --------------------------------------------------------
  key <- paste0(blIDX,"_",grpIDX)
  Xn  <- narray::map(d, along=1, mean, subsets=key)
  Xn  <- Xn[order(rownames(Xn)),,]
  # Each row's fold and condition are read from its own cell, not from its position, so any
  # number of folds splits correctly (the fold was rep(unique(blIDX), each=n/2) until 2026-10-20,
  # right only for two folds met in sorted order)
  fold <- blIDX[match(rownames(Xn), key)]
  cond <- split(as.character(grpIDX[match(rownames(Xn), key)]), fold)
  if (!all(vapply(cond, identical, logical(1), cond[[1]]))) {
    stop("prep_cond_avg: every fold must hold the same conditions")
  }
  Xn  <- narray::split(Xn, along=1, subsets=fold)
  XnL <- lapply(Xn, function(x){t(dimAdj(x,c(1,2)))})
  return(XnL[as.character(sort(unique(blIDX)))])
}

# Spatial Projection----------------------------------------------------------------------------------
# m = model object from "train" function, varL = feature labels
# dd = observed data (trial, time, features)
# AMAP keeps coefficients from all classes (change this?)
# CAUTION: something is strange about coef.mda behavior!
weight2topo <- function(m,d,varL) {
  
  #Calculation of variable importance (standard method)
  i<-varImp(m, scale=T);#this is slow!
  #rownames(i$importance)<-varL;ggplot(i,top=14)
  imp<-i$importance;
  imp$ALL<-rowMeans(imp);
  imp$Vars<-varL;#rownames(i$importance)<-varL;
  imp$Freq<-gsub("_.*","",imp$Vars);
  imp$Elec<-gsub(".*_","",imp$Vars)
  
  #Weight projection
  # X = observed data (XXt is covariance)
  # W = coefficients, filter 
  # Y = component (multiply of X and W)
  w = coef(m$finalModel)
  if (any(rownames(w) %in% "Intercept")){w = w[-1,]} #<-something is odd about coef.mda.., it randomly omits "Intercept" occasionally...?
  #x <- apply(dd,c(1,3),mean)# average across time!
  x <- m$trainingData[,-1]
  
  #Method 1 (BieSman,2012;Haufe et al, 2014): A = XXtW
  imp <- cbind(imp,as.data.frame(stats::cov(x) %*% w))
  #combn(m$finalModel$obsLevels, 2)
  
  #Method 2 (Parra,2005): A = XYt (YYt)^-1
  #y = t(wm) %*% t(x);# w is individual wm is average coefs for all classes
  #imp$AMAP <- t(x) %*% t(y) %*% (y %*% t(y)) ^-1
  
  #imp %>% dplyr::arrange(desc(V2))
  
  return(imp)
}
