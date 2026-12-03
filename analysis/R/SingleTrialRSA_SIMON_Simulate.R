# SingleTrialRSA_SIMON_Simulate.R: model set SIMON; SimonTask_Simulate.R until 2026-12-03 (PI)
# Simon task simulation 
# simulating regression parts (data generated from RSA models)
# =============================================================
#Removing evrything from workspace
graphics.off()
rm(list = ls(all = TRUE))

#Setting up directory
# Dir_RSAMODEL<-dirname(file.choose())# pick whichever file of RSA.txt model
Dir_HERE <- getwd()  # run with analysis/ as the working folder
Dir_RSAMODEL<-file.path(Dir_HERE,"configs","rsa_models","SIMON")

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

# Classification setting
#"pda" = penalized linear discriminant analysis (what we actually used)
#"svmRadial" = support vector machine
#"nb" = naive bayes
#"rf" = random forest
#"svmLinear3" = L2 Regularized Support Vector Machine (dual) with Linear Kernel
method<-'pda';
formula<-as.formula(paste('LABEL ~ .'))
metric<-"Accuracy";
control<-trainControl(method="repeatedcv",
                      number=4,repeats=8,p=0.75,
                      selectionFunction = "oneSE",
                      classProbs=TRUE,allowParallel=TRUE,savePredictions=TRUE)

# Local functions
is.nanM <- function(x)do.call(cbind, lapply(x, is.nan))

#======================================================================================================
#Load RSA Models (adjusted for different decoding variables)
#======================================================================================================
# Models 
mlist <- list.files(path=Dir_RSAMODEL,pattern = ".txt")
mL<-lapply(as.list(mlist),function(f){read.table(file.path(Dir_RSAMODEL,f),header = F)})
for (m in 1:length(mlist)){assign(gsub(".txt","",mlist)[m],mL[[m]])}

# Hypothetical units
mL_S<-lapply(mL,function(x){x<-x/x;x[is.nanM(x)]<-0;x});# put all units in a same range of activation
names(mL_S)<-gsub("_M.txt","",mlist)
for (v in names(mL_S)){names(mL_S[[v]])<-print(paste0(v,"_",names(mL_S[[v]])))}

#======================================================================================================
# Generate data using hypothetical units (12 units for each feature = 48 units)
#======================================================================================================
registerDoMC(6);

# Experiment settings
ntrial<-300
ncontext<-dim(mL_S[[1]])[1];
ds<-data.table(LABEL=rep(1:ncontext,1,ntrial))

r<-foreach(i=1:ntrial) %dopar%{
  # condition in trial i
  cl <- ds$LABEL[i] #cl <- sample(ds$LABEL,1);# permutation test
  
  # 8 hypothetical units (V1~V8) for each feature
  color_s <- mL_S[["COLOR"]][cl,] + rnorm(ncontext,0,0.5); 
  location_s <- mL_S[["LOCATION"]][cl,] + rnorm(ncontext,0,0.5);
  response_s <- mL_S[["RESPONSE"]][cl,] + rnorm(ncontext,0,0.5);
  conflict_s <- mL_S[["CONFLICT"]][cl,] + rnorm(ncontext,0,0.5);
  congruency_s <- mL_S[["CONGRUENCY"]][cl,] + rnorm(ncontext,0,0.5);
  
  # pure noise
  noise <- data.table(t(rnorm(ncontext,0,0.5)));
  names(noise) <- paste0("NOISE_",names(noise)) 
  
  # Signals to include
  obs <- cbind(conflict_s,noise); # signal (Adjust this part!)
}

ds <- cbind(ds,bind_rows(r))
ds[, LABEL:=LETTERS[ds$LABEL]]

#======================================================================================================
# CORRELATION among predictors
#======================================================================================================

for (cc in 1:ncontext){
  regs <- bind_cols(lapply(mL, function(x){x[,cc]})) %>% data.table()
  colnames(regs) <- names(mL_S)
  print("correlation among predictors\n")
  print(cor(regs))
}


#======================================================================================================
# #Run classification
#======================================================================================================
# When classifications are perfect, the rest will break so be careful!
m <- train(formula, data=ds, method=method, metric=metric, trControl=control);

# Summarize results
pred<-m$pred %>% data.table();
pred<-pred[lambda==m$bestTune$lambda] # the chosen lambda only, as summary_decode (2026-12-03, PI)
pred[,acc:=(pred==obs)*1]
pred[,c("pred","obs","lambda","Resample"):=NULL]
pred<-pred[,lapply(.SD, mean),by="rowIndex"][order(rowIndex)]

# Reshape data and prepar
mesVs <- colnames(pred)[colnames(pred) %in% LETTERS]
idVs <- colnames(pred)[!colnames(pred) %in% c(mesVs,"acc")]
castF1 <- paste0("CLASS~",paste0(idVs[!idVs %in% c("SUBID")],collapse="+"))
castF2 <- paste0(paste0(idVs,collapse="+"),"~vars")
pred <- data.table::melt(pred,id.vars = idVs,measure.vars=mesVs,variable.name="CLASS",value.name="PP")
pred <- merge(rowid_to_column(ds,'rowIndex')[,c("rowIndex","LABEL")],pred,by="rowIndex")

# Logit transform
pred[,obs:=as.numeric(as.factor(pred$LABEL))]
pred[PP==0,PP:=1e-10]
pred[PP==1,PP:=1-(1e-10)]
# pred[,PP:=psych::logit(PP)]
pred[,PP:=log(PP)]

#======================================================================================================
# RSA
#======================================================================================================
# Loop over c conditions (corresponding to unique rows in RSA models)
results<-
  foreach(cc=unique(pred$obs)) %dopar% {
    d<-pred[obs==cc,];
    predF<-data.table::dcast(d,castF1, value.var="PP")
    
    # Random model
    #RAND_M <- CONJ_M[sample.int(nrow(CONJ_M)),]
    
    # This part could be more abstract with "eval" 
    # TSCONJ (Rule x Resp/Stim) with CJ RT control
    predF$COLOR_RSA<-COLOR_M[,cc];
    predF$LOCATION_RSA<-LOCATION_M[,cc];
    predF$RESPONSE_RSA<-RESPONSE_M[,cc];
    predF$CONFLICT_RSA<-CONFLICT_M[,cc];
    predF$CONGRUENCY_RSA<-CONGRUENCY_M[,cc]
    
    #predF$CTR_RSA<-RAND_M[,cc];#RANDOM MODEL
    dvIdx<-grepl("CLASS|*._RSA$",names(predF))
    
    # Regression all trials at once (but individually)!
    Y<-as.matrix(predF[,which(!dvIdx),with=FALSE]);#DVs(this indexing takes time...)
    X<-as.matrix(predF[,which(dvIdx)[-1],with=FALSE]);#IVs(first var is CLASS!)
    # r<-coeff(.lm.fit(cbind(1,X),Y));#fastest, but only gives unstandardized coefficients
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

# Summary stats by group
describeBy(rr$Estimate,rr$vars)

# Plot
quartz(width=5,height=6)
ggplot(rr, aes(x=Estimate,group=vars)) + 
  geom_vline(xintercept = 0)+
  facet_wrap(~vars) + 
  #coord_cartesian(xlim=c(-10,10),ylim=c(1,500))+
  xlab("t-values")+
  geom_histogram(binwidth=0.2,color="black", fill="white")+
  theme(strip.text = element_text(size=10))

