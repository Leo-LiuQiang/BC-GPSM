# Fresh installed-package examples and selected validation for the reviewer route.
# Invocation: true R 4.4.2 --file=reviewer_worker.R --args config=/absolute/run.rds
rrw_arg <- function(name) {
  x <- commandArgs(TRUE); x <- x[startsWith(x,paste0(name,"="))]
  if(length(x)!=1L) stop("Supply ",name," exactly once")
  substring(x,nchar(name)+2L)
}
cfg <- readRDS(rrw_arg("config"))
stopifnot(identical(as.character(getRversion()),"4.4.2"))
.libPaths(c(cfg$library,.libPaths()))
library(BC.GPSM)
stopifnot(normalizePath(find.package("BC.GPSM"))==normalizePath(file.path(cfg$library,"BC.GPSM")),
          as.character(packageVersion("BC.GPSM"))==cfg$package_version)
source(file.path(cfg$analysis,"R","stage_c_frames.R"))
source(file.path(cfg$scripts,"statistical_diagnostics.R"))
dir.create(cfg$output,recursive=TRUE,showWarnings=FALSE)
started <- proc.time()[["elapsed"]]
warnings <- list()
run_fit <- function(tag,args) {
  w <- character()
  fit <- withCallingHandlers(do.call(BC.GPSM::dr_gpsm,args),warning=function(c) {
    w <<- c(w,conditionMessage(c)); invokeRestart("muffleWarning")
  })
  warnings[[tag]] <<- unique(w)
  fit
}
result <- function(fit) {
  z <- data.frame(contrast=names(coef(fit)),estimate=unname(coef(fit)))
  z$ci_lower <- if(is.null(fit$ci_lower)) NA_real_ else unname(fit$ci_lower)
  z$ci_upper <- if(is.null(fit$ci_upper)) NA_real_ else unname(fit$ci_upper)
  z
}

# Reconstruct both primary application frames from the bundled raw inputs.
# Explicit settings match the original primary estimators. A separate,
# declared seed now fixes the experimental multipliers independently.
application_results <- list()
for(dataset in c("actg175","project_star")) {
  frame <- stage_c_application_frame(dataset,cfg$analysis)
  set.seed(20260725L)
  args <- list(data=frame$data,treatment=1L,treatment_ref=frame$reference,
      covariate=match(frame$covariates,names(frame$data)),outcome=2L,
      gps_model="logit",outcome_model="lm",folds=5L,fold_seed=20260825L,
      gps_seed=20260925L,outcome_seed=20261025L,match_ratio=1L,
      nboot=4000L,boot_weight="exp",bootstrap_seed=20260910L,
      inference="experimental_multiplier",two_step_calibration=FALSE)
  fit_started <- proc.time()[["elapsed"]]
  fit <- run_fit(dataset,args)
  d <- matching_design(fit); diagnostics <- matching_diagnostics(fit)
  stopifnot(max(abs(rowMeans(d$tau)-coef(fit)))<1e-10,
            max(abs(rowSums(d$weights)-nobs(fit)))<1e-10)
  out <- file.path(cfg$output,"applications",dataset)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  saveRDS(list(frame=frame,fit=fit,diagnostics=diagnostics,settings=args[names(args)!="data"],
               elapsed_seconds=proc.time()[["elapsed"]]-fit_started),file.path(out,"primary.rds"))
  tab <- result(fit);tab$dataset<-dataset
  # STAR intervals are generated to exercise the same implementation but
  # are never displayed as substantive uncertainty for its randomized design.
  if(dataset=="project_star") tab$ci_lower<-tab$ci_upper<-NA_real_
  application_results[[dataset]]<-tab
  for(name in names(diagnostics)) if(is.data.frame(diagnostics[[name]]))
    write.csv(diagnostics[[name]],file.path(out,paste0(name,".csv")),row.names=FALSE)
  cat("Primary",dataset,"completed\n");flush.console()
}
write.csv(do.call(rbind,application_results),file.path(cfg$output,"primary_applications.csv"),row.names=FALSE)

# Full-size worked example, retaining its original data and nuisance seeds.
set.seed(20260721L); n<-1500L
X<-matrix(rnorm(n*6L),n,6L);colnames(X)<-paste0("x",1:6)
eta<-cbind(0,.5*(X[,1]-.5*X[,2]),.5*(.5*X[,3]-X[,4]))
prob<-exp(eta)/rowSums(exp(eta))
trt<-apply(prob,1L,function(p)sample(1:3,1L,prob=p))
Y<-X[,1]+.8*X[,2]-.5*X[,3]+c(0,1.5,3)[trt]+rnorm(n)
dat<-data.frame(outcome=Y,treatment=factor(paste0("T",trt),levels=paste0("T",1:3)),X)
specs<-data.frame(gps_model=c("logit","logit","gam","gbm"),
                  outcome_model=c("intercept","lm","gam","rf"))
if(cfg$mode=="short") specs<-specs[2L,,drop=FALSE]
example_rows<-list();example_fits<-list()
for(j in seq_len(nrow(specs))) {
  i<-match(paste(specs$gps_model[j],specs$outcome_model[j]),c("logit intercept","logit lm","gam gam","gbm rf"))
  set.seed(20260721L+i)
  args<-list(data=dat,treatment=2L,treatment_ref="T1",covariate=3:8,outcome=1L,
     gps_model=specs$gps_model[j],outcome_model=specs$outcome_model[j],folds=5L,
     fold_seed=20260821L+i,gps_seed=20260921L+i,outcome_seed=20261021L+i,
     match_ratio=1L,nboot=4000L,boot_weight="exp",bootstrap_seed=20260910L,
     inference="experimental_multiplier",gps_params=list(gbm=list(n.cores=1L)),
     outcome_params=list(rf=list(ntree=2000L,mtry=3L),gam=list(df_max=6L),gbm=list(n.cores=1L)))
  fit<-run_fit(paste0("example_",i),args);tab<-result(fit)
  tab$gps_model<-specs$gps_model[j];tab$outcome_model<-specs$outcome_model[j]
  tab$truth<-unname(c(T2vT1=1.5,T3vT1=3,T3vT2=1.5)[tab$contrast])
  tab$error<-tab$estimate-tab$truth
  tab$contains_truth<-tab$ci_lower<=tab$truth & tab$ci_upper>=tab$truth
  example_rows[[j]]<-tab;example_fits[[j]]<-fit
  cat("Worked example",i,"completed\n");flush.console()
}
write.csv(do.call(rbind,example_rows),file.path(cfg$output,"worked_example.csv"),row.names=FALSE)
saveRDS(list(data=dat,specifications=specs,fits=example_fits),file.path(cfg$output,"worked_example.rds"))

# The statistical runner computes its own common multipliers from retained
# contributions. The package fit therefore requests point estimation only.
scenarios<-rd_scenarios()
if(cfg$mode!="full")scenarios<-scenarios[scenarios$cell%in%c("r03_k5_n1500_normal","r05_k5_n1500_bounded"),,drop=FALSE]
reps<-switch(cfg$mode,full=150L,reviewer=20L,short=2L)
run_statistical_diagnostics(package_library=cfg$library,
    output_dir=file.path(cfg$output,"statistical"),
    script_file=file.path(cfg$scripts,"statistical_diagnostics.R"),
    protocol_file=file.path(cfg$scripts,"STATISTICAL_PROTOCOL_CANDIDATE.md"),
    scenarios=scenarios,replications=seq_len(reps),phase=if(cfg$mode=="full")"full" else "reviewer",
    nboot=999L,folds=5L,inference_args=list(inference="none"))
saveRDS(warnings,file.path(cfg$output,"warnings.rds"))
writeLines(capture.output(warnings),file.path(cfg$output,"warnings.txt"))
writeLines(capture.output(sessionInfo()),file.path(cfg$output,"sessionInfo.txt"))
saveRDS(list(complete=TRUE,mode=cfg$mode,package_version=cfg$package_version,
             elapsed_seconds=proc.time()[["elapsed"]]-started),file.path(cfg$output,"WORKER_COMPLETE.rds"))
