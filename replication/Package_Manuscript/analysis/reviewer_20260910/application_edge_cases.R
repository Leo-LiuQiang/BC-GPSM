# Synthetic matching-only checks; no nuisance refits or inferential claims.
rr_application_edge_cases <- function(output_root, permutations = 100L) {
  dir.create(output_root,recursive=TRUE,showWarnings=FALSE);set.seed(2026091002L)
  n<-90L;T<-factor(rep(c("A","B","C"),each=n/3));lev<-levels(T)
  x1<-rnorm(n);x2<-runif(n);m0<-x1+.4*x2;mu<-outer(c(0,.5,1),m0,"+")
  Y<-mu[cbind(as.integer(T),seq_len(n))]+rnorm(n,sd=.3)
  coordinates<-list(constant=matrix(0,n,2),discrete=cbind(as.integer(x1>0),as.integer(x2>.5)),
    one_constant=cbind(0,x1),nearly_constant=cbind(1+1e-12*x1,-2+1e-12*x2))
  orders<-replicate(permutations,sample.int(n),simplify=FALSE);saveRDS(orders,file.path(output_root,"permutation_orders.rds"))
  summaries<-settings<-list()
  for(case in names(coordinates)) for(adjustment in c("zero","known_mean")) {
    V<-coordinates[[case]];data<-data.frame(T=T,Y=Y,x1=x1,x2=x2,loggps_B=V[,1],loggps_C=V[,2]);pred<-if(adjustment=="zero")matrix(0,3,n)else mu
    warnings<-character()
    fit<-withCallingHandlers(BC.GPSM::gps_matching(data,treatment=1,outcome=2,pred=pred,
      contrast=BC.GPSM::build_contrast(lev,ref="A"),match_on="gps",match_ratio=1L,do_boot=FALSE,
      return_tau=TRUE,return_design=TRUE),warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")})
    d<-c(list(treatment=T,outcome=Y,outcome_predictions=pred,covariates=data[c("x1","x2")],fold_id=rep(1:5,length.out=n)),
           fit$design,list(psi=fit$psi,tau=fit$tau))
    stopifnot(all(is.finite(d$coordinates)), max(abs(rowMeans(d$tau)-fit$estimate))<1e-10)
    tag<-paste(case,adjustment,sep="_");z<-rr_permutations(d,orders,"synthetic",tag,output_root)
    summaries[[tag]]<-z$summary
    metrics<-rr_graph_metrics(d,rr_balance_cache(d))$summary
    settings[[tag]]<-cbind(data.frame(case=case,adjustment=adjustment,n=n,arms=3,
      coordinate1_sd=sd(V[,1]),coordinate2_sd=sd(V[,2]),scaled_coordinate1_sd=sd(d$coordinates[,1]),scaled_coordinate2_sd=sd(d$coordinates[,2]),
      unique_scaled_rows=nrow(unique(d$coordinates)),warnings=paste(warnings,collapse=" | ")),metrics)
    saveRDS(list(data=data,predictions=pred,fit=fit,settings=settings[[tag]]),file.path(output_root,paste0(tag,"_case.rds")))
  }
  rr_csv(rr_bind(settings),file.path(output_root,"edge_case_baselines.csv"));rr_csv(rr_bind(summaries),file.path(output_root,"edge_case_permutation_summary.csv"))
  writeLines(capture.output(sessionInfo()),file.path(output_root,"SESSION.txt"))
  invisible(output_root)
}
rr_raw_coding_check <- function(raw_path, frame_path, output_root) {
  raw<-readRDS(raw_path);frame<-readRDS(frame_path)
  rr_csv(rr_bind(lapply(c("strat","str2"),function(n)data.frame(variable=n,raw_class=class(raw[[n]])[1],
   analytic_class=class(frame$data[[n]])[1],raw_levels=paste(sort(unique(raw[[n]])),collapse=","),analytic_levels=paste(sort(unique(frame$data[[n]])),collapse=",")))),
   file.path(output_root,"raw_and_analytic_coding.csv"))
  rr_source_manifest(c(raw_path,frame_path),file.path(output_root,"coding_input_manifest.csv"))
}
