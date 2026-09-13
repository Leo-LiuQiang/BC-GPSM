# Focused reviewer diagnostics. Source this file; no implicit execution or cwd.
rd_scenarios <- function() data.frame(
  cell=c("r01_k3_n1500_normal","r02_k4_n1500_normal","r03_k5_n1500_normal",
         "r04_k5_n6000_normal","r05_k5_n1500_bounded"),
  k=c(3L,4L,5L,5L,5L),n=c(1500L,1500L,1500L,6000L,1500L),
  support=c("normal","normal","normal","normal","bounded"),
  seed=seq(71000001L,71400001L,by=100000L),stringsAsFactors=FALSE)

rd_beta <- function() rbind(c(.50,-.30,.20,.15,0,.20),c(-.35,.45,.15,-.20,.20,0),
                            c(.20,.15,-.45,.30,-.15,.10),c(-.25,-.20,.35,.15,.25,-.10))
rd_contrast <- function(k) {
  pairs <- utils::combn(seq_len(k),2L)
  cc <- matrix(0,ncol(pairs),k,dimnames=list(paste0(LETTERS[pairs[2,]],"v",LETTERS[pairs[1,]]),LETTERS[seq_len(k)]))
  cc[cbind(seq_len(nrow(cc)),pairs[1,])] <- -1
  cc[cbind(seq_len(nrow(cc)),pairs[2,])] <- 1
  cc
}
rd_simulate <- function(cell,replication,phase) {
  seed <- as.integer(cell$seed+replication+if(phase=="pilot") 50000L else 0L)
  set.seed(seed); n <- as.integer(cell$n); k <- as.integer(cell$k)
  x <- matrix(if(cell$support=="normal") rnorm(n*6L) else runif(n*6L,-sqrt(3),sqrt(3)),n,6L)
  colnames(x) <- paste0("x",seq_len(6L))
  eta <- cbind(0,.8*x%*%t(rd_beta()[seq_len(k-1L),,drop=FALSE]))
  p <- exp(eta-apply(eta,1L,max)); p <- p/rowSums(p); colnames(p) <- LETTERS[seq_len(k)]
  b <- 1+drop(x%*%c(.60,-.35,.25,.20,.20,-.25))
  h <- .60*(x[,1]^2-1)+.40*sin(x[,2])+.35*x[,1]*x[,3]+.20*(x[,4]^2-1)
  a <- t(outer(b,rep(1,k))+rep(.5*(seq_len(k)-1L),each=n)+outer(h,c(-.5,.5,1,-1,1.5)[seq_len(k)]))
  rownames(a) <- colnames(p)
  u <- runif(n); tr <- 1L+rowSums(t(apply(p,1L,cumsum))[,-k,drop=FALSE]<u)
  y <- a[cbind(tr,seq_len(n))]+rnorm(n)
  cc <- rd_contrast(k)
  list(data=data.frame(treatment=factor(LETTERS[tr],levels=LETTERS[seq_len(k)]),x,outcome=y),
       probability=p,true_outcome=a,truth=setNames(drop(cc%*%(.5*(seq_len(k)-1L))),rownames(cc)),
       sample_truth=setNames(drop(cc%*%rowMeans(a)),rownames(cc)),
       seeds=list(data=seed,fit=seed+100000000L,fold=seed+110000000L,gps=seed+120000000L,
                  outcome=seed+130000000L,multiplier=seed+140000000L))
}
rd_coordinates <- function(p,floor=1e-6,cap=10) {
  raw <- p; p <- pmax(p,floor); p <- p/rowSums(p)
  zraw <- log(p[,-1L,drop=FALSE]/p[,1L]); z <- pmin(pmax(zraw,-cap),cap)
  z <- scale(z); z[is.na(z)] <- 0
  if(any(!is.finite(z))) stop("Nonfinite matching coordinates")
  list(probability=p,coordinates=z,floor_count=sum(raw<floor),cap_count=sum(abs(zraw)>cap))
}
rd_graph <- function(z,tr,fold,eligibility) {
  n <- length(tr); k <- nlevels(tr); lev <- levels(tr)
  weights <- reuse <- matrix(0,k,n,dimnames=list(lev,NULL))
  matches <- distances <- setNames(vector("list",k),lev)
  groups <- if(eligibility=="pooled") list(seq_len(n)) else split(seq_len(n),fold)
  minimum_donors <- rep(Inf,k)
  for(t in seq_len(k)) {
    mat <- matrix(NA_integer_,n,1L); dst <- matrix(NA_real_,n,1L)
    for(ids in groups) {
      donor <- ids[tr[ids]==lev[t]]; target <- ids[tr[ids]!=lev[t]]
      if(!length(donor)) stop("No donor in evaluation group")
      minimum_donors[t] <- min(minimum_donors[t],length(donor))
      if(length(target)) {
        near <- RANN::nn2(z[donor,,drop=FALSE],z[target,,drop=FALSE],k=1L,
                         treetype="kd",searchtype="priority")
        mat[target,1L] <- donor[near$nn.idx[,1L]]; dst[target,1L] <- near$nn.dists[,1L]
      }
    }
    own <- which(tr==lev[t]); target <- which(tr!=lev[t])
    mat[own,1L] <- own; dst[own,1L] <- 0
    reuse[t,] <- tabulate(mat[target,1L],nbins=n)
    weights[t,own] <- 1+reuse[t,own]
    if(eligibility!="pooled" && any(fold[mat[,1L]]!=fold)) stop("Cross-fold donor in within-fold graph")
    matches[[t]] <- mat; distances[[t]] <- dst
  }
  stopifnot(all(rowSums(weights)==n))
  list(matches=matches,distances=distances,weights=weights,reuse_counts=reuse,
       minimum_eligible_donors=minimum_donors)
}
rd_contributions <- function(a,graph,y,tr) {
  psi <- a+graph$weights*(matrix(y,nrow(a),length(y),byrow=TRUE)-a)
  tau <- rd_contrast(nlevels(tr))%*%psi
  list(psi=psi,tau=tau,estimate=rowMeans(tau))
}
rd_recipient_means <- function(a,graph,y,tr) {
  k <- nlevels(tr); out <- a
  for(t in seq_len(k)) {
    own <- which(tr==levels(tr)[t]); target <- which(tr!=levels(tr)[t])
    j <- graph$matches[[t]][target,1L]
    out[t,own] <- y[own]
    out[t,target] <- a[t,target]+y[j]-a[t,j]
    stopifnot(identical(as.numeric(out[t,own]),as.numeric(y[own])))
  }
  rowMeans(out)
}
rd_intercept <- function(y,tr,fold) {
  a <- matrix(NA_real_,nlevels(tr),length(tr),dimnames=list(levels(tr),NULL))
  for(f in unique(fold)) for(t in seq_len(nlevels(tr)))
    a[t,fold==f] <- mean(y[fold!=f & tr==levels(tr)[t]])
  a
}
rd_aipw <- function(a,p,y,tr) {
  psi <- a
  for(t in seq_len(nlevels(tr))) {
    own <- which(tr==levels(tr)[t]); psi[t,own] <- a[t,own]+(y[own]-a[t,own])/p[own,t]
  }
  drop(rd_contrast(nlevels(tr))%*%rowMeans(psi))
}
rd_specs <- function() {
  x <- expand.grid(gps=c("estimated","true"),adjustment=c("linear","true"),
                   eligibility=c("pooled","within_fold"),stringsAsFactors=FALSE)
  x <- rbind(x,expand.grid(gps="estimated",adjustment=c("zero","intercept"),
                          eligibility=c("pooled","within_fold"),stringsAsFactors=FALSE))
  x$method <- paste("matching",x$gps,x$adjustment,x$eligibility,sep="_"); x
}
rd_sha <- function(paths) {
  paths <- normalizePath(paths,mustWork=TRUE)
  setNames(vapply(paths,function(p) {
    out <- system2("shasum",c("-a","256",shQuote(p)),stdout=TRUE)
    if(length(out)!=1L || !grepl("^[a-f0-9]{64} ",out)) stop("Hash failed: ",p)
    substr(out,1L,64L)
  },character(1)),paths)
}
rd_hash_object <- function(x) {
  p <- tempfile(); on.exit(unlink(p)); saveRDS(x,p,version=2); unname(rd_sha(p))
}
rd_atomic_save <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp <- tempfile(tmpdir=dirname(path)); on.exit(unlink(tmp)); saveRDS(x,tmp,version=2)
  if(!file.rename(tmp,path)) stop("Cannot save checkpoint")
}
rd_wilson <- function(x,n) {
  if(n<1L) return(c(NA_real_,NA_real_))
  z <- qnorm(.975); p <- x/n; d <- 1+z^2/n
  c((p+z^2/(2*n)-z*sqrt(p*(1-p)/n+z^2/(4*n^2)))/d,
    (p+z^2/(2*n)+z*sqrt(p*(1-p)/n+z^2/(4*n^2)))/d)
}
rd_result <- function(sim,cell,replication,method,estimate=NULL,sd_exact=NULL,lower=NULL,upper=NULL,
                      sd_draw=NULL,status="success",stage="complete",warning=NA_character_,error=NA_character_) {
  j <- length(sim$truth); blank <- rep(NA_real_,j)
  if(is.null(estimate)) estimate <- blank
  if(is.null(sd_exact)) sd_exact <- blank
  if(is.null(lower)) lower <- blank
  if(is.null(upper)) upper <- blank
  if(is.null(sd_draw)) sd_draw <- blank
  data.frame(cell=cell$cell,k=cell$k,n=cell$n,support=cell$support,replication=replication,
             method=method,contrast=names(sim$truth),truth=unname(sim$truth),
             sample_truth=unname(sim$sample_truth),estimate=as.numeric(estimate),
             conditional_multiplier_sd=as.numeric(sd_exact),realized_multiplier_sd=as.numeric(sd_draw),
             ci_lower=as.numeric(lower),ci_upper=as.numeric(upper),
             covered=as.numeric(lower)<=sim$truth & as.numeric(upper)>=sim$truth,
             status=status,stage=stage,warning=warning,error=error,stringsAsFactors=FALSE)
}
rd_fit_call <- function(sim,api,nboot=999L,folds=5L) {
  set.seed(sim$seeds$fit)
  args <- list(data=sim$data,treatment=1L,treatment_ref="A",covariate=2:7,outcome=8L,
               gps_model="logit",outcome_model="lm",folds=folds,fold_seed=sim$seeds$fold,
               gps_seed=sim$seeds$gps,outcome_seed=sim$seeds$outcome,nboot=nboot,
               boot_weight="exp",match_ratio=1L,two_step_calibration=FALSE)
  # New public API may require an explicit inference opt-in. The existing
  # estimator/settings remain fixed; its exact API string must be supplied
  # by the caller through an attribute rather than inferred here.
  opt <- attr(api,"inference_args",exact=TRUE)
  if(!is.null(opt)) args <- c(args,opt)
  do.call(api$dr_gpsm,args)
}
rd_one <- function(cell,replication,phase,api,signature,nboot=999L,folds=5L) {
  sim <- rd_simulate(cell,replication,phase); start <- proc.time()[["elapsed"]]
  warnings <- character(); stage <- "package_fit"; specs <- rd_specs()
  all_methods <- c(specs$method,as.vector(outer(c("estimated","true"),c("linear","true"),
                      function(g,a) paste("aipw",g,a,sep="_"))),"outcome_regression_linear","outcome_regression_true")
  answer <- tryCatch(withCallingHandlers({
    fit <- rd_fit_call(sim,api,nboot,folds); stage <- "retained_design_and_pairing"
    d <- api$matching_design(fit); n <- cell$n; k <- cell$k; tr <- d$treatment; y <- d$outcome
    stopifnot(identical(as.character(tr),as.character(sim$data$treatment)),
              identical(as.numeric(y),as.numeric(sim$data$outcome)),
              identical(as.integer(d$row_index),seq_len(n)),length(unique(d$fold_id))==folds)
    truth_z <- rd_coordinates(sim$probability,d$clipping$probability_floor,d$clipping$log_cap)
    zz <- list(estimated=d$coordinates,true=truth_z$coordinates)
    pp <- list(estimated=d$probabilities,true=truth_z$probability)
    aa <- list(linear=d$outcome_predictions,true=sim$true_outcome,
               zero=matrix(0,k,n,dimnames=list(levels(tr),NULL)),intercept=rd_intercept(y,tr,d$fold_id))
    graphs <- list(); diag_rows <- list()
    for(g in names(zz)) for(e in c("pooled","within_fold")) {
      key <- paste(g,e,sep="_"); graph <- rd_graph(zz[[g]],tr,d$fold_id,e); graphs[[key]] <- graph
      if(key=="estimated_pooled") {
        stopifnot(identical(graph$matches,d$matches),identical(unname(graph$weights),unname(d$weights)))
      }
      for(t in seq_len(k)) {
        own <- which(tr==levels(tr)[t]); other <- which(tr!=levels(tr)[t]); w <- graph$weights[t,own]
        dst <- graph$distances[[t]][other,1L]
        diag_rows[[length(diag_rows)+1L]] <- data.frame(cell=cell$cell,replication=replication,gps=g,
           eligibility=e,arm=levels(tr)[t],arm_n=length(own),minimum_eligible_donors=graph$minimum_eligible_donors[t],
           max_reuse=max(graph$reuse_counts[t,]),max_weight=max(w),ess=sum(w)^2/sum(w^2),
           distance_mean=mean(dst),distance_median=median(dst),distance_p99=unname(quantile(dst,.99)),
           true_probability_min=min(sim$probability[,t]),used_probability_min=min(pp[[g]][,t]),
           zero_distance_fraction=mean(dst==0),stringsAsFactors=FALSE)
      }
    }
    stage <- "contributions_and_multiplier"
    contributions <- list()
    for(i in seq_len(nrow(specs))) {
      s <- specs[i,]; graph <- graphs[[paste(s$gps,s$eligibility,sep="_")]]
      q <- rd_contributions(aa[[s$adjustment]],graph,y,tr)
      means <- rd_recipient_means(aa[[s$adjustment]],graph,y,tr)
      if(max(abs(means-rowMeans(q$psi)))>1e-11) stop("Recipient/reallocation identity failed")
      contributions[[s$method]] <- q$tau
      if(s$method=="matching_estimated_linear_pooled") {
        if(max(abs(q$tau-d$tau))>1e-11 || max(abs(q$estimate-fit$estimate))>1e-11)
          stop("Installed package contribution/estimate parity failed")
      }
    }
    zi <- rowMeans(contributions$matching_estimated_zero_within_fold)
    ii <- rowMeans(contributions$matching_estimated_intercept_within_fold)
    if(max(abs(zi-ii))>1e-11) stop("Within-fold intercept cancellation failed")
    all_tau <- do.call(rbind,contributions); est <- rowMeans(all_tau)
    centered <- all_tau-est; exact_sd <- sqrt(rowSums(centered^2))/n
    set.seed(sim$seeds$multiplier)
    xi <- matrix(rexp(n*nboot)-1,n,nboot)
    delta <- centered%*%xi/n
    q <- t(apply(delta,1L,quantile,probs=c(.025,.975),names=FALSE))
    draw_sd <- apply(delta,1L,sd); rows <- list(); j <- length(sim$truth)
    for(i in seq_len(nrow(specs))) {
      z <- (i-1L)*j+seq_len(j)
      rows[[length(rows)+1L]] <- rd_result(sim,cell,replication,specs$method[i],est[z],exact_sd[z],
                                         est[z]-q[z,2L],est[z]-q[z,1L],draw_sd[z])
    }
    for(g in c("estimated","true")) for(a in c("linear","true"))
      rows[[length(rows)+1L]] <- rd_result(sim,cell,replication,paste("aipw",g,a,sep="_"),
                                         rd_aipw(aa[[a]],pp[[g]],y,tr))
    for(a in c("linear","true"))
      rows[[length(rows)+1L]] <- rd_result(sim,cell,replication,paste("outcome_regression",a,sep="_"),
                                         drop(rd_contrast(k)%*%rowMeans(aa[[a]])))
    result <- do.call(rbind,rows)
    if(any(!is.finite(result$estimate))) stop("Nonfinite estimate")
    matched <- startsWith(result$method,"matching_")
    if(any(!is.finite(as.matrix(result[matched,c("conditional_multiplier_sd","ci_lower","ci_upper")]))))
      stop("Nonfinite matching inference diagnostic")
    clipping <- data.frame(cell=cell$cell,replication=replication,gps=c("estimated","true"),
       floor_count=c(sum(d$clipping$probability_floor_applied),truth_z$floor_count),
       cap_count=c(sum(d$clipping$coordinate_cap_applied),truth_z$cap_count))
    list(results=result,diagnostics=do.call(rbind,diag_rows),clipping=clipping,
         parity=list(matches=TRUE,weights=TRUE,contributions=TRUE,estimates=TRUE,recipient_identity=TRUE),
         input_hash=rd_hash_object(list(data=sim$data,probability=sim$probability,outcome=sim$true_outcome,fold=d$fold_id)))
  },warning=function(w) {warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")}),
  error=function(e)e)
  warn <- if(length(warnings)) paste(unique(warnings),collapse=" | ") else NA_character_
  if(inherits(answer,"error")) {
    answer <- list(results=do.call(rbind,lapply(all_methods,function(m) rd_result(sim,cell,replication,m,
      status="error",stage=stage,warning=warn,error=conditionMessage(answer)))),diagnostics=NULL,clipping=NULL,parity=NULL)
  } else answer$results$warning <- warn
  c(list(signature=signature,cell=cell$cell,replication=replication,seeds=sim$seeds,
         elapsed_seconds=proc.time()[["elapsed"]]-start),answer)
}

rd_summarize <- function(objects,output_dir) {
  rows <- do.call(rbind,lapply(objects,`[[`,"results"))
  keys <- c("cell","replication","method","contrast")
  stopifnot(!anyDuplicated(rows[keys]))
  groups <- split(rows,interaction(rows$cell,rows$method,rows$contrast,drop=TRUE))
  perf <- do.call(rbind,lapply(groups,function(x) {
    ok <- x$status=="success" & is.finite(x$estimate); good <- x[ok,,drop=FALSE]
    n <- nrow(good); attempted <- nrow(x); error <- good$estimate-good$truth
    emp <- if(n>1L) sd(good$estimate) else NA_real_
    ci <- startsWith(x$method[1L],"matching_")
    valid <- ci & good$ci_lower<=good$ci_upper & is.finite(good$ci_lower) & is.finite(good$ci_upper)
    nc <- sum(valid); cov <- if(ci) sum(good$covered[valid]) else NA_integer_
    bounds <- if(ci) rd_wilson(cov,nc) else c(NA_real_,NA_real_)
    p <- if(ci && nc) cov/nc else NA_real_
    data.frame(cell=x$cell[1L],k=x$k[1L],n=x$n[1L],support=x$support[1L],method=x$method[1L],contrast=x$contrast[1L],
       attempted=attempted,successful=n,failed=attempted-n,warned=sum(!is.na(x$warning)),
       signed_bias=mean(error),bias_mcse=if(n>1L) sd(error)/sqrt(n) else NA_real_,empirical_sd=emp,
       rmse=sqrt(mean(error^2)),mean_conditional_multiplier_sd=if(ci) mean(good$conditional_multiplier_sd) else NA_real_,
       multiplier_sd_over_empirical_sd=if(ci) mean(good$conditional_multiplier_sd)/emp else NA_real_,
       bias_over_empirical_sd=mean(error)/emp,valid_intervals=if(ci) nc else NA_integer_,
       coverage=p,coverage_mcse=if(ci && nc) sqrt(p*(1-p)/nc) else NA_real_,wilson_lower=bounds[1L],wilson_upper=bounds[2L],
       operational_coverage=if(ci) cov/attempted else NA_real_)
  }))
  matched <- rows[startsWith(rows$method,"matching_"),,drop=FALSE]
  dataset <- do.call(rbind,lapply(split(matched,interaction(matched$cell,matched$method,matched$replication,drop=TRUE)),function(x) {
    good <- x$status=="success" & is.finite(x$ci_lower) & is.finite(x$ci_upper)
    data.frame(cell=x$cell[1L],method=x$method[1L],replication=x$replication[1L],
      all_valid=all(good),mean_coverage_valid=if(all(good)) mean(x$covered) else NA_real_,
      mean_coverage_operational=mean(ifelse(good,x$covered,FALSE)))
  }))
  dataset_summary <- do.call(rbind,lapply(split(dataset,interaction(dataset$cell,dataset$method,drop=TRUE)),function(x) {
    v <- x$mean_coverage_valid[is.finite(x$mean_coverage_valid)]; r <- nrow(x)
    data.frame(cell=x$cell[1L],method=x$method[1L],attempted_datasets=r,complete_datasets=length(v),
      mean_coverage=mean(v),mean_coverage_mcse=if(length(v)>1L) sd(v)/sqrt(length(v)) else NA_real_,
      operational_mean_coverage=mean(x$mean_coverage_operational),
      operational_mcse=if(r>1L) sd(x$mean_coverage_operational)/sqrt(r) else NA_real_)
  }))
  base <- rows[rows$method=="matching_estimated_linear_pooled",c("cell","replication","contrast","estimate","truth","status")]
  names(base)[4:6] <- c("baseline_estimate","baseline_truth","baseline_status")
  paired <- merge(rows,base,by=c("cell","replication","contrast"),all.x=TRUE,sort=FALSE)
  paired$estimate_difference <- paired$estimate-paired$baseline_estimate
  paired$squared_error_difference <- (paired$estimate-paired$truth)^2-(paired$baseline_estimate-paired$baseline_truth)^2
  paired_summary <- do.call(rbind,lapply(split(paired,interaction(paired$cell,paired$method,paired$contrast,drop=TRUE)),function(x) {
    good <- x$status=="success" & x$baseline_status=="success"
    d <- x$estimate_difference[good]; mse <- x$squared_error_difference[good]
    data.frame(cell=x$cell[1L],method=x$method[1L],contrast=x$contrast[1L],attempted_pairs=nrow(x),valid_pairs=sum(good),
      mean_estimate_difference=mean(d),difference_mcse=if(length(d)>1L) sd(d)/sqrt(length(d)) else NA_real_,
      mean_squared_error_difference=mean(mse),squared_error_difference_mcse=if(length(mse)>1L) sd(mse)/sqrt(length(mse)) else NA_real_)
  }))
  diagnostics <- do.call(rbind,lapply(objects,`[[`,"diagnostics")); clipping <- do.call(rbind,lapply(objects,`[[`,"clipping"))
  status <- unique(rows[c("cell","replication","method","status","stage","warning","error")])
  save_csv <- function(x,name) write.csv(x,file.path(output_dir,name),row.names=FALSE,na="")
  save_csv(rows,"replication_results.csv"); save_csv(perf,"performance_by_contrast.csv")
  save_csv(dataset,"dataset_coverage.csv"); save_csv(dataset_summary,"mean_coverage_mcse.csv")
  save_csv(paired_summary,"paired_performance.csv"); save_csv(status,"fit_status.csv")
  save_csv(diagnostics,"design_diagnostics.csv"); save_csv(clipping,"clipping_by_dataset.csv")
  times <- do.call(rbind,lapply(objects,function(x)data.frame(cell=x$cell,replication=x$replication,seconds=x$elapsed_seconds)))
  save_csv(times,"runtime.csv")
  invisible(list(performance=perf,coverage=dataset_summary,status=status,runtime=times))
}

rd_existing_coverage_mcse <- function(input_csv,output_dir) {
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE); before <- rd_sha(input_csv)
  x <- read.csv(input_csv,stringsAsFactors=FALSE); x <- x[x$method=="bcgpsm_logit_lm",,drop=FALSE]
  stopifnot(!anyDuplicated(x[c("scenario_id","replication","contrast")]))
  per_dataset <- do.call(rbind,lapply(split(x,interaction(x$scenario_id,x$replication,drop=TRUE)),function(z) {
    valid <- z$status=="success" & is.finite(z$ci_lower) & is.finite(z$ci_upper)
    data.frame(scenario_id=z$scenario_id[1L],replication=z$replication[1L],contrasts=nrow(z),all_valid=all(valid),
      mean_coverage=if(all(valid)) mean(z$covered) else NA_real_,operational=mean(ifelse(valid,z$covered,FALSE)))
  }))
  out <- do.call(rbind,lapply(split(per_dataset,per_dataset$scenario_id),function(z) {
    v <- z$mean_coverage[is.finite(z$mean_coverage)]
    data.frame(scenario_id=z$scenario_id[1L],attempted_datasets=nrow(z),valid_datasets=length(v),
      contrasts=unique(z$contrasts),mean_coverage=mean(v),mean_coverage_mcse=sd(v)/sqrt(length(v)),
      operational_mean_coverage=mean(z$operational),operational_mcse=sd(z$operational)/sqrt(nrow(z)))
  }))
  stopifnot(identical(before,rd_sha(input_csv)))
  write.csv(per_dataset,file.path(output_dir,"existing_dataset_coverage.csv"),row.names=FALSE)
  write.csv(out,file.path(output_dir,"existing_mean_coverage_mcse.csv"),row.names=FALSE)
  write.csv(data.frame(path=names(before),sha256=unname(before)),file.path(output_dir,"existing_input_sha256.csv"),row.names=FALSE)
  out
}

rd_unit_checks <- function(api) {
  tr <- factor(rep(LETTERS[1:3],each=4)); n <- length(tr); fold <- rep(c(1L,2L),6L)
  z <- matrix(c(seq_len(n),sin(seq_len(n))),n,2L); y <- (seq_len(n))^2/11
  zero <- matrix(0,3L,n); intercept <- rd_intercept(y,tr,fold)
  for(e in c("pooled","within_fold")) {
    g <- rd_graph(z,tr,fold,e); a <- matrix(seq_len(3L*n)/17,3L,n)
    cc <- rd_contributions(a,g,y,tr)
    stopifnot(max(abs(rd_recipient_means(a,g,y,tr)-rowMeans(cc$psi)))<1e-12,all(rowSums(g$weights)==n))
    zd <- rd_contributions(zero,g,y,tr)$estimate; id <- rd_contributions(intercept,g,y,tr)$estimate
    if(e=="within_fold") stopifnot(max(abs(zd-id))<1e-12) else stopifnot(max(abs(zd-id))>1e-4)
  }
  L <- .8*sqrt(3)*max(rowSums(abs(rd_beta())))
  stopifnot(L<10,exp(-L)/(1+4*exp(L))>1e-6)
  # Finite independent symmetric product measure verifies all centering identities exactly.
  x <- as.matrix(expand.grid(rep(list(c(-1,1)),6L)))
  h <- .60*(x[,1]^2-1)+.40*sin(x[,2])+.35*x[,1]*x[,3]+.20*(x[,4]^2-1)
  stopifnot(abs(mean(h))<1e-15)
  g <- c(-2,.2,1,4,3); centered <- g-mean(g)
  exact_var <- sum(centered^2)/length(g)^2
  count_cov <- diag(length(g))-matrix(1/length(g),length(g),length(g))
  stopifnot(abs(drop(t(centered)%*%count_cov%*%centered)/length(g)^2-exact_var)<1e-14)
  sim <- rd_simulate(transform(rd_scenarios()[1L,],n=120L),900L,"pilot")
  fit <- rd_fit_call(sim,api,19L,5L); d <- api$matching_design(fit)
  g <- rd_graph(d$coordinates,d$treatment,d$fold_id,"pooled")
  stopifnot(identical(g$matches,d$matches),identical(g$weights,d$weights))
  # Literal recipient imputation equals installed estimates, including intercept alias.
  a <- rd_intercept(d$outcome,d$treatment,d$fold_id)
  set.seed(sim$seeds$fit)
  args <- list(data=sim$data,treatment=1L,treatment_ref="A",covariate=2:7,outcome=8L,
       gps_model="logit",outcome_model="none",folds=5L,fold_seed=sim$seeds$fold,gps_seed=sim$seeds$gps,
       outcome_seed=sim$seeds$outcome,nboot=19L,boot_weight="exp",match_ratio=1L,two_step_calibration=FALSE)
  if(!is.null(attr(api,"inference_args",exact=TRUE))) args <- c(args,attr(api,"inference_args",exact=TRUE))
  alias_fit <- suppressWarnings(do.call(api$dr_gpsm,args)); alias <- api$matching_design(alias_fit)
  stopifnot(max(abs(alias$outcome_predictions-a))<1e-12,
            max(abs(rd_contributions(a,g,d$outcome,d$treatment)$estimate-alias_fit$estimate))<1e-12)
  TRUE
}

run_statistical_diagnostics <- function(package_library,output_dir,script_file,protocol_file,
       scenarios=rd_scenarios(),replications=seq_len(150L),phase=c("full","pilot","reviewer"),
       nboot=999L,folds=5L,inference_args=NULL,run_unit_checks=TRUE) {
  phase <- match.arg(phase)
  if(!identical(as.character(getRversion()),"4.4.2")) stop("Use the pinned R 4.4.2 runtime")
  package_library <- normalizePath(package_library,mustWork=TRUE)
  if("BC.GPSM"%in%loadedNamespaces() && normalizePath(getNamespaceInfo(asNamespace("BC.GPSM"),"path"))!=
       normalizePath(file.path(package_library,"BC.GPSM"))) stop("Different BC.GPSM namespace already loaded")
  .libPaths(c(package_library,.libPaths())); requireNamespace("BC.GPSM"); requireNamespace("RANN")
  api <- list(dr_gpsm=getExportedValue("BC.GPSM","dr_gpsm"),matching_design=getExportedValue("BC.GPSM","matching_design"))
  attr(api,"inference_args") <- inference_args
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE); output_dir <- normalizePath(output_dir)
  package_path <- getNamespaceInfo(asNamespace("BC.GPSM"),"path")
  input_paths <- c(script_file,protocol_file,list.files(package_path,recursive=TRUE,full.names=TRUE))
  input_paths <- input_paths[!dir.exists(input_paths)]; hashes <- rd_sha(input_paths)
  identity <- list(R=as.character(getRversion()),platform=R.version$platform,package=as.character(packageVersion("BC.GPSM")),
      dependencies=lapply(c("nnet","RANN"),function(p) list(name=p,version=as.character(packageVersion(p)),path=find.package(p))),
      source_hashes=unname(hashes),source_names=basename(names(hashes)),scenarios=scenarios,replications=as.integer(replications),
      phase=phase,nboot=as.integer(nboot),folds=as.integer(folds),inference_args=inference_args)
  signature <- rd_hash_object(identity); manifest <- c(identity,list(signature=signature,package_path=package_path,input_hashes=hashes))
  manifest_path <- file.path(output_dir,"manifest.rds")
  if(file.exists(manifest_path) && !identical(readRDS(manifest_path)$signature,signature)) stop("Existing output signature differs")
  rd_atomic_save(manifest,manifest_path)
  write.csv(data.frame(path=names(hashes),sha256=unname(hashes)),file.path(output_dir,"input_hashes_before.csv"),row.names=FALSE)
  write.csv(scenarios,file.path(output_dir,"scenarios.csv"),row.names=FALSE)
  capture.output(sessionInfo(),file=file.path(output_dir,"sessionInfo.txt"))
  source_dir <- file.path(output_dir,"source"); dir.create(source_dir,showWarnings=FALSE)
  for(p in c(script_file,protocol_file)) {
    dest <- file.path(source_dir,basename(p)); if(!file.exists(dest)) stopifnot(file.copy(p,dest))
    stopifnot(unname(rd_sha(p))==unname(rd_sha(dest)))
  }
  package_archive <- file.path(source_dir,"installed_package")
  if(!dir.exists(package_archive)) {dir.create(package_archive);stopifnot(file.copy(package_path,package_archive,recursive=TRUE))}
  original <- list.files(package_path,recursive=TRUE,full.names=TRUE); original <- original[!dir.exists(original)]
  copied <- file.path(package_archive,"BC.GPSM",substring(original,nchar(package_path)+2L))
  stopifnot(identical(unname(rd_sha(original)),unname(rd_sha(copied))))
  if(run_unit_checks) {
    stopifnot(rd_unit_checks(api)); writeLines("PASS: centering, positivity, recipient identity, own-arm retention, weights, donor eligibility, intercept semantics, conditional variance and installed graph parity.",file.path(output_dir,"UNIT_CHECKS.txt"))
  }
  objects <- vector("list",nrow(scenarios)*length(replications)); count <- 0L
  for(i in seq_len(nrow(scenarios))) for(r in replications) {
    cell <- scenarios[i,,drop=FALSE]; count <- count+1L
    path <- file.path(output_dir,"checkpoints",cell$cell,sprintf("rep_%04d.rds",r))
    if(file.exists(path)) {
      obj <- readRDS(path)
      stopifnot(identical(obj$signature,signature),identical(obj$cell,cell$cell),obj$replication==r)
    } else {
      obj <- rd_one(cell,r,phase,api,signature,nboot,folds); rd_atomic_save(obj,path)
    }
    objects[[count]] <- obj
    cat(sprintf("%s %d/%d: %s rep %d, %.3fs, %s\n",phase,count,length(objects),cell$cell,r,obj$elapsed_seconds,
                paste(unique(obj$results$status),collapse=","))); flush.console()
  }
  result <- rd_summarize(objects,output_dir)
  after <- rd_sha(input_paths); stopifnot(identical(hashes,after))
  write.csv(data.frame(path=names(after),sha256=unname(after)),file.path(output_dir,"input_hashes_after.csv"),row.names=FALSE)
  writeLines(c("Input SHA256s unchanged",paste("Attempted datasets:",length(objects)),
       paste("Method records:",nrow(result$status)),paste("Failed method records:",sum(result$status$status!="success")),
       paste("Warned method records:",sum(!is.na(result$status$warning)))),file.path(output_dir,"COMPLETION.txt"))
  invisible(result)
}
