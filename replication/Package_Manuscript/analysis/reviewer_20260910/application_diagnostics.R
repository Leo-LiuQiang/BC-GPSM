# Reviewer application diagnostics. All permutation analyses hold predictions,
# fold memberships and final coordinates fixed on retained-row identifiers.
# This file defines functions and does not start fitting when sourced.
rr_sha <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
rr_csv <- function(x, path) utils::write.csv(x, path, row.names = FALSE)
rr_bind <- function(x) { z <- do.call(rbind, x); rownames(z) <- NULL; z }
rr_elapsed <- function() unname(proc.time()[["elapsed"]])
rr_source_manifest <- function(paths, output) {
  rr_csv(data.frame(path = normalizePath(paths), sha256 = vapply(paths, rr_sha, character(1)),
                    bytes = unname(file.info(paths)$size)), output)
}
rr_graph <- function(d, coordinates = d$coordinates, order = seq_along(d$treatment), M = ncol(d$matches[[1L]])) {
  n <- length(d$treatment); lev <- levels(d$treatment); K <- length(lev)
  stopifnot(identical(sort(order), seq_len(n)), nrow(coordinates) == n, all(is.finite(coordinates)))
  matches <- distances <- setNames(vector("list", K), lev)
  reuse <- weights <- matrix(0, K, n, dimnames = list(lev, NULL))
  for (k in seq_len(K)) {
    donors <- order[d$treatment[order] == lev[k]]
    recipients <- order[d$treatment[order] != lev[k]]
    stopifnot(length(donors) >= M)
    nn <- RANN::nn2(coordinates[donors, , drop = FALSE], coordinates[recipients, , drop = FALSE],
                    k = M, treetype = "kd", searchtype = "priority")
    mat <- matrix(NA_integer_, n, M); dst <- matrix(NA_real_, n, M)
    mat[recipients, ] <- matrix(donors[as.vector(nn$nn.idx)], nrow = length(recipients), ncol = M)
    dst[recipients, ] <- matrix(nn$nn.dists, nrow = length(recipients), ncol = M)
    mat[donors, 1L] <- donors; dst[donors, 1L] <- 0
    reuse[k, ] <- tabulate(as.vector(mat[recipients, , drop = FALSE]), nbins = n)
    weights[k, donors] <- 1 + reuse[k, donors]/M
    matches[[k]] <- mat; distances[[k]] <- dst
  }
  psi <- d$outcome_predictions + weights * (matrix(d$outcome, K, n, byrow = TRUE) - d$outcome_predictions)
  C <- BC.GPSM::build_contrast(lev, ref = lev[1L]); tau <- C %*% psi
  z <- d; z$coordinates <- coordinates; z$matches <- matches; z$distances <- distances
  z$reuse_counts <- reuse; z$weights <- weights; z$psi <- psi; z$tau <- tau
  stopifnot(max(abs(rowSums(weights) - n)) < 1e-9)
  # Independent recipient-level calculation verifies own-arm observed outcomes.
  imputed <- d$outcome_predictions
  for (k in seq_len(K)) {
    own <- which(d$treatment == lev[k]); other <- which(d$treatment != lev[k])
    imputed[k, own] <- d$outcome[own]
    donor <- matches[[k]][other, , drop = FALSE]
    residual <- d$outcome - d$outcome_predictions[k, ]
    imputed[k, other] <- d$outcome_predictions[k, other] + rowMeans(matrix(residual[donor], nrow = length(other)))
  }
  stopifnot(max(abs(rowMeans(imputed) - rowMeans(psi))) < 1e-10)
  z
}
rr_balance_cache <- function(d) {
  x <- stats::model.matrix(~ . - 1, data = d$covariates); lev <- levels(d$treatment)
  pairs <- utils::combn(seq_along(lev), 2L)
  v <- t(vapply(lev, function(t) apply(x[d$treatment == t, , drop = FALSE], 2L, stats::var), numeric(ncol(x))))
  pair_sd <- sqrt((v[pairs[1L, ], , drop = FALSE] + v[pairs[2L, ], , drop = FALSE])/2)
  list(x = x, lev = lev, pairs = pairs, pair_sd = pair_sd, target = colMeans(x), target_sd = apply(x, 2L, stats::sd))
}
rr_divide <- function(delta, denom) {
  z <- delta/denom; z[denom == 0 & delta == 0] <- 0; z
}
rr_target_balance <- function(d, cache = rr_balance_cache(d)) {
  before <- t(vapply(cache$lev, function(t) colMeans(cache$x[d$treatment == t, , drop = FALSE]), numeric(ncol(cache$x))))
  after <- (d$weights %*% cache$x)/rowSums(d$weights)
  rr_bind(lapply(seq_along(cache$lev), function(k) rr_bind(lapply(c("Before", "After"), function(sample) {
    m <- if (sample == "Before") before[k, ] else after[k, ]
    smd <- rr_divide(m - cache$target, cache$target_sd)
    data.frame(treatment = cache$lev[k], covariate = colnames(cache$x), sample = sample,
               mean = m, target_mean = cache$target, denominator = cache$target_sd, smd = smd, abs_smd = abs(smd))
  }))))
}
rr_graph_metrics <- function(d, cache, original = NULL) {
  n <- length(d$treatment); K <- length(cache$lev)
  means <- (d$weights %*% cache$x)/rowSums(d$weights)
  pair_delta <- means[cache$pairs[2L, ], , drop = FALSE] - means[cache$pairs[1L, ], , drop = FALSE]
  pair <- rr_divide(pair_delta, cache$pair_sd)
  target_delta <- sweep(means, 2L, cache$target, "-")
  target <- sweep(target_delta, 2L, cache$target_sd, "/")
  target[is.nan(target) & target_delta == 0] <- 0
  reuse <- rr_bind(lapply(seq_len(K), function(k) {
    w <- d$weights[k, d$treatment == cache$lev[k]]
    data.frame(arm = cache$lev[k], donors = length(w), ESS = sum(w)^2/sum(w^2),
               ESS_fraction = (sum(w)^2/sum(w^2))/length(w), max_weight = max(w), max_weight_share = max(w)/n,
               top_one_percent_share = sum(sort(w, decreasing = TRUE)[seq_len(max(1L, ceiling(.01 * length(w))))])/n)
  }))
  changed <- if (is.null(original)) 0 else sum(vapply(seq_len(K), function(k) {
    rows <- d$treatment != cache$lev[k]
    sum(d$matches[[k]][rows, , drop = FALSE] != original$matches[[k]][rows, , drop = FALSE])
  }, numeric(1)))/(n*(K-1L)*ncol(d$matches[[1L]]))
  summary <- data.frame(max_pair_abs_smd = max(abs(pair)), max_target_abs_smd = max(abs(target)),
                        min_ESS = min(reuse$ESS), min_ESS_fraction = min(reuse$ESS_fraction),
                        max_weight = max(reuse$max_weight), max_weight_share = max(reuse$max_weight_share),
                        max_top_one_percent_share = max(reuse$top_one_percent_share), donor_assignment_changed = changed)
  list(summary = summary, reuse = reuse)
}
rr_prediction_loss <- function(d) {
  n <- length(d$treatment); K <- nlevels(d$treatment); idx <- cbind(seq_len(n), as.integer(d$treatment))
  onehot <- matrix(0,n,K); onehot[idx] <- 1
  data.frame(log_loss = -mean(log(d$probabilities[idx])), Brier = mean(rowSums((onehot-d$probabilities)^2)),
             uniform_log_loss = log(K), uniform_Brier = 1 - 1/K,
             observed_outcome_RMSE = sqrt(mean((d$outcome - d$outcome_predictions[cbind(as.integer(d$treatment),seq_len(n))])^2)))
}
rr_permutations <- function(d, orders, dataset, model, output, verify_saved = TRUE) {
  cache <- rr_balance_cache(d); original <- rr_graph(d)
  if (verify_saved) {
    stopifnot(all(vapply(seq_along(d$matches), function(k) identical(unname(original$matches[[k]]), unname(d$matches[[k]])), logical(1))),
              max(abs(original$psi - d$psi)) < 1e-10, max(abs(original$tau - d$tau)) < 1e-10)
  }
  baseline <- rowMeans(original$tau)
  results <- vector("list", length(orders)+1L); metrics <- vector("list",length(results))
  for (j in 0:length(orders)) {
    g <- if (j == 0L) original else rr_graph(d, order = orders[[j]])
    results[[j+1L]] <- data.frame(dataset = dataset, model = model, permutation = j,
       contrast = names(baseline), estimate = rowMeans(g$tau), baseline = baseline, delta = rowMeans(g$tau)-baseline)
    metrics[[j+1L]] <- cbind(data.frame(dataset=dataset, model=model, permutation=j), rr_graph_metrics(g,cache,original)$summary)
  }
  results <- rr_bind(results); metrics <- rr_bind(metrics)
  rr_csv(results,file.path(output,paste0(dataset,"_",model,"_permutation_points.csv")))
  rr_csv(metrics,file.path(output,paste0(dataset,"_",model,"_permutation_design.csv")))
  summary <- rr_bind(lapply(split(results[results$permutation>0, ],results$contrast[results$permutation>0]),function(z) {
    data.frame(dataset=dataset,model=model,contrast=z$contrast[1],baseline=z$baseline[1],minimum=min(z$estimate),maximum=max(z$estimate),
               range=diff(range(z$estimate)),SD=stats::sd(z$estimate),max_abs_delta=max(abs(z$delta)))
  }))
  list(points=results,design=metrics,summary=summary)
}
rr_geometry <- function(d, dataset, model, output) {
  oldlev <- levels(d$treatment); C <- BC.GPSM::build_contrast(oldlev,ref=oldlev[1L]); cache<-rr_balance_cache(d)
  rows<-list();metrics<-list()
  for (ref in oldlev) {
    lev<-c(ref,setdiff(oldlev,ref)); P<-d$probabilities[,lev,drop=FALSE]
    # The source matrix is already normalized. Re-reference fixed probabilities,
    # then follow the frozen cap and global scaling; no nuisance refitting.
    V<-log(P[,-1,drop=FALSE]/P[,1]); cap<-d$clipping$log_cap
    if(is.null(cap)) cap<-10
    V<-pmax(pmin(V,cap),-cap);Z<-scale(V);Z[is.na(Z)]<-0
    g<-rr_graph(d,coordinates=Z)
    estimate<-drop(C%*%rowMeans(g$psi)); names(estimate)<-rownames(C)
    rows[[ref]]<-data.frame(dataset=dataset,model=model,reference=ref,contrast=names(estimate),estimate=estimate,
                            baseline=rowMeans(d$tau),delta=estimate-rowMeans(d$tau))
    metrics[[ref]]<-cbind(data.frame(dataset=dataset,model=model,reference=ref),rr_graph_metrics(g,cache,d)$summary)
  }
  list(points=rr_bind(rows),design=rr_bind(metrics))
}
rr_trace <- function(d,dataset,model,output) {
  idx<-which(d$weights==max(d$weights),arr.ind=TRUE)[1, ];k<-idx[1];donor<-idx[2];lev<-levels(d$treatment)
  recipients<-which(d$matches[[k]][,1L]==donor & d$treatment!=lev[k]); rows<-head(recipients,12L)
  trace<-data.frame(donor_retained_id=donor,recipient_retained_id=recipients,donor_treatment=lev[k],
    recipient_treatment=as.character(d$treatment[recipients]),donor_fold=d$fold_id[donor],recipient_fold=d$fold_id[recipients],
    distance=d$distances[[k]][recipients,1L],donor_outcome=d$outcome[donor],donor_prediction=d$outcome_predictions[k,donor],
    recipient_prediction=d$outcome_predictions[k,recipients],correction=d$outcome_predictions[k,recipients]-d$outcome_predictions[k,donor],
    imputed_outcome=d$outcome[donor]+d$outcome_predictions[k,recipients]-d$outcome_predictions[k,donor])
  rr_csv(trace,file.path(output,paste0(dataset,"_",model,"_donor_trace.csv")))
  rr_csv(head(trace,12L),file.path(output,paste0(dataset,"_",model,"_donor_trace_head.csv")))
  rr_csv(data.frame(donor_retained_id=donor,treatment=lev[k],fold=d$fold_id[donor],cross_arm_reuse=length(recipients),
                    weight=d$weights[k,donor],weight_share=d$weights[k,donor]/length(d$treatment),
                    outcome=d$outcome[donor],prediction=d$outcome_predictions[k,donor],residual=d$outcome[donor]-d$outcome_predictions[k,donor],
                    weighted_residual_contribution=d$weights[k,donor]*(d$outcome[donor]-d$outcome_predictions[k,donor])/length(d$treatment)),
         file.path(output,paste0(dataset,"_",model,"_donor_trace_summary.csv")))
}
rr_coding <- function(input_root,output) {
  frame<-readRDS(file.path(input_root,"actg175","frames.rds"));x<-frame$data[,frame$covariates,drop=FALSE]
  numeric_matrix<-stats::model.matrix(~.,data=x)
  factor_x<-x;factor_x$strat<-factor(factor_x$strat);factor_x$str2<-NULL
  factor_matrix<-stats::model.matrix(~.,data=factor_x)
  residual_a<-qr.resid(qr(numeric_matrix),factor_matrix)
  residual_b<-qr.resid(qr(factor_matrix),numeric_matrix)
  out<-data.frame(variable=c("strat","str2"),class=vapply(x[c("strat","str2")],function(z)class(z)[1L],character(1)),
                   distinct=vapply(x[c("strat","str2")],function(z)paste(sort(unique(z)),collapse=","),character(1)))
  rr_csv(out,file.path(output,"actg_coding.csv"));rr_csv(as.data.frame(table(strat=x$strat,str2=x$str2)),file.path(output,"actg_strat_str2_table.csv"))
  check<-data.frame(numeric_columns=ncol(numeric_matrix),numeric_rank=qr(numeric_matrix)$rank,factor_columns=ncol(factor_matrix),
                    factor_rank=qr(factor_matrix)$rank,numeric_spans_factor=max(abs(residual_a)),factor_spans_numeric=max(abs(residual_b)),
                    str2_equals_I_strat_above_1=all(x$str2==as.integer(x$strat>1)))
  rr_csv(check,file.path(output,"actg_coding_column_space.csv"))
  stopifnot(max(abs(residual_a))<1e-8,max(abs(residual_b))<1e-8)
  writeLines(c("strat is numeric in the retained analysis; jointly with str2 and an intercept it spans a three-category stratum effect.",
                "Factor(strat) with redundant str2 removed spans the same linear/logit model space; retaining str2 after factor coding introduces redundancy.",
                "No distinct primary factor-coding model is needed. This column-space result does not assert coding equivalence for flexible tree learners or optimizer paths."),file.path(output,"actg_coding_interpretation.txt"))
}
rr_application_diagnostics <- function(input_root,output_root,permutations=100L) {
  stopifnot(getRversion()=="4.4.2",permutations>=1L)
  dir.create(output_root,recursive=TRUE,showWarnings=FALSE)
  began<-rr_elapsed(); all_summary<-all_metrics<-losses<-target<-geopoints<-geometrics<-list(); inputs<-character();decisions<-list()
  for(dataset in c("actg175","project_star")) {
    framepath<-file.path(input_root,dataset,"frames.rds");frame<-readRDS(framepath);inputs<-c(inputs,framepath)
    n<-nrow(frame$data);set.seed(2026091001L+match(dataset,c("actg175","project_star")))
    orders<-replicate(permutations,sample.int(n),simplify=FALSE)
    saveRDS(list(orders=orders,stable_id=seq_len(n),analytic_row_name=rownames(frame$data)),file.path(output_root,paste0(dataset,"_permutation_orders.rds")))
    for(model in c("logit","gam","gbm")) {
      path<-file.path(input_root,dataset,"fits",paste0(model,"_lm.rds"));record<-readRDS(path);inputs<-c(inputs,path)
      stopifnot(isTRUE(record$success));d<-BC.GPSM::matching_design(record$fit)
      message(dataset," ",model," fixed-design permutations")
      z<-rr_permutations(d,orders,dataset,model,output_root)
      tag<-paste(dataset,model,sep="_");all_summary[[tag]]<-z$summary;all_metrics[[tag]]<-z$design
      losses[[tag]]<-cbind(data.frame(dataset=dataset,model=model),rr_prediction_loss(d))
      target[[tag]]<-cbind(data.frame(dataset=dataset,model=model),rr_target_balance(d))
      cache<-rr_balance_cache(d);m<-rr_graph_metrics(d,cache)$summary
      decisions[[tag]]<-cbind(data.frame(dataset=dataset,model=model),m,
         flag_balance=m$max_pair_abs_smd>.25 | m$max_target_abs_smd>.25,
         flag_single_donor=m$max_weight_share>.05,flag_ESS=m$min_ESS_fraction<.25)
      if(model%in%c("logit","gbm")) {g<-rr_geometry(d,dataset,model,output_root);geopoints[[tag]]<-g$points;geometrics[[tag]]<-g$design}
      if(model=="gbm") rr_trace(d,dataset,model,output_root)
    }
  }
  rr_csv(rr_bind(all_summary),file.path(output_root,"permutation_summary.csv"));rr_csv(rr_bind(all_metrics),file.path(output_root,"permutation_design_all.csv"))
  rr_csv(rr_bind(losses),file.path(output_root,"prediction_benchmarks.csv"));rr_csv(rr_bind(target),file.path(output_root,"arm_target_balance.csv"))
  rr_csv(rr_bind(decisions),file.path(output_root,"descriptive_design_flags.csv"))
  rr_csv(rr_bind(geopoints),file.path(output_root,"fixed_probability_reference_points.csv"));rr_csv(rr_bind(geometrics),file.path(output_root,"fixed_probability_reference_design.csv"))
  rr_coding(input_root,output_root)
  rr_source_manifest(inputs,file.path(output_root,"input_manifest.csv"))
  writeLines(capture.output(sessionInfo()),file.path(output_root,"SESSION.txt"))
  writeLines(c(paste0("elapsed_seconds=",rr_elapsed()-began),paste0("permutations=",permutations),"all identity donor graphs and recipient/reallocated estimates checked; no nuisance refits"),file.path(output_root,"DIAGNOSTICS_COMPLETE.txt"))
  invisible(output_root)
}
