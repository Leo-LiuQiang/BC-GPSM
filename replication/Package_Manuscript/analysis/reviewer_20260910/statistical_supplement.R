# Supporting TeX generated from explicit completed diagnostic inputs; no fitting.
reviewer_statistical_supplement <- function(input_dir,output_dir) {
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  manifest <- readRDS(file.path(input_dir,"manifest.rds"))
  stopifnot(identical(manifest$replications,1:150),nrow(manifest$scenarios)==5L)
  p <- read.csv(file.path(input_dir,"performance_by_contrast.csv"),stringsAsFactors=FALSE)
  paired <- read.csv(file.path(input_dir,"paired_performance.csv"),stringsAsFactors=FALSE)
  raw <- read.csv(file.path(input_dir,"replication_results.csv"),stringsAsFactors=FALSE)
  stopifnot(nrow(raw)==105300L,all(raw$status=="success"),all(p$attempted==150L))
  header <- c("% Generated supporting fragment, with explicit producing inputs.",
    paste0("% Package ",manifest$package,"; run signature ",manifest$signature),
    paste0("% Input directory: ",normalizePath(input_dir)))
  cell_labels <- c(r01_k3_n1500_normal="$K=3$, $n=1500$, normal",r02_k4_n1500_normal="$K=4$, $n=1500$, normal",
    r03_k5_n1500_normal="$K=5$, $n=1500$, normal",r04_k5_n6000_normal="$K=5$, $n=6000$, normal",
    r05_k5_n1500_bounded="$K=5$, $n=1500$, bounded")
  methods <- c("matching_estimated_linear_pooled","outcome_regression_linear","aipw_estimated_linear")
  method_labels <- c("Pooled matching","Outcome regression","AIPW")
  aggregate <- do.call(rbind,lapply(names(cell_labels),function(cell) do.call(rbind,lapply(seq_along(methods),function(j) {
    z <- p[p$cell==cell & p$method==methods[j],,drop=FALSE]
    data.frame(cell=cell,method=methods[j],mean_absolute_contrast_bias=mean(abs(z$signed_bias)),
               mean_contrast_rmse=mean(z$rmse),stringsAsFactors=FALSE)
  }))))
  lines <- c(header,"\\begin{tabular}{llrr}","\\toprule",
    "Cell & Point estimator & Mean abs. contrast bias & Mean contrast RMSE \\\\","\\midrule")
  for(cell in names(cell_labels)) for(j in seq_along(methods)) {
    z <- aggregate[aggregate$cell==cell & aggregate$method==methods[j],]
    lines <- c(lines,sprintf("%s & %s & %.3f & %.3f \\\\",if(j==1L) cell_labels[cell] else "",method_labels[j],
                            z$mean_absolute_contrast_bias,z$mean_contrast_rmse))
  }
  writeLines(c(lines,"\\bottomrule","\\end{tabular}"),file.path(output_dir,"paired_point_aggregate_table.tex"))
  write.csv(aggregate,file.path(output_dir,"paired_point_aggregate.csv"),row.names=FALSE)
  selected_cells <- names(cell_labels)[3:5]
  lines <- c(header,"\\begin{tabular}{llrrrr}","\\toprule",
    "Cell & Point estimator & Bias & RMSE & Paired $\\Delta$MSE & MCSE \\\\","\\midrule")
  pair_rows <- list()
  for(cell in selected_cells) for(j in 2:3) {
    z <- p[p$cell==cell & p$method==methods[j] & p$contrast=="EvD",]
    q <- paired[paired$cell==cell & paired$method==methods[j] & paired$contrast=="EvD",]
    stopifnot(nrow(z)==1L,nrow(q)==1L,q$valid_pairs==150L)
    lines <- c(lines,sprintf("%s & %s & %.3f & %.3f & %.4f & %.4f \\\\",
      if(j==2L) cell_labels[cell] else "",method_labels[j],z$signed_bias,z$rmse,
      q$mean_squared_error_difference,q$squared_error_difference_mcse))
    pair_rows[[length(pair_rows)+1L]] <- data.frame(cell=cell,method=methods[j],signed_bias=z$signed_bias,
      rmse=z$rmse,paired_mse_difference=q$mean_squared_error_difference,mcse=q$squared_error_difference_mcse)
  }
  writeLines(c(lines,"\\bottomrule","\\end{tabular}"),file.path(output_dir,"paired_point_EvD_table.tex"))
  write.csv(do.call(rbind,pair_rows),file.path(output_dir,"paired_point_EvD.csv"),row.names=FALSE)
  adjust_methods <- c("matching_estimated_zero_pooled","matching_estimated_intercept_pooled",
                      "matching_estimated_zero_within_fold","matching_estimated_intercept_within_fold")
  adjust_labels <- c("Pooled; zero","Pooled; intercept","Within fold; zero","Within fold; intercept")
  lines <- c(header,"\\begin{tabular}{lrrrrl}","\\toprule",
    "Donors; adjustment & Bias & Emp. SD & Mult. SD & Coverage & MC Wilson interval \\\\","\\midrule")
  reduced <- p[p$cell=="r03_k5_n1500_normal" & p$contrast=="EvD" & p$method%in%adjust_methods,]
  for(j in seq_along(adjust_methods)) {
    z <- reduced[reduced$method==adjust_methods[j],]
    lines <- c(lines,sprintf("%s & %.3f & %.3f & %.3f & %.3f & $[%.3f,%.3f]$ \\\\",adjust_labels[j],
      z$signed_bias,z$empirical_sd,z$mean_conditional_multiplier_sd,z$coverage,z$wilson_lower,z$wilson_upper))
  }
  writeLines(c(lines,"\\bottomrule","\\end{tabular}"),file.path(output_dir,"zero_intercept_table.tex"))
  write.csv(reduced,file.path(output_dir,"zero_intercept_summary.csv"),row.names=FALSE)
  point_differences <- do.call(rbind,lapply(c("pooled","within_fold"),function(e) {
    z <- raw[raw$cell=="r03_k5_n1500_normal" & raw$contrast=="EvD" & raw$method==paste0("matching_estimated_zero_",e),]
    a <- raw[raw$cell=="r03_k5_n1500_normal" & raw$contrast=="EvD" & raw$method==paste0("matching_estimated_intercept_",e),]
    stopifnot(setequal(z$replication,a$replication))
    delta <- a$estimate[match(z$replication,a$replication)]-z$estimate
    data.frame(eligibility=e,mean_intercept_minus_zero=mean(delta),difference_sd=sd(delta),
      minimum=min(delta),maximum=max(delta),max_absolute=max(abs(delta)))
  }))
  write.csv(point_differences,file.path(output_dir,"zero_intercept_point_differences.csv"),row.names=FALSE)
  a <- reduced[reduced$method==adjust_methods[1L],]; b <- reduced[reduced$method==adjust_methods[2L],]
  d0 <- reduced[reduced$method==adjust_methods[3L],]; d1 <- reduced[reduced$method==adjust_methods[4L],]
  mk <- function(cell,method,field) aggregate[aggregate$cell==cell & aggregate$method==method,field]
  claims <- data.frame(claim=c("K3_matching_mean_absolute_contrast_bias","K3_OR_mean_absolute_contrast_bias",
     "K3_matching_mean_contrast_rmse","K3_OR_mean_contrast_rmse","K5_matching_mean_absolute_contrast_bias",
     "K5_OR_mean_absolute_contrast_bias","K5_AIPW_mean_absolute_contrast_bias","K5_pooled_zero_exact_SD",
     "K5_pooled_intercept_exact_SD","K5_within_zero_exact_SD","K5_within_intercept_exact_SD",
     "K5_pooled_intercept_minus_zero_max_abs"),
    value=c(mk(names(cell_labels)[1L],methods[1L],"mean_absolute_contrast_bias"),mk(names(cell_labels)[1L],methods[2L],"mean_absolute_contrast_bias"),
      mk(names(cell_labels)[1L],methods[1L],"mean_contrast_rmse"),mk(names(cell_labels)[1L],methods[2L],"mean_contrast_rmse"),
      mk(names(cell_labels)[3L],methods[1L],"mean_absolute_contrast_bias"),mk(names(cell_labels)[3L],methods[2L],"mean_absolute_contrast_bias"),
      mk(names(cell_labels)[3L],methods[3L],"mean_absolute_contrast_bias"),a$mean_conditional_multiplier_sd,b$mean_conditional_multiplier_sd,
      d0$mean_conditional_multiplier_sd,d1$mean_conditional_multiplier_sd,point_differences$max_absolute[1L]))
  write.csv(claims,file.path(output_dir,"supplement_claims.csv"),row.names=FALSE)
  content <- c(header,
    "\\subsection{Matched mechanism and paired diagnostic estimators}",
    "The five diagnostic cells use normal covariates with $K=3,4,5$ at $n=1500$, normal covariates with $K=5$ at $n=6000$, and bounded covariates with $K=5$ at $n=1500$. Each cell has 150 attempted datasets. The two-per-cell timing pilot uses disjoint seeds and is excluded. Covariates are independent $N(0,1)$ variables in the normal cells and independent $\\operatorname{Uniform}(-\\sqrt{3},\\sqrt{3})$ variables in the bounded cell.",
    "The assignment mechanism takes the first $K-1$ rows of the same coefficient bank used in the higher-arm study,",
    "\\[ B=\\begin{pmatrix} 0.50&-0.30&0.20&0.15&0&0.20\\\\ -0.35&0.45&0.15&-0.20&0.20&0\\\\ 0.20&0.15&-0.45&0.30&-0.15&0.10\\\\ -0.25&-0.20&0.35&0.15&0.25&-0.10 \\end{pmatrix}. \\]",
    "Index treatment A by $t=1$ and set $\\eta_1(X)=0$; for $t=2,\\ldots,K$, $\\eta_t(X)=0.8 B_{t-1,\\cdot}X$ and $e_t(X)=\\exp\\{\\eta_t(X)\\}/\\sum_s\\exp\\{\\eta_s(X)\\}$. In particular, the $K=3$ cell uses only the first two nonreference rows, rather than the earlier three-arm outcome mechanism. Let",
    "\\begin{align*} b(X)&=1+0.60X_1-0.35X_2+0.25X_3+0.20X_4+0.20X_5-0.25X_6,\\\\ h(X)&=0.60(X_1^2-1)+0.40\\sin(X_2)+0.35X_1X_3+0.20(X_4^2-1),\\\\ m_t(X)&=b(X)+0.5(t-1)+q_t h(X), \\end{align*}",
    "where $q=(-0.5,0.5,1,-1,1.5)$ is also truncated to its first $K$ entries. The observed response is $Y=m_T(X)+\\varepsilon$, with independent $\\varepsilon\\sim N(0,1)$. Both covariate distributions give $\\E\\{h(X)\\}=0$, so the superpopulation contrast is $\\tau_{t,s}=0.5(t-s)$. Generated-sample truths are retained separately. Increasing $K$ changes the probability normalization, allocation across arms, available donors and contrast set as well as the coordinate dimension.",
    "For bounded support, $|\\eta_t(X)|\\le L=0.8\\sqrt{3}(1.35)\\approx1.871$. Every true probability is at least $\\exp(-L)/\\{1+(K-1)\\exp(L)\\}$, approximately $0.00571$ at $K=5$; true ALRs lie inside $[-L,L]$. Thus this control satisfies a uniform positivity bound and does not require the top-level probability floor $10^{-6}$ or cap $10$ for its true scores. Normal support has pointwise positivity without a uniform lower bound. Estimated-score safeguards are measured, rather than assumed inactive.",
    "One fitted logit/linear analysis per dataset supplies five treatment-stratified evaluation folds and the out-of-fold nuisance predictions. All six covariate main effects enter both working models: assignment is correctly specified and the fitted linear outcomes omit the nonlinear terms. The oracle outcome is the known conditional mean $m_t(X_i)$; replacing the fitted outcome with it removes both misspecification and fitting error. True probabilities and fitted probabilities undergo the same top-level floor, normalization, reference-A ALR transformation, cap and global scaling before graph construction. Calibration is disabled and $M=1$ throughout.",
    "Eight central matching variants cross estimated/true GPS, fitted-linear/true outcome predictions, and pooled/within-evaluation-fold donor eligibility. The within-fold diagnostic uses the same globally scaled coordinates and excludes donors outside the recipient's evaluation fold. Its estimate averages recipient imputations over all observations, equivalently weighting fold means by fold size. It is not the separately defined companion reference estimator, and no stability bridge or inference theorem is supplied for it. Four further matching variants use zero or training-fold-intercept adjustment, estimated scores and each eligibility rule. Graphs remain fixed across outcome adjustments.",
    "Two regression-only point estimators average the fitted linear or true outcome predictions. Four AIPW point estimators cross the same two outcome choices with estimated or true probabilities, using $n^{-1}\\sum_i[a_{t,i}+\\one(T_i=t)\\{Y_i-a_{t,i}\\}/\\widetilde e_{t,i}]$ for each treatment mean. Here $\\widetilde e$ is the corresponding normalized probability matrix used by the analysis. All 18 variants share each dataset and its folds; no AIPW or regression-only intervals are computed. The twelve matching variants instead receive the same independently seeded sequence of 999 exponential perturbations, solely for experimental conditional-scale and coverage diagnostics.",
    "\\subsection{Paired point-estimation comparisons}",
    "Mean absolute contrast bias averages the absolute signed biases of the individual contrasts; it is not mean absolute estimation error. Mean contrast RMSE averages their separate RMSEs. The table retains all three fitted-score/linear-outcome point estimators over every matched cell.",
    "\\begin{table}[t!]\\centering\\small",
    "\\input{paired_point_aggregate_table.tex}",
    "\\caption{Paired point-estimation summaries from 150 datasets per cell. All methods share data, folds and nuisance predictions. These summaries do not confer an inferential guarantee on any method.}",
    "\\end{table}",
    sprintf("In the $K=3$, $n=1500$ normal cell, pooled matching has mean absolute contrast bias %.3f and mean contrast RMSE %.3f, compared with %.3f and %.3f for linear regression alone. In the $K=5$, $n=1500$ normal cell, the mean absolute contrast biases are %.3f for matching, %.3f for regression alone and %.3f for AIPW. The empirical ordering is therefore setting-dependent. AIPW has lower mean absolute contrast bias and mean contrast RMSE than matching in these five cells; this is not a general dominance or AIPW interval-validity claim.",claims$value[1L],claims$value[3L],claims$value[2L],claims$value[4L],claims$value[5L],claims$value[6L],claims$value[7L]),
    "For E versus D, paired squared-error differences are computed within each dataset relative to pooled matching with fitted GPS and linear outcomes. A negative difference favors the point comparator. Their Monte Carlo SE is the standard deviation of the 150 paired squared-error differences divided by $\\sqrt{150}$; the two methods are not treated as independent samples.",
    "\\begin{table}[t!]\\centering\\small",
    "\\input{paired_point_EvD_table.tex}",
    "\\caption{E-versus-D point comparisons. $\\Delta$MSE is comparator squared error minus matching squared error, averaged over paired datasets. The final column describes Monte Carlo uncertainty in that difference, not uncertainty about a treatment effect.}",
    "\\end{table}",
    "\\subsection{Zero and intercept adjustment}",
    "Zero adjustment sets $a_{t,i}=0$ and yields unadjusted donor imputation. Intercept adjustment uses treatment-specific means estimated outside each evaluation fold. With pooled matching, a recipient and its donor can belong to different folds, so the two intercept values need not cancel. With within-fold eligibility they cancel algebraically in every recipient imputation; the resulting point estimates equal those from zero adjustment. Their reallocated contributions, and hence their frozen multiplier scales, can nevertheless differ.",
    "\\begin{table}[t!]\\centering\\small",
    "\\input{zero_intercept_table.tex}",
    "\\caption{E versus D under estimated GPS, $K=5$, $n=1500$ and normal covariates. Mult. SD is the mean exact conditional multiplier SD. Wilson intervals quantify Monte Carlo uncertainty in coverage, including when empirical coverage equals one; they are not treatment-effect intervals. High coverage is not evidence that the contribution scale estimates sampling variability correctly.}",
    "\\end{table}",
    sprintf("For pooled donors, zero and intercept adjustment have similar signed biases (%.3f and %.3f) and empirical standard deviations (%.3f and %.3f), but mean conditional multiplier standard deviations %.3f and %.3f. The largest absolute paired point difference is %.4f. With within-fold donors, the point estimates coincide algebraically, yet the conditional scales are %.3f and %.3f and empirical coverages are %.3f and %.3f. This contrast demonstrates why the exact mean-reallocation identity alone does not justify a multiplier sampling-variance approximation. It does not supply a general invalidity theorem for the fitted-linear estimator.",
      a$signed_bias,b$signed_bias,a$empirical_sd,b$empirical_sd,a$mean_conditional_multiplier_sd,b$mean_conditional_multiplier_sd,
      point_differences$max_absolute[1L],d0$mean_conditional_multiplier_sd,d1$mean_conditional_multiplier_sd,d0$coverage,d1$coverage),
    "All prespecified datasets and methods are retained, with failure stages and warnings counted against attempted denominators. The full contrast-level records include signed bias, bias Monte Carlo SE, empirical SD, exact conditional multiplier SD, coverage Monte Carlo SE and Wilson intervals. Mean coverage uncertainty uses the dataset-level mean of its contrast indicators. No contrast-averaged summary treats those indicators as independent, and no favorable oracle result establishes general consistency or interval validity for pooled matching.")
  writeLines(content,file.path(output_dir,"statistical_supplement.tex"))
  invisible(list(aggregate=aggregate,paired=do.call(rbind,pair_rows),adjustment=reduced))
}
