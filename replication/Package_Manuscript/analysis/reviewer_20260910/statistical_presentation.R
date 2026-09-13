# Presentation only: explicit inputs, no fitting and no historical substitution.
reviewer_existing_coverage_figure <- function(input_csv,output_dir) {
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  x <- read.csv(input_csv,stringsAsFactors=FALSE)
  ids <- c("b02_k4_n1500_gps_correct","b04_k5_n1500_gps_correct","b10_k5_n1500_bounded")
  x <- x[x$method=="bcgpsm_logit_lm" & x$scenario_id%in%ids,,drop=FALSE]
  stopifnot(!anyDuplicated(x[c("scenario_id","replication","contrast")] ),all(x$status=="success"))
  wilson <- function(p,n) {
    z <- qnorm(.975); d <- 1+z^2/n
    (p+z^2/(2*n)+c(-1,1)*z*sqrt(p*(1-p)/n+z^2/(4*n^2)))/d
  }
  summary <- do.call(rbind,lapply(split(x,interaction(x$scenario_id,x$contrast,drop=TRUE)),function(z) {
    stopifnot(nrow(z)==500L,length(unique(z$replication))==500L,all(is.finite(z$estimate)),!anyNA(z$covered))
    p <- mean(z$covered); ci <- wilson(p,nrow(z)); bias <- mean(z$estimate-z$truth); emp <- sd(z$estimate)
    data.frame(scenario_id=z$scenario_id[1L],contrast=z$contrast[1L],replications=nrow(z),coverage=p,
      mcse=sqrt(p*(1-p)/nrow(z)),mc_lower=ci[1L],mc_upper=ci[2L],signed_bias=bias,
      empirical_sd=emp,bias_over_empirical_sd=bias/emp)
  }))
  draw <- function() {
    par(mfrow=c(1L,3L),mar=c(4.1,3.3,2.7,.7),oma=c(2.7,.2,0,.1),family="sans",cex=.85)
    titles <- c("K = 4; normal","K = 5; normal","K = 5; bounded")
    for(i in seq_along(ids)) {
      z <- summary[summary$scenario_id==ids[i],,drop=FALSE]
      z <- z[order(z$contrast),,drop=FALSE]
      yy <- rev(seq_len(nrow(z)))
      plot(z$coverage,yy,type="n",xlim=c(.60,1),ylim=c(.5,nrow(z)+.5),yaxt="n",xaxt="n",
           xlab="Empirical coverage",ylab="",main=titles[i],bty="n")
      abline(v=seq(.6,1,.1),col="#E4E7EB",lwd=.6); abline(v=.95,col="#555555",lty=2,lwd=1)
      axis(1,at=seq(.6,1,.1),labels=sprintf("%.2f",seq(.6,1,.1)),cex.axis=.85,tck=-.02)
      axis(2,at=yy,labels=gsub("v"," vs ",z$contrast,fixed=TRUE),las=1,lwd=0,lwd.ticks=0,cex.axis=.78)
      color <- ifelse(z$contrast=="EvD" & i==2L,"#C45636","#286884")
      segments(z$mc_lower,yy,z$mc_upper,yy,col=color,lwd=1.5)
      points(z$coverage,yy,pch=19,col=color,cex=.9)
    }
    mtext("n = 1500; correctly specified fitted scores, misspecified linear outcomes; 500 datasets per panel.",
          side=1,outer=TRUE,line=.55,cex=.77)
    mtext("Bars: 95% Monte Carlo Wilson intervals for coverage; dashed line: nominal 0.95.",
          side=1,outer=TRUE,line=1.65,cex=.77)
  }
  pdf(file.path(output_dir,"critical_contrast_coverage.pdf"),width=8.2,height=4.1,useDingbats=FALSE); draw(); dev.off()
  png(file.path(output_dir,"critical_contrast_coverage.png"),width=2460,height=1230,res=300); draw(); dev.off()
  write.csv(summary,file.path(output_dir,"critical_contrast_coverage.csv"),row.names=FALSE)
  writeLines(c("Each interval is Monte Carlo uncertainty about an empirical coverage proportion, not a treatment-effect confidence interval.",
       "All three cells use 500 completed datasets from the explicitly supplied frozen publication CSV.",
       paste("Input:",normalizePath(input_csv,mustWork=TRUE))),file.path(output_dir,"critical_contrast_coverage_caption.txt"))
  invisible(summary)
}

reviewer_diagnostic_presentation <- function(input_dir,output_dir) {
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  perf <- read.csv(file.path(input_dir,"performance_by_contrast.csv"),stringsAsFactors=FALSE)
  cover <- read.csv(file.path(input_dir,"mean_coverage_mcse.csv"),stringsAsFactors=FALSE)
  selected <- c("matching_estimated_linear_pooled","matching_true_linear_pooled",
                "matching_estimated_true_pooled","matching_true_true_pooled",
                "matching_estimated_linear_within_fold","matching_true_linear_within_fold",
                "aipw_estimated_linear","outcome_regression_linear")
  labels <- c("Fitted GPS / linear","True GPS / linear","Fitted GPS / true outcome","True GPS / true outcome",
              "Fitted GPS / linear; within fold","True GPS / linear; within fold","AIPW; fitted GPS / linear","Outcome regression; linear")
  selected_cells <- c("r03_k5_n1500_normal","r04_k5_n6000_normal","r05_k5_n1500_bounded")
  critical <- perf[perf$cell%in%selected_cells & perf$contrast=="EvD" & perf$method%in%selected,,drop=FALSE]
  stopifnot(nrow(critical)==length(selected)*length(selected_cells))
  write.csv(critical,file.path(output_dir,"critical_EvD_diagnostics.csv"),row.names=FALSE)
  tex_escape <- function(s) gsub("_","\\\\_",s,fixed=TRUE)
  lines <- c("% Generated from explicitly supplied diagnostic summaries; no fits.",
    "\\begin{tabular}{llrrrr}","\\toprule",
    "Cell & Method & Bias & Emp. SD & Mult. SD / SD & Coverage \\\\","\\midrule")
  for(c in selected_cells) for(m in selected) {
    z <- critical[critical$cell==c & critical$method==m,,drop=FALSE]
    cn <- switch(c,r03_k5_n1500_normal="Normal, $n=1500$",r04_k5_n6000_normal="Normal, $n=6000$",r05_k5_n1500_bounded="Bounded, $n=1500$")
    interval <- startsWith(m,"matching_")
    lines <- c(lines,sprintf("%s & %s & %.3f & %.3f & %s & %s \\\\",cn,labels[match(m,selected)],z$signed_bias,z$empirical_sd,
      if(interval) sprintf("%.2f",z$multiplier_sd_over_empirical_sd) else "--",
      if(interval) sprintf("%.3f",z$coverage) else "--"))
  }
  lines <- c(lines,"\\bottomrule","\\end{tabular}")
  writeLines(lines,file.path(output_dir,"critical_EvD_table.tex"))
  graph_methods <- selected[1:6]; draw <- function() {
    layout(matrix(1:2,1L,2L),widths=c(1.2,1))
    par(mar=c(4.5,10,2.1,.8),oma=c(0,0,3,0),family="sans",cex=1,
        cex.axis=.9,cex.lab=.95,cex.main=1)
    axis_labels <- c("Estimated GPS\nLinear outcome","True GPS\nLinear outcome",
                     "Estimated GPS\nTrue outcome mean","True GPS\nTrue outcome mean",
                     "Estimated GPS\nLinear outcome (fold)","True GPS\nLinear outcome (fold)")
    z <- critical[critical$cell=="r03_k5_n1500_normal" & critical$method%in%graph_methods,,drop=FALSE]
    z <- z[match(graph_methods,z$method),,drop=FALSE]; yy <- rev(seq_len(nrow(z)))
    plot(z$bias_over_empirical_sd,yy,xlim=range(c(-2,0,z$bias_over_empirical_sd)),ylim=c(.5,6.5),type="n",yaxt="n",
      ylab="",xlab="Signed bias / empirical SD",main="Signed displacement",bty="n")
    abline(v=0,col="#999999",lty=2); segments(0,yy,z$bias_over_empirical_sd,yy,col="#286884",lwd=2)
    points(z$bias_over_empirical_sd,yy,pch=19,col="#286884")
    axis(2,at=yy,labels=axis_labels,las=1,lwd=0,lwd.ticks=0,cex.axis=.9)
    par(mar=c(4.5,1,2.1,1))
    plot(z$multiplier_sd_over_empirical_sd,yy,xlim=range(c(.5,1.5,z$multiplier_sd_over_empirical_sd)),ylim=c(.5,6.5),type="n",yaxt="n",
      ylab="",xlab="Mean exact conditional multiplier SD\n/ empirical SD",main="Conditional scale",bty="n")
    abline(v=1,col="#999999",lty=2); points(z$multiplier_sd_over_empirical_sd,yy,pch=19,col="#286884")
    mtext("E versus D: K = 5, n = 1500",side=3,outer=TRUE,line=1.5,cex=1.1,font=2)
    mtext("Normal covariates; 150 datasets; fold: within-evaluation-fold donors",
          side=3,outer=TRUE,line=.25,cex=.9)
  }
  pdf(file.path(output_dir,"oracle_displacement_scale.pdf"),width=7,height=4.8,pointsize=11,useDingbats=FALSE);draw();dev.off()
  png(file.path(output_dir,"oracle_displacement_scale.png"),width=1750,height=1200,res=250,pointsize=11);draw();dev.off()
  invisible(list(critical=critical,coverage=cover))
}

reviewer_insertable_tables <- function(input_dir,existing_mcse_csv,output_dir) {
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  p <- read.csv(file.path(input_dir,"performance_by_contrast.csv"),stringsAsFactors=FALSE)
  c <- read.csv(file.path(input_dir,"mean_coverage_mcse.csv"),stringsAsFactors=FALSE)
  old <- read.csv(existing_mcse_csv,stringsAsFactors=FALSE)
  signature <- readRDS(file.path(input_dir,"manifest.rds"))
  prefix <- c(paste0("% Producing diagnostic package: ",signature$package),
              paste0("% Run signature: ",signature$signature),
              "% Generated tables; coverage MCSE uses independent datasets.")
  sel <- c("matching_estimated_linear_pooled","matching_true_linear_pooled",
           "matching_estimated_true_pooled","matching_true_true_pooled","matching_estimated_linear_within_fold")
  lab <- c("Pooled: estimated / linear","Pooled: true / linear","Pooled: estimated / oracle",
           "Pooled: true / oracle","Within fold: estimated / linear")
  lines <- c(prefix,"\\begin{tabular}{lrrrrr}","\\toprule",
    "GPS / outcome; donors & Bias & Emp. SD & Mult. SD & Coverage & MCSE \\\\","\\midrule")
  for(cell in c("r03_k5_n1500_normal","r04_k5_n6000_normal")) {
    nn <- unique(p$n[p$cell==cell]); stopifnot(length(nn)==1L)
    lines <- c(lines,sprintf("\\multicolumn{6}{l}{$K=5$, $n=%d$, normal covariates; E versus D} \\\\",nn))
    for(i in seq_along(sel)) {
      z <- p[p$cell==cell & p$method==sel[i] & p$contrast=="EvD",,drop=FALSE]
      stopifnot(nrow(z)==1L,z$attempted==150L,z$successful==150L)
      lines <- c(lines,sprintf("%s & %.3f & %.3f & %.3f & %.3f & %.3f \\\\",lab[i],
        z$signed_bias,z$empirical_sd,z$mean_conditional_multiplier_sd,z$coverage,z$coverage_mcse))
    }
    if(cell=="r03_k5_n1500_normal") lines <- c(lines,"\\midrule")
  }
  writeLines(c(lines,"\\bottomrule","\\end{tabular}"),file.path(output_dir,"diagnostic_conditional_sd_table.tex"))
  cell_labels <- c(r01_k3_n1500_normal="$K=3$, $n=1500$, normal",r02_k4_n1500_normal="$K=4$, $n=1500$, normal",
    r03_k5_n1500_normal="$K=5$, $n=1500$, normal",r04_k5_n6000_normal="$K=5$, $n=6000$, normal",
    r05_k5_n1500_bounded="$K=5$, $n=1500$, bounded")
  lines <- c(prefix,"\\begin{tabular}{lrrrr}","\\toprule",
    "Cell & Mean coverage & MCSE & Mean abs. contrast bias & Mean contrast RMSE \\\\","\\midrule")
  for(cell in names(cell_labels)) {
    z <- c[c$cell==cell & c$method==sel[1L],,drop=FALSE]
    q <- p[p$cell==cell & p$method==sel[1L],,drop=FALSE]
    stopifnot(nrow(z)==1L,z$attempted_datasets==150L)
    lines <- c(lines,sprintf("%s & %.3f & %.4f & %.3f & %.3f \\\\",cell_labels[cell],z$mean_coverage,
      z$mean_coverage_mcse,mean(abs(q$signed_bias)),mean(q$rmse)))
  }
  writeLines(c(lines,"\\bottomrule","\\end{tabular}"),file.path(output_dir,"diagnostic_matched_cells_table.tex"))
  old_labels <- c("$K=4$, $n=500$, scores correct","$K=4$, $n=1500$, scores correct",
    "$K=5$, $n=500$, scores correct","$K=5$, $n=1500$, scores correct",
    "$K=4$, $n=500$, outcomes correct","$K=4$, $n=1500$, outcomes correct",
    "$K=5$, $n=500$, outcomes correct","$K=5$, $n=1500$, outcomes correct",
    "$K=5$, $n=500$, bounded","$K=5$, $n=1500$, bounded")
  old <- old[order(old$scenario_id),,drop=FALSE]
  stopifnot(nrow(old)==10L,all(old$attempted_datasets==500L),all(old$valid_datasets==500L))
  lines <- c("% Original 500-dataset higher-arm study; separate producing package 0.1.0.9000.",
    "\\begin{tabular}{lrr}","\\toprule","Original cell & Mean coverage & Dataset MCSE \\\\","\\midrule")
  for(i in seq_len(nrow(old))) lines <- c(lines,sprintf("%s & %.3f & %.4f \\\\",old_labels[i],old$mean_coverage[i],old$mean_coverage_mcse[i]))
  writeLines(c(lines,"\\bottomrule","\\end{tabular}"),file.path(output_dir,"original_mean_coverage_mcse_table.tex"))
  # Compact prose uses values retrieved from this producing run, never a fallback.
  get <- function(cell,m) p[p$cell==cell & p$method==m & p$contrast=="EvD",,drop=FALSE]
  a <- get("r03_k5_n1500_normal",sel[1]); b <- get("r04_k5_n6000_normal",sel[1])
  oracle <- get("r03_k5_n1500_normal",sel[3]); true <- get("r03_k5_n1500_normal",sel[2])
  block <- get("r04_k5_n6000_normal",sel[5])
  text <- c(prefix,
    "% Insertable discussion of this diagnostic study. Adjust heading/labels in the main source as needed.",
    "\\paragraph{Targeted statistical diagnostics.}",
    "A matched-prefix mechanism compares $K=3,4,5$ at $n=1500$, adds $K=5$ at $n=6000$, and includes a bounded-support $K=5$, $n=1500$ control. Each cell uses 150 independent datasets, five common folds and 999 common exponential perturbations. The comparison crosses true and estimated scores, true and fitted linear outcome predictions, and pooled and within-evaluation-fold donors. The latter restriction preserves global coordinate scaling and is an eligibility diagnostic, not the reference estimator or a construction certified by the companion theory. Changing $K$ also changes probability normalization, treatment allocation and donor availability, so the comparison does not isolate geometric dimension alone.",
    "For contrast contributions $g_i$, the exact conditional multiplier standard deviation is $\\{\\sum_i(g_i-\\bar g)^2\\}^{1/2}/n$. This quantity describes perturbations of the fitted contributions; agreement with empirical standard deviation in a selected cell does not establish a sampling-distribution approximation or general interval validity. The reported intervals remain experimental. Point-only AIPW and outcome-regression comparators use the same data and predictions and receive no interval-validity claim.",
    sprintf("For E versus D in the normal $K=5$, $n=1500$ cell, pooled matching with estimated scores and linear outcomes has signed bias %.3f and empirical standard deviation %.3f. Its mean exact conditional multiplier standard deviation is %.3f, yet coverage is %.3f (Monte Carlo SE %.3f). True scores do not remove the bias (%.3f), whereas exact outcome means reduce it to %.3f. The oracle-outcome substitution removes both misspecification and fitting error; it does not separate their contributions.",a$signed_bias,a$empirical_sd,a$mean_conditional_multiplier_sd,a$coverage,a$coverage_mcse,true$signed_bias,oracle$signed_bias),
    sprintf("At $n=6000$, absolute bias decreases to %.3f, but bias relative to empirical standard deviation increases in magnitude from %.3f to %.3f; coverage falls to %.3f. Within-fold donor eligibility yields coverage %.3f in that cell, alongside fewer eligible donors and longer matches. These two sample sizes neither establish inconsistency nor identify an asymptotic rate. No probability floor or coordinate cap is activated in the diagnostic study; the bounded-support positivity argument remains distinct from the pointwise positivity of normal-support cells.",abs(b$signed_bias),abs(a$bias_over_empirical_sd),abs(b$bias_over_empirical_sd),b$coverage,block$coverage),
    "Monte Carlo uncertainty for mean coverage is calculated from each dataset's mean of its contrast coverage indicators, using $\\mathrm{sd}(C_r)/\\sqrt{R}$; contrasts are not counted as independent replications. In the separate original 500-dataset higher-arm study, mean coverage 0.828 has Monte Carlo standard error 0.007657. All contrast-specific results, including unfavorable oracle and within-fold results, remain available.")
  writeLines(text,file.path(output_dir,"statistical_addendum.tex"))
  invisible(TRUE)
}
