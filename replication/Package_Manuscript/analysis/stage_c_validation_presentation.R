# Presentation only. Read completed validation CSVs; never fit or alter their inputs.
# The root presentation driver may source this file and call the function directly.
stage_c_validation_presentation <- function(input_root, output_root) {
  if (!identical(as.character(getRversion()), "4.4.2")) stop("Use R 4.4.2.")
  input_root <- normalizePath(input_root, mustWork = TRUE)
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  output_root <- normalizePath(output_root, mustWork = TRUE)
  if (identical(input_root, output_root)) stop("Presentation output must be separate from validation input.")
  inputs <- file.path(input_root, c("scenario_summary.csv", "performance_by_contrast.csv",
                                    "replication_diagnostics.csv"))
  before <- tools::md5sum(inputs)
  s <- read.csv(inputs[1L], stringsAsFactors = FALSE)
  p <- read.csv(inputs[2L], stringsAsFactors = FALSE)
  d <- read.csv(inputs[3L], stringsAsFactors = FALSE)
  bc <- subset(s, method == "bcgpsm_logit_lm")
  bc <- bc[order(bc$scenario_id), ]
  aipw <- subset(s, method == "paired_aipw_point")
  aipw <- aipw[match(bc$scenario_id, aipw$scenario_id), ]
  b <- subset(p, method == "bcgpsm_logit_lm")
  stopifnot(nrow(p) == 168L, nrow(bc) == 10L, nrow(b) == 84L,
            !anyDuplicated(bc$scenario_id), !anyNA(aipw$scenario_id),
            all(bc$n_attempted == 500L), all(bc$n_success == 500L),
            all(bc$n_failed == 0L), all(bc$warning_replications == 0L),
            all(bc$coverage_success_mean == bc$covered_per_attempt_mean),
            nrow(d) == 23000L)
  route <- ifelse(bc$gps_form == "linear", "GPS", "Outcome")
  support <- ifelse(bc$support == "bounded", "Uniform", "Normal")
  row_end <- " \\\\"
  table <- function(name, format, header, rows, caption, label) {
    writeLines(c("% Generated from completed validation CSVs; do not edit numerical rows.",
      "\\begin{table}[t!]", "\\centering", "\\footnotesize",
      "\\setlength{\\tabcolsep}{3.5pt}", paste0("\\begin{tabular}{", format, "}"),
      "\\toprule", paste0(header, row_end), "\\midrule", rows, "\\bottomrule",
      "\\end{tabular}", paste0("\\caption{\\label{", label, "}", caption, "}"),
      "\\end{table}"), file.path(output_root, name))
  }
  main_rows <- vapply(seq_len(nrow(bc)), function(i) paste0(sprintf(
    "%s & %d & %d & %s & %.3f & %.3f & %.3f [%.3f, %.3f]",
    route[i], bc$k[i], bc$n[i], support[i], bc$mean_absolute_bias[i], bc$pooled_rmse[i],
    bc$coverage_success_mean[i], bc$coverage_success_min[i], bc$coverage_success_max[i]), row_end), character(1))
  table("validation_targeted_table.tex", "lrrlrrl",
    "Correct model & $K$ & $n$ & Covariates & MAE bias & RMSE & Coverage mean [range]",
    main_rows,
    paste0("Targeted validation with exactly one correctly specified working nuisance model. ",
      "Each cell has 500 replications. Mean absolute bias and pooled RMSE summarize six contrasts ",
      "for $K=4$ or ten for $K=5$. Coverage is the contrast mean followed by the minimum and ",
      "maximum contrast-specific values; the bracketed range is not a Monte Carlo interval."),
    "tab:targeted-validation")
  paired_rows <- vapply(seq_len(nrow(bc)), function(i) paste0(sprintf(
    "%s & %d & %d & %s & %.3f / %.3f & %.3f / %.3f",
    route[i], bc$k[i], bc$n[i], support[i], bc$mean_absolute_bias[i], aipw$mean_absolute_bias[i],
    bc$pooled_rmse[i], aipw$pooled_rmse[i]), row_end), character(1))
  table("validation_paired_table.tex", "lrrlrr",
    "Correct model & $K$ & $n$ & Covariates & MAE bias & RMSE",
    paired_rows,
    paste0("Paired point-estimation performance, with entries giving ",
      "\\pkg{BC.GPSM} / AIPW. Both estimators use the same data and out-of-fold nuisances. ",
      "No AIPW intervals or coverage are evaluated."), "tab:targeted-aipw")
  diag_summary <- do.call(rbind, lapply(split(d, d$scenario_id), function(x) {
    # Global coordinate-cap counts are repeated across arms; count once per dataset.
    rep_rows <- x[!duplicated(x$replication), ]
    stopifnot(nrow(rep_rows) == 500L)
    data.frame(scenario_id = x$scenario_id[1L],
      minimum_arm_n = min(x$observed_arm_n),
      mean_min_true_p = mean(rep_rows$mean_minimum_true_probability),
      mean_min_fitted_p = mean(rep_rows$mean_minimum_fitted_probability),
      maximum_reuse = max(x$max_cross_arm_reuse), minimum_donor_ess = min(x$donor_ess),
      mean_p99_distance = mean(x$distance_p99),
      floor_events = sum(x$top_level_floor_count),
      cap_events = sum(rep_rows$top_level_cap_coordinate_count))
  }))
  diag_summary <- diag_summary[match(bc$scenario_id, diag_summary$scenario_id), ]
  stopifnot(!anyNA(diag_summary$scenario_id))
  write.csv(diag_summary, file.path(output_root, "validation_diagnostic_summary.csv"), row.names = FALSE)
  overlap_rows <- vapply(seq_len(nrow(bc)), function(i) paste0(sprintf(
    "%s & %d & %d & %s & %.3f / %.3f & %d & %.1f & %.2f",
    route[i], bc$k[i], bc$n[i], support[i], diag_summary$mean_min_true_p[i],
    diag_summary$mean_min_fitted_p[i], diag_summary$maximum_reuse[i],
    diag_summary$minimum_donor_ess[i], diag_summary$mean_p99_distance[i]), row_end), character(1))
  table("validation_overlap_table.tex", "lrrlrrrr",
    paste0("Correct & & & & Mean minimum $p$ & Maximum & Minimum & Mean 99th ", row_end,
      "\nmodel & $K$ & $n$ & Covariates & true / fitted & reuse & ESS & distance"),
    overlap_rows,
    paste0("Fitted-design summaries in the targeted validation. Reuse is the largest cross-arm ",
      "donor count; ESS is the smallest donor-weight effective sample size across arms and ",
      "replications. The final column averages the arm-specific 99th percentiles of cross-arm ",
      "match distance over arms and replications. Mean minimum probabilities average ",
      "the observation-level minimum across treatment arms. These summaries describe ",
      "overlap and donor concentration in the evaluated samples."), "tab:targeted-overlap")

  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required for the coverage figure.")
  labels <- paste0("K = ", bc$k, "; n = ", bc$n, "\n", route, " correct; ", tolower(support))
  b$cell <- factor(labels[match(b$scenario_id, bc$scenario_id)], levels = labels)
  b$route <- ifelse(b$support == "bounded", "Bounded control",
                    ifelse(b$gps_form == "linear", "GPS correct", "Outcome correct"))
  b$contrast <- factor(b$contrast, levels = rev(c("BvA", "CvA", "DvA", "EvA", "CvB", "DvB", "EvB", "DvC", "EvC", "EvD")))
  coverage <- ggplot2::ggplot(b, ggplot2::aes(x = coverage_success, y = contrast, colour = route)) +
    ggplot2::geom_vline(xintercept = 0.95, linetype = "dashed", colour = "#555555", linewidth = 0.35) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = coverage_success_wilson_lower, xmax = coverage_success_wilson_upper),
                         orientation = "y", width = 0.15, linewidth = 0.35) +
    ggplot2::geom_point(size = 1.5) +
    ggplot2::facet_wrap(~cell, ncol = 2, scales = "free_y") +
    ggplot2::scale_x_continuous(limits = c(0.60, 1), breaks = seq(0.60, 1, 0.10)) +
    ggplot2::scale_colour_manual(values = c("GPS correct" = "#A65312", "Outcome correct" = "#237F78", "Bounded control" = "#536AA8")) +
    ggplot2::labs(x = "Estimated pointwise coverage", y = NULL) +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(legend.position = "none",
      strip.background = ggplot2::element_rect(fill = "#F3F3F3", colour = "#C8C8C8"),
      strip.text = ggplot2::element_text(size = 8.5, lineheight = 1.05),
      panel.grid.minor = ggplot2::element_blank(), panel.grid.major.y = ggplot2::element_blank(),
      panel.spacing = grid::unit(0.65, "lines"))
  ggplot2::ggsave(file.path(output_root, "validation_coverage_mc.pdf"), coverage,
                 width = 7, height = 9.5, device = grDevices::pdf, useDingbats = FALSE)
  ggplot2::ggsave(file.path(output_root, "validation_coverage_mc.png"), coverage,
                 width = 7, height = 9.5, dpi = 180, bg = "white")
  stopifnot(identical(before, tools::md5sum(inputs)))
  write.csv(data.frame(input = names(before), md5 = unname(before)),
            file.path(output_root, "validation_presentation_inputs.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(output_root, "validation_presentation_session.txt"))
  # Check the literal numerical prose after retaining all fresh displays and values.
  # A mismatch blocks presentation completion, not the validity of the numerical run.
  claims <- list()
  claim <- function(name, actual, digits, stated) {
    displayed <- sprintf(paste0("%.", digits, "f"), actual)
    claims[[length(claims) + 1L]] <<- data.frame(claim = name, actual = actual,
      displayed_from_input = displayed, manuscript_value = stated,
      agrees_with_manuscript = displayed == stated)
  }
  cell <- function(id, method = "bcgpsm_logit_lm") {
    x <- s[s$scenario_id == id & s$method == method, ]
    stopifnot(nrow(x) == 1L)
    x
  }
  worst <- b[b$scenario_id == "b04_k5_n1500_gps_correct" & b$contrast == "EvD", ]
  stopifnot(nrow(worst) == 1L)
  correct_outcome <- bc[bc$outcome_form == "linear", ]
  claim("outcome_correct_min_mean_coverage", min(correct_outcome$coverage_success_mean), 3L, "0.944")
  claim("outcome_correct_max_mean_coverage", max(correct_outcome$coverage_success_mean), 3L, "0.952")
  claim("k5_normal_gps_correct_n500_mean_coverage", cell("b03_k5_n500_gps_correct")$coverage_success_mean, 3L, "0.893")
  claim("k5_normal_gps_correct_n1500_mean_coverage", cell("b04_k5_n1500_gps_correct")$coverage_success_mean, 3L, "0.828")
  claim("EvD_coverage", worst$coverage_success, 3L, "0.672")
  claim("minimum_coverage_over_all_targeted_contrasts", min(b$coverage_success), 3L, "0.672")
  claim("EvD_MCSE_main", worst$coverage_success_mcse, 3L, "0.021")
  claim("EvD_MCSE_support", worst$coverage_success_mcse, 6L, "0.020996")
  claim("EvD_Wilson_lower_main", worst$coverage_success_wilson_lower, 3L, "0.630")
  claim("EvD_Wilson_upper_main", worst$coverage_success_wilson_upper, 3L, "0.712")
  claim("EvD_Wilson_lower_support", worst$coverage_success_wilson_lower, 5L, "0.62967")
  claim("EvD_Wilson_upper_support", worst$coverage_success_wilson_upper, 5L, "0.71170")
  claim("EvD_bias_main", worst$bias, 3L, "-0.218")
  claim("EvD_bias_support", worst$bias, 5L, "-0.21755")
  claim("EvD_empirical_SD_main", worst$empirical_sd, 3L, "0.142")
  claim("EvD_empirical_SD_support", worst$empirical_sd, 5L, "0.14205")
  claim("EvD_interval_SE_empirical_SD_ratio", worst$interval_se_to_empirical_sd, 3L, "1.038")
  claim("bounded_n500_mean_coverage", cell("b09_k5_n500_bounded")$coverage_success_mean, 3L, "0.940")
  claim("bounded_n1500_mean_coverage_main", cell("b10_k5_n1500_bounded")$coverage_success_mean, 3L, "0.920")
  claim("bounded_n1500_mean_coverage_support", cell("b10_k5_n1500_bounded")$coverage_success_mean, 4L, "0.9202")
  claim("bounded_n1500_min_contrast_coverage", cell("b10_k5_n1500_bounded")$coverage_success_min, 3L, "0.864")
  L <- 0.8 * sqrt(3) * 1.35
  lower_bound <- exp(-L) / (1 + 4 * exp(L))
  claim("bounded_true_probability_lower_bound_main", lower_bound, 5L, "0.00571")
  claim("bounded_true_probability_lower_bound_support", lower_bound, 6L, "0.005711")
  claim("bounded_true_ALR_limit_main", L, 3L, "1.871")
  claim("bounded_true_ALR_limit_support", L, 4L, "1.8706")
  claim("AIPW_k5_normal_n1500_MAE_bias", cell("b04_k5_n1500_gps_correct", "paired_aipw_point")$mean_absolute_bias, 3L, "0.020")
  claim("matching_k5_normal_n1500_MAE_bias", cell("b04_k5_n1500_gps_correct")$mean_absolute_bias, 3L, "0.114")
  claim("AIPW_k5_normal_n500_RMSE", cell("b03_k5_n500_gps_correct", "paired_aipw_point")$pooled_rmse, 3L, "0.335")
  claim("matching_k5_normal_n500_RMSE", cell("b03_k5_n500_gps_correct")$pooled_rmse, 3L, "0.275")
  claim("nominal_coverage_MCSE", sqrt(0.95 * 0.05 / 500), 4L, "0.0097")
  claim("completed_datasets", sum(bc$n_attempted), 0L, "5000")
  claim("method_contrast_records", sum(p$n_attempted), 0L, "84000")
  claim("arm_diagnostic_records", nrow(d), 0L, "23000")
  claim("failed_datasets", sum(bc$n_failed), 0L, "0")
  claim("warned_datasets", sum(bc$warning_replications), 0L, "0")
  claim("top_level_probability_floor_events", sum(diag_summary$floor_events), 0L, "0")
  claim("top_level_coordinate_cap_events", sum(diag_summary$cap_events), 0L, "0")
  claims <- do.call(rbind, claims)
  write.csv(claims, file.path(output_root, "validation_targeted_claim_checks.csv"), row.names = FALSE)
  writeLines(c("scope=literal manuscript claims and their stated decimal precision",
    paste0("claims_checked=", nrow(claims)),
    paste0("claims_requiring_review=", sum(!claims$agrees_with_manuscript)),
    "Monte Carlo intervals quantify simulation uncertainty, not treatment-effect uncertainty.",
    "Empirical differences require editorial review; no numerical fit is invalidated by this presentation check."),
    file.path(output_root, "TARGETED_VALIDATION_CLAIM_CHECKS.txt"))
  if (any(!claims$agrees_with_manuscript)) {
    stop("Targeted manuscript claims differ from fresh values; review validation_targeted_claim_checks.csv. Numerical inputs and fresh presentation values are retained.")
  }
  message("Validation presentation written to ", output_root, "; input files unchanged.")
  invisible(diag_summary)
}

if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
  analysis_root <- dirname(normalizePath(script, mustWork = TRUE))
  args <- commandArgs(TRUE)
  arg <- function(key, default) {
    value <- grep(paste0("^--", key, "="), args, value = TRUE)
    if (length(value) > 1L) stop("Duplicate argument: ", key)
    if (length(value)) sub(paste0("^--", key, "="), "", value) else default
  }
  input_root <- arg("input-root", NULL)
  output_root <- arg("output-root", NULL)
  if (is.null(input_root) || is.null(output_root))
    stop("Supply --input-root and --output-root explicitly; the renderer does not choose historical inputs.")
  stage_c_validation_presentation(input_root, output_root)
}
