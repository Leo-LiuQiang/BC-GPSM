# Full-study presentation only: no fitting and no historical-input fallback.
# The caller supplies every input root and labels any provisional historical use.
stage_c_legacy_validation_presentation <- function(main_input_root, km_input_root,
                                                  output_root,
                                                  provenance = c("fresh-installed", "historical-provisional")) {
  provenance <- match.arg(provenance)
  if (!identical(as.character(getRversion()), "4.4.2")) stop("Use R 4.4.2.")
  main_input_root <- normalizePath(main_input_root, mustWork = TRUE)
  km_input_root <- normalizePath(km_input_root, mustWork = TRUE)
  inputs <- c(file.path(main_input_root, "performance_by_contrast.csv"),
              file.path(km_input_root, c("km_robustness_summary.csv", "km_robustness_results.csv")))
  stopifnot(all(file.exists(inputs)))
  before <- tools::md5sum(inputs)
  p <- read.csv(inputs[1L], stringsAsFactors = FALSE)
  km <- read.csv(inputs[2L], stringsAsFactors = FALSE)
  kr <- read.csv(inputs[3L], stringsAsFactors = FALSE)
  key <- function(x, columns) do.call(paste, c(x[columns], sep = "::"))
  methods <- c("gam_gam", "logit_lm", "logit_none")
  stopifnot(nrow(p) == 198L, !anyDuplicated(key(p, c("scenario_id", "method_id", "contrast"))),
            length(unique(p$scenario_id)) == 22L, setequal(p$method_id, methods),
            setequal(p$contrast, c("BvA", "CvA", "CvB")),
            all(p$n_attempted == 1000L), all(p$n_success == 1000L), all(p$n_failed == 0L),
            all(p$warning_replications == 0L), all(is.finite(p$bias)),
            all(is.finite(p$rmse)), all(is.finite(p$coverage)), all(is.finite(p$mean_width)))
  stopifnot(nrow(km) == 24L, !anyDuplicated(key(km, c("k", "overlap", "method", "match_ratio"))),
            all(km$replications == 100L), all(km$successful_replications == 100L),
            all(km$failed_replications == 0L), setequal(km$k, c(4L, 5L)),
            setequal(km$match_ratio, c(1L, 2L, 4L)),
            setequal(km$method, c("Logit + linear", "GAM + GAM")),
            nrow(kr) == 19200L, !anyDuplicated(key(kr, c("k", "overlap", "method", "match_ratio", "replication", "contrast"))),
            all(kr$status == "ok"), all(is.na(kr$warnings) | kr$warnings == ""),
            length(unique(key(kr, c("k", "overlap", "method", "match_ratio", "replication")))) == 2400L)
  # Reaggregate the earlier K/M cells from attempted records before displaying them.
  km_check <- lapply(seq_len(nrow(km)), function(i) {
    cell <- km[i, ]
    rows <- kr[kr$k == cell$k & kr$overlap == cell$overlap & kr$method == cell$method &
                 kr$match_ratio == cell$match_ratio, ]
    by_contrast <- split(rows, rows$contrast)
    stopifnot(length(by_contrast) == choose(cell$k, 2L),
              all(vapply(by_contrast, nrow, integer(1)) == 100L),
              all(vapply(by_contrast, function(x) length(unique(x$replication)) == 100L, logical(1))))
    b <- vapply(by_contrast, function(x) mean(x$estimate - x$truth), numeric(1))
    cov <- vapply(by_contrast, function(x) mean(x$covered), numeric(1))
    actual <- c(mae_bias = mean(abs(b)), rmse = sqrt(mean((rows$estimate - rows$truth)^2)),
                coverage_mean = mean(cov), coverage_min = min(cov), coverage_max = max(cov),
                mean_width = mean(rows$interval_width))
    difference <- max(abs(actual - unlist(cell[names(actual)], use.names = FALSE)))
    stopifnot(is.finite(difference), difference < 1e-10)
    data.frame(k = cell$k, overlap = cell$overlap, method = cell$method,
               match_ratio = cell$match_ratio, maximum_reaggregation_difference = difference)
  })
  summarize <- function(x) c(mean_absolute_bias = mean(abs(x$bias)),
    pooled_rmse = sqrt(mean(x$rmse^2)), coverage = mean(x$coverage),
    minimum_coverage = min(x$coverage), maximum_coverage = max(x$coverage),
    mean_interval_width = mean(x$mean_width))
  groups <- split(p, key(p, c("scenario_id", "method_id")))
  scenario <- do.call(rbind, lapply(groups, function(x) {
    stopifnot(nrow(x) == 3L)
    data.frame(x[1L, c("scenario_id", "method_id", "n", "gps_form", "outcome_form", "overlap", "allocation", "heterogeneity")],
               as.list(summarize(x)), row.names = NULL)
  }))
  select <- function(method = "logit_lm", overlap, gps, outcome,
                     allocation = "balanced", heterogeneity = "constant") {
    row <- scenario[scenario$n == 1500L & scenario$method_id == method &
      scenario$overlap == overlap & scenario$gps_form == gps & scenario$outcome_form == outcome &
      scenario$allocation == allocation & scenario$heterogeneity == heterogeneity, ]
    if (nrow(row) != 1L) stop("The requested prespecified scenario is not unique.")
    row
  }
  core <- do.call(rbind, lapply(c("moderate", "poor"), function(overlap) {
    do.call(rbind, lapply(seq_len(4L), function(i) {
      select(overlap = overlap, gps = c("linear", "nonlinear", "linear", "nonlinear")[i],
             outcome = c("linear", "linear", "nonlinear", "nonlinear")[i])
    }))
  }))
  method_summary <- do.call(rbind, lapply(c(500L, 1500L), function(n) {
    do.call(rbind, lapply(methods, function(method) {
      x <- p[p$n == n & p$method_id == method, ]
      stopifnot(nrow(x) == 33L)
      data.frame(n = n, method_id = method, as.list(summarize(x)))
    }))
  }))
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  output_root <- normalizePath(output_root, mustWork = TRUE)
  stopifnot(!output_root %in% c(main_input_root, km_input_root))
  end <- " \\\\"
  table <- function(name, size, spacing, format, header, rows, caption, label) {
    writeLines(c(paste0("% Generated from explicit inputs; provenance=", provenance),
      "\\begin{table}[t!]", "\\centering", paste0("\\", size),
      paste0("\\setlength{\\tabcolsep}{", spacing, "pt}"),
      paste0("\\begin{tabular}{", format, "}"), "\\toprule", paste0(header, end),
      "\\midrule", rows, "\\bottomrule", "\\end{tabular}",
      paste0("\\caption{\\label{", label, "}", caption, "}"), "\\end{table}"),
      file.path(output_root, name))
  }
  title_case <- function(x) paste0(toupper(substring(x, 1L, 1L)), substring(x, 2L))
  rows <- vapply(seq_len(nrow(core)), function(i) {
    x <- core[i, ]
    paste0(sprintf("%s & %s & %s & %.3f & %.3f & %.3f [%.3f, %.3f] & %.3f",
      title_case(x$overlap), title_case(x$gps_form), title_case(x$outcome_form),
      x$mean_absolute_bias, x$pooled_rmse, x$coverage, x$minimum_coverage,
      x$maximum_coverage, x$mean_interval_width), end)
  }, character(1))
  table("validation_legacy_core_table.tex", "scriptsize", 3.2, "lllrrrr",
    "Overlap & GPS mechanism & Outcome mechanism & MAE bias & RMSE & Coverage mean [range] & Width",
    rows, paste0("Monte Carlo performance of logit GPS matching with linear augmentation at $n=1500$. ",
      "Coverage is averaged over three contrasts, followed by the minimum and maximum contrast-specific values."),
    "tab:full-route-validation")
  labels <- c(gam_gam = "GAM + GAM", logit_lm = "Logit + linear", logit_none = "Logit + intercept only")
  rows <- vapply(seq_len(nrow(method_summary)), function(i) {
    x <- method_summary[i, ]
    paste0(sprintf("%d & %s & %.3f & %.3f & %.3f & %.3f", x$n, labels[x$method_id],
      x$mean_absolute_bias, x$pooled_rmse, x$coverage, x$mean_interval_width), end)
  }, character(1))
  table("validation_legacy_method_table.tex", "small", 6, "rlrrrr",
    "$n$ & Specification & MAE bias & RMSE & Coverage & Width", rows,
    paste0("Monte Carlo performance averaged over all 11 scenarios and three contrasts at each sample size. ",
      "Stress and working-model scenarios receive equal weight."), "tab:full-method-validation")
  settings <- expand.grid(method = c("Logit + linear", "GAM + GAM"),
                          overlap = c("moderate", "poor"), k = c(4L, 5L), stringsAsFactors = FALSE)
  rows <- vapply(seq_len(nrow(settings)), function(i) {
    x <- settings[i, ]
    cells <- km[km$k == x$k & km$overlap == x$overlap & km$method == x$method, ]
    cells <- cells[match(c(1L, 2L, 4L), cells$match_ratio), ]
    stopifnot(nrow(cells) == 3L, !anyNA(cells$match_ratio))
    paste0(paste(c(x$k, title_case(x$overlap), x$method,
      sprintf("%.3f / %.3f", cells$coverage_mean, cells$mean_width)), collapse = " & "), end)
  }, character(1))
  table("validation_legacy_km_table.tex", "footnotesize", 4, "rllccc",
    "$K$ & Overlap & Specification & $M=1$ & $M=2$ & $M=4$", rows,
    paste0("Mean pointwise coverage / mean interval width in the 100-replication robustness study. ",
      "Each entry averages over six contrasts for $K=4$ or ten contrasts for $K=5$."), "tab:km-validation")

  # These checks expose every numerical prose summary beside its empirical value.
  # A changed empirical result is flagged for editorial review, not rejected as a bad run.
  claims <- list()
  claim <- function(name, actual, digits, stated, relation = "rounded-equality") {
    rendered <- sprintf(paste0("%.", digits, "f"), actual)
    agrees <- if (relation == "upper-bound") actual <= as.numeric(stated) else rendered == stated
    claims[[length(claims) + 1L]] <<- data.frame(claim = name, actual = actual,
      displayed_from_input = rendered, manuscript_value = stated, relation = relation,
      agrees_with_manuscript = agrees, provenance = provenance)
  }
  good <- core[core$gps_form == "linear" | core$outcome_form == "linear", ]
  claim("main_one_correct_max_MAE_bias", max(good$mean_absolute_bias), 3L, "0.009", "upper-bound")
  claim("main_one_correct_coverage_min", min(good$coverage), 3L, "0.946")
  claim("main_one_correct_coverage_max", max(good$coverage), 3L, "0.970")
  claim("main_one_correct_min_contrast_coverage", min(good$minimum_coverage), 3L, "0.941")
  claim("main_both_wrong_moderate_coverage", select(overlap = "moderate", gps = "nonlinear", outcome = "nonlinear")$coverage, 3L, "0.493")
  claim("main_both_wrong_poor_coverage", select(overlap = "poor", gps = "nonlinear", outcome = "nonlinear")$coverage, 3L, "0.369")
  special <- list(rare = list(overlap = "moderate", gps = "linear", outcome = "linear", allocation = "rare_c"),
                  heterogeneous = list(overlap = "moderate", gps = "linear", outcome = "linear", heterogeneity = "heterogeneous"),
                  stress = list(overlap = "poor", gps = "nonlinear", outcome = "nonlinear", allocation = "rare_c", heterogeneity = "heterogeneous"))
  expected_bias <- c(rare = "0.005", heterogeneous = "0.002", stress = "0.296")
  expected_cov <- c(rare = "0.950", heterogeneous = "0.948", stress = "0.356")
  for (name in names(special)) {
    x <- do.call(select, special[[name]])
    claim(paste0("main_", name, "_MAE_bias"), x$mean_absolute_bias, 3L, expected_bias[[name]])
    claim(paste0("main_", name, "_coverage"), x$coverage, 3L, expected_cov[[name]])
  }
  gam <- list(moderate = list(overlap = "moderate", gps = "nonlinear", outcome = "nonlinear"),
              poor = list(overlap = "poor", gps = "nonlinear", outcome = "nonlinear"), stress = special$stress)
  for (name in names(gam)) {
    x <- do.call(select, c(list(method = "gam_gam"), gam[[name]]))
    claim(paste0("gam_", name, "_MAE_bias"), x$mean_absolute_bias, 3L, c(moderate = "0.036", poor = "0.054", stress = "0.057")[[name]])
    claim(paste0("gam_", name, "_coverage"), x$coverage, 3L, c(moderate = "0.924", poor = "0.890", stress = "0.873")[[name]])
  }
  claim("km_min_MAE_bias", min(km$mae_bias), 3L, "0.002")
  claim("km_max_MAE_bias", max(km$mae_bias), 3L, "0.015")
  claim("km_min_mean_coverage", min(km$coverage_mean), 3L, "0.922")
  claim("km_max_mean_coverage", max(km$coverage_mean), 3L, "0.952")
  claim("km_min_contrast_coverage", min(km$coverage_min), 2L, "0.87")
  claim("main_nominal_coverage_MCSE", sqrt(0.95 * 0.05 / 1000), 4L, "0.0069")
  claim("km_nominal_coverage_MCSE", sqrt(0.95 * 0.05 / 100), 3L, "0.022")
  claims <- do.call(rbind, claims)
  write.csv(claims, file.path(output_root, "legacy_validation_claim_checks.csv"), row.names = FALSE)
  write.csv(core, file.path(output_root, "legacy_validation_core_summary.csv"), row.names = FALSE)
  write.csv(method_summary, file.path(output_root, "legacy_validation_method_summary.csv"), row.names = FALSE)
  write.csv(do.call(rbind, km_check), file.path(output_root, "legacy_validation_km_reaggregation.csv"), row.names = FALSE)
  writeLines(c(paste0("provenance=", provenance), "full_only=TRUE", "main_scenarios=22",
    "main_replications_per_scenario=1000", "main_datasets=22000", "main_method_contrast_groups=198",
    "km_design_cells=24", "km_replications_per_cell=100", "km_fits=2400", "km_contrast_records=19200",
    "failures=0", "warnings=0", paste0("prose_claims_checked=", nrow(claims)),
    paste0("prose_claims_requiring_review=", sum(!claims$agrees_with_manuscript)),
    "Empirical differences are flagged for author review; completion is not inferential validity."),
    file.path(output_root, "LEGACY_VALIDATION_CHECKS.txt"))
  stopifnot(identical(before, tools::md5sum(inputs)))
  write.csv(data.frame(input = names(before), md5 = unname(before), provenance = provenance),
            file.path(output_root, "legacy_validation_presentation_inputs.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(output_root, "legacy_validation_presentation_session.txt"))
  if (any(!claims$agrees_with_manuscript)) {
    stop("Legacy manuscript claims differ from fresh values; review legacy_validation_claim_checks.csv. Numerical inputs and fresh presentation values are retained.")
  }
  invisible(claims)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  arg <- function(key, default = NULL) {
    values <- args[startsWith(args, paste0(key, "="))]
    if (length(values) != 1L && is.null(default)) stop("Supply one explicit ", key, " argument.")
    if (length(values)) substring(tail(values, 1L), nchar(key) + 2L) else default
  }
  stage_c_legacy_validation_presentation(arg("main_input_root"), arg("km_input_root"),
    arg("output_root"), arg("provenance", "fresh-installed"))
}
