stage_b_beta <- function() rbind(
  c(0.50, -0.30, 0.20, 0.15, 0.00, 0.20),
  c(-0.35, 0.45, 0.15, -0.20, 0.20, 0.00),
  c(0.20, 0.15, -0.45, 0.30, -0.15, 0.10),
  c(-0.25, -0.20, 0.35, 0.15, 0.25, -0.10)
)

stage_b_softmax <- function(eta) {
  p <- exp(eta - apply(eta, 1L, max))
  p / rowSums(p)
}

stage_b_surfaces <- function(x, k, gps_form, outcome_form) {
  eta <- cbind(A = 0, 0.8 * x %*% t(stage_b_beta()[seq_len(k - 1L), , drop = FALSE]))
  if (gps_form == "nonlinear") {
    g <- 0.35 * (x[, 1L]^2 - 1) + 0.25 * sin(x[, 2L]) + 0.20 * x[, 1L] * x[, 3L]
    eta[, -1L] <- eta[, -1L, drop = FALSE] + outer(g, c(1, -1, 0.75, -0.75)[seq_len(k - 1L)])
  }
  base <- 1 + drop(x %*% c(0.60, -0.35, 0.25, 0.20, 0.20, -0.25))
  mu <- outer(base, rep(1, k)) + rep(0.5 * (seq_len(k) - 1L), each = nrow(x))
  if (outcome_form == "nonlinear") {
    h <- 0.60 * (x[, 1L]^2 - 1) + 0.40 * sin(x[, 2L]) +
      0.35 * x[, 1L] * x[, 3L] + 0.20 * (x[, 4L]^2 - 1)
    mu <- mu + outer(h, c(-0.5, 0.5, 1, -1, 1.5)[seq_len(k)])
  }
  colnames(eta) <- colnames(mu) <- LETTERS[seq_len(k)]
  list(probability = stage_b_softmax(eta), mean = mu, eta = eta)
}

stage_b_contrast <- function(k) {
  pairs <- utils::combn(seq_len(k), 2L)
  out <- matrix(0, ncol(pairs), k, dimnames = list(
    paste0(LETTERS[pairs[2L, ]], "v", LETTERS[pairs[1L, ]]), LETTERS[seq_len(k)]
  ))
  out[cbind(seq_len(nrow(out)), pairs[1L, ])] <- -1
  out[cbind(seq_len(nrow(out)), pairs[2L, ])] <- 1
  out
}

stage_b_simulate <- function(scenario, replication, phase) {
  seed <- as.integer(scenario$scenario_seed) + as.integer(replication) +
    if (phase == "pilot") 50000L else 0L
  set.seed(seed)
  n <- as.integer(scenario$n); k <- as.integer(scenario$k)
  x <- if (scenario$support == "normal") matrix(stats::rnorm(n * 6L), n, 6L) else
    matrix(stats::runif(n * 6L, -sqrt(3), sqrt(3)), n, 6L)
  colnames(x) <- paste0("x", seq_len(6L))
  s <- stage_b_surfaces(x, k, scenario$gps_form, scenario$outcome_form)
  u <- stats::runif(n)
  cumulative <- t(apply(s$probability, 1L, cumsum))
  tr <- 1L + rowSums(cumulative[, -k, drop = FALSE] < u)
  y <- s$mean[cbind(seq_len(n), tr)] + stats::rnorm(n)
  contrast <- stage_b_contrast(k)
  list(
    data = data.frame(treatment = factor(LETTERS[tr], levels = LETTERS[seq_len(k)]),
                      x, outcome = y, check.names = FALSE),
    truth = setNames(drop(contrast %*% (0.5 * (seq_len(k) - 1L))), rownames(contrast)),
    sample_truth = setNames(drop(contrast %*% colMeans(s$mean)), rownames(contrast)),
    probability = s$probability, eta = s$eta,
    seeds = list(data = seed, fit = seed + 100000000L, fold = seed + 110000000L,
                 gps = seed + 120000000L, outcome = seed + 130000000L)
  )
}

stage_b_load_package <- function(package_dir) {
  env <- new.env(parent = globalenv())
  for (p in sort(list.files(file.path(package_dir, "R"), "[.]R$", full.names = TRUE))) {
    sys.source(p, envir = env)
  }
  if (!exists("matching_design", envir = env, inherits = FALSE)) {
    stop("Stage B matching_design() accessor is not available yet.")
  }
  env
}

stage_b_hash <- function(object) {
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(object, path, version = 2)
  unname(tools::md5sum(path))
}

stage_b_sources <- function(project_root) {
  package_dir <- file.path(project_root, "BC-GPSM")
  sim_dir <- file.path(project_root, "Package_Manuscript", "analysis", "simulation")
  paths <- c(file.path(package_dir, "DESCRIPTION"),
             list.files(file.path(package_dir, "R"), "[.]R$", full.names = TRUE),
             list.files(sim_dir, "^stage_b_.*[.](R|csv)$", full.names = TRUE),
             file.path(sim_dir, "stage_b_20260908", "VALIDATION_PROTOCOL.md"))
  paths <- sort(paths)
  setNames(unname(tools::md5sum(paths)), substring(paths, nchar(project_root) + 2L))
}

stage_b_runtime <- function() {
  list(R = as.character(getRversion()), platform = R.version$platform,
       packages = vapply(c("nnet", "RANN"), function(p) as.character(utils::packageVersion(p)), character(1)))
}

stage_b_aipw <- function(design) {
  p <- design$probabilities
  a <- design$outcome_predictions
  y <- design$outcome
  tr <- design$treatment
  lev <- levels(tr)
  stopifnot(identical(dim(a), c(length(lev), length(y))),
            identical(dim(p), c(length(y), length(lev))),
            identical(rownames(a), lev), identical(colnames(p), lev),
            all(is.finite(a)), all(is.finite(p)), all(p > 0))
  psi <- a
  for (t in seq_along(lev)) {
    ids <- which(tr == lev[t])
    psi[t, ids] <- a[t, ids] + (y[ids] - a[t, ids]) / p[ids, t]
  }
  contrast <- stage_b_contrast(length(lev))
  setNames(drop(contrast %*% rowMeans(psi)), rownames(contrast))
}

stage_b_diagnostics <- function(design, sim, scenario, replication) {
  tr <- design$treatment; lev <- levels(tr); n <- length(tr)
  stopifnot(identical(as.integer(design$row_index), seq_len(n)),
            identical(as.character(tr), as.character(sim$data$treatment)))
  p <- design$probabilities; raw <- design$probabilities_raw
  # The raw probabilities are stage-entry values, potentially already clamped by a learner.
  floor <- design$clipping$probability_floor_applied
  cap <- design$clipping$coordinate_cap_applied
  stopifnot(identical(floor, raw < design$clipping$probability_floor),
            identical(cap, abs(design$loggps_raw) > design$clipping$log_cap))
  observed <- cbind(seq_len(n), as.integer(tr))
  out <- lapply(seq_along(lev), function(t) {
    donor <- which(tr == lev[t]); recipient <- which(tr != lev[t])
    w <- as.numeric(design$weights[t, donor])
    distance <- as.numeric(design$distances[[lev[t]]][recipient, , drop = FALSE])
    distance <- distance[is.finite(distance)]
    data.frame(
      scenario_id = scenario$scenario_id, replication = replication, arm = lev[t],
      observed_arm_n = length(donor),
      true_probability_min = min(sim$probability[, t]),
      true_probability_mean = mean(sim$probability[, t]),
      true_probability_below_005 = mean(sim$probability[, t] < 0.05),
      true_observed_probability_below_005 = mean(sim$probability[donor, t] < 0.05),
      fitted_probability_min = min(p[, t]), fitted_probability_below_005 = mean(p[, t] < 0.05),
      stage_entry_probability_min = min(raw[, t]), top_level_floor_count = sum(floor[, t]),
      top_level_cap_coordinate_count = sum(cap),
      mean_minimum_true_probability = mean(apply(sim$probability, 1L, min)),
      mean_minimum_fitted_probability = mean(apply(p, 1L, min)),
      observed_fitted_probability_min = min(p[observed]),
      max_cross_arm_reuse = max(design$reuse_counts[t, donor]),
      max_donor_weight = max(w), donor_ess = sum(w)^2 / sum(w^2),
      top_one_percent_weight_share = sum(sort(w, decreasing = TRUE)[seq_len(max(1L, ceiling(0.01 * length(w))))]) / sum(w),
      distance_mean = mean(distance), distance_median = stats::median(distance),
      distance_p99 = unname(stats::quantile(distance, 0.99)),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, out)
}

stage_b_result_rows <- function(sim, scenario, replication, method, estimate = NULL,
                                lower = NULL, upper = NULL, status = "success",
                                error = NA_character_, warnings = NA_character_, elapsed = NA_real_) {
  contrasts <- names(sim$truth); p <- length(contrasts)
  if (is.null(estimate)) estimate <- setNames(rep(NA_real_, p), contrasts)
  if (is.null(lower)) lower <- setNames(rep(NA_real_, p), contrasts)
  if (is.null(upper)) upper <- setNames(rep(NA_real_, p), contrasts)
  data.frame(
    scenario_id = scenario$scenario_id, replication = as.integer(replication),
    method = method, contrast = contrasts, truth = unname(sim$truth),
    sample_truth = unname(sim$sample_truth), estimate = unname(estimate[contrasts]),
    ci_lower = unname(lower[contrasts]), ci_upper = unname(upper[contrasts]),
    covered = unname(lower[contrasts] <= sim$truth & upper[contrasts] >= sim$truth),
    interval_width = unname(upper[contrasts] - lower[contrasts]),
    status = status, error = error, warnings = warnings, elapsed_seconds = elapsed,
    data_seed = sim$seeds$data, fold_seed = sim$seeds$fold,
    gps_seed = sim$seeds$gps, outcome_seed = sim$seeds$outcome,
    stringsAsFactors = FALSE
  )
}

stage_b_run_replication <- function(scenario, replication, phase, package_env,
                                   signature, nboot = 999L, folds = 5L) {
  sim <- stage_b_simulate(scenario, replication, phase)
  warning_messages <- character()
  start <- proc.time()[["elapsed"]]
  result <- tryCatch(withCallingHandlers({
    set.seed(sim$seeds$fit)
    fit <- package_env$dr_gpsm(
      data = sim$data, treatment = 1L, treatment_ref = "A", covariate = 2:7, outcome = 8L,
      gps_model = "logit", outcome_model = "lm", folds = folds,
      fold_seed = sim$seeds$fold, gps_seed = sim$seeds$gps, outcome_seed = sim$seeds$outcome,
      match_ratio = 1L, nboot = nboot, boot_weight = "exp", two_step_calibration = FALSE
    )
    if (!setequal(names(fit$estimate), names(sim$truth)) ||
        !all(is.finite(c(fit$estimate, fit$ci_lower, fit$ci_upper))) ||
        any(fit$ci_lower > fit$ci_upper)) stop("Invalid package contrasts or intervals.")
    design <- package_env$matching_design(fit)
    if (length(unique(design$fold_id)) != folds) stop("Unexpected retained fold count.")
    aipw <- stage_b_aipw(design)
    if (!all(is.finite(aipw))) stop("Nonfinite paired AIPW point estimate.")
    list(fit = fit, aipw = aipw,
         diagnostics = stage_b_diagnostics(design, sim, scenario, replication))
  }, warning = function(w) {
    warning_messages <<- c(warning_messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) e)
  elapsed <- proc.time()[["elapsed"]] - start
  warning_text <- if (length(warning_messages)) paste(unique(warning_messages), collapse = " | ") else NA_character_
  if (inherits(result, "error")) {
    rows <- do.call(rbind, lapply(c("bcgpsm_logit_lm", "paired_aipw_point"), function(method) {
      stage_b_result_rows(sim, scenario, replication, method, status = "error",
                          error = conditionMessage(result), warnings = warning_text, elapsed = elapsed)
    }))
    diagnostic <- NULL
  } else {
    rows <- rbind(
      stage_b_result_rows(sim, scenario, replication, "bcgpsm_logit_lm", result$fit$estimate,
                          result$fit$ci_lower, result$fit$ci_upper, warnings = warning_text, elapsed = elapsed),
      stage_b_result_rows(sim, scenario, replication, "paired_aipw_point", result$aipw,
                          warnings = warning_text, elapsed = elapsed)
    )
    diagnostic <- result$diagnostics
  }
  list(signature = signature, scenario_id = scenario$scenario_id, replication = replication,
       results = rows, diagnostics = diagnostic, elapsed_seconds = elapsed)
}

stage_b_atomic_save <- function(object, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = ".stage-b-", tmpdir = dirname(path))
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(object, tmp, version = 2)
  if (!file.rename(tmp, path)) stop("Cannot write checkpoint: ", path)
}

stage_b_wilson <- function(success, total) {
  if (total < 1L) return(c(NA_real_, NA_real_))
  z <- stats::qnorm(0.975); p <- success / total
  center <- (p + z^2 / (2 * total)) / (1 + z^2 / total)
  half <- z * sqrt(p * (1 - p) / total + z^2 / (4 * total^2)) / (1 + z^2 / total)
  c(max(0, center - half), min(1, center + half))
}

stage_b_summarize <- function(objects, manifest, run_dir) {
  all_rows <- do.call(rbind, lapply(objects, `[[`, "results"))
  keys <- all_rows[c("scenario_id", "replication", "method", "contrast")]
  if (anyDuplicated(keys)) stop("Duplicated result keys.")
  cells <- split(all_rows, interaction(all_rows$scenario_id, all_rows$method, all_rows$contrast, drop = TRUE))
  perf <- do.call(rbind, lapply(cells, function(x) {
    ok <- x$status == "success"
    good <- x[ok, , drop = FALSE]; count <- nrow(good); attempted <- nrow(x)
    n <- manifest$scenarios$n[match(x$scenario_id[1L], manifest$scenarios$scenario_id)]
    error <- good$estimate - good$truth
    sd <- if (count > 1L) stats::sd(good$estimate) else NA_real_
    ci <- x$method[1L] == "bcgpsm_logit_lm"
    covered <- if (ci) sum(good$covered) else NA_integer_
    coverage <- if (ci && count) covered / count else NA_real_
    overall <- if (ci && attempted) covered / attempted else NA_real_
    bounds <- if (ci) stage_b_wilson(covered, count) else c(NA_real_, NA_real_)
    all_bounds <- if (ci) stage_b_wilson(covered, attempted) else c(NA_real_, NA_real_)
    data.frame(
      scenario_id = x$scenario_id[1L], method = x$method[1L], contrast = x$contrast[1L],
      truth = x$truth[1L], n_attempted = attempted, n_success = count, n_failed = sum(!ok),
      warning_replications = sum(!is.na(x$warnings) & nzchar(x$warnings)),
      bias = if (count) mean(error) else NA_real_,
      sqrt_n_bias = if (count) sqrt(n) * mean(error) else NA_real_,
      bias_mcse = if (count > 1L) sd / sqrt(count) else NA_real_, empirical_sd = sd,
      rmse = if (count) sqrt(mean(error^2)) else NA_real_,
      mean_width = if (ci && count) mean(good$interval_width) else NA_real_,
      interval_se_to_empirical_sd = if (ci && count > 1L && sd > 0)
        mean(good$interval_width) / (2 * stats::qnorm(0.975) * sd) else NA_real_,
      coverage_success = coverage,
      coverage_success_mcse = if (ci && count) sqrt(coverage * (1 - coverage) / count) else NA_real_,
      coverage_success_wilson_lower = bounds[1L], coverage_success_wilson_upper = bounds[2L],
      covered_per_attempt = overall,
      covered_per_attempt_mcse = if (ci && attempted) sqrt(overall * (1 - overall) / attempted) else NA_real_,
      covered_per_attempt_wilson_lower = all_bounds[1L], covered_per_attempt_wilson_upper = all_bounds[2L],
      stringsAsFactors = FALSE
    )
  }))
  perf <- merge(perf, manifest$scenarios, by = "scenario_id", all.x = TRUE, sort = FALSE)
  perf <- perf[order(perf$scenario_id, perf$method, perf$contrast), ]
  scenario_summary <- do.call(rbind, lapply(
    split(perf, interaction(perf$scenario_id, perf$method, drop = TRUE)), function(x) {
      ci <- x$method[1L] == "bcgpsm_logit_lm"
      data.frame(
        scenario_id = x$scenario_id[1L], method = x$method[1L],
        k = x$k[1L], n = x$n[1L], gps_form = x$gps_form[1L],
        outcome_form = x$outcome_form[1L], support = x$support[1L],
        n_attempted = min(x$n_attempted), n_success = min(x$n_success), n_failed = max(x$n_failed),
        warning_replications = max(x$warning_replications),
        mean_absolute_bias = mean(abs(x$bias)), max_absolute_bias = max(abs(x$bias)),
        pooled_rmse = sqrt(mean(x$rmse^2)),
        coverage_success_mean = if (ci) mean(x$coverage_success) else NA_real_,
        coverage_success_min = if (ci) min(x$coverage_success) else NA_real_,
        coverage_success_max = if (ci) max(x$coverage_success) else NA_real_,
        covered_per_attempt_mean = if (ci) mean(x$covered_per_attempt) else NA_real_,
        mean_interval_se_to_empirical_sd = if (ci) mean(x$interval_se_to_empirical_sd) else NA_real_,
        mean_width = if (ci) mean(x$mean_width) else NA_real_, stringsAsFactors = FALSE
      )
    }
  ))
  scenario_summary <- scenario_summary[order(scenario_summary$scenario_id, scenario_summary$method), ]
  fit_rows <- all_rows[!duplicated(all_rows[c("scenario_id", "replication", "method")]), ]
  diag <- do.call(rbind, lapply(objects, `[[`, "diagnostics"))
  expected <- sum(2L * choose(manifest$scenarios$k, 2L) * manifest$reps)
  if (nrow(all_rows) != expected || any(perf$n_attempted != manifest$reps)) {
    stop("Attempted replication or contrast count is incomplete.")
  }
  utils::write.csv(all_rows, file.path(run_dir, "replication_results.csv"), row.names = FALSE, na = "")
  utils::write.csv(perf, file.path(run_dir, "performance_by_contrast.csv"), row.names = FALSE, na = "")
  utils::write.csv(scenario_summary, file.path(run_dir, "scenario_summary.csv"), row.names = FALSE, na = "")
  utils::write.csv(fit_rows, file.path(run_dir, "fit_status.csv"), row.names = FALSE, na = "")
  if (!is.null(diag)) utils::write.csv(diag, file.path(run_dir, "replication_diagnostics.csv"), row.names = FALSE)
  failed <- sum(fit_rows$status != "success")
  warnings <- sum(!is.na(fit_rows$warnings) & nzchar(fit_rows$warnings))
  validation <- c(
    paste0("phase=", manifest$phase), paste0("signature=", manifest$signature),
    paste0("expected_checkpoints=", nrow(manifest$scenarios) * manifest$reps),
    paste0("completed_checkpoints=", length(objects)), paste0("expected_result_rows=", expected),
    paste0("actual_result_rows=", nrow(all_rows)), "duplicate_result_rows=0",
    paste0("failed_package_fits=", sum(fit_rows$status != "success" & fit_rows$method == "bcgpsm_logit_lm")),
    paste0("failed_method_results=", failed), paste0("warned_method_results=", warnings),
    paste0("total_fit_seconds=", sum(vapply(objects, `[[`, numeric(1), "elapsed_seconds"))),
    "complete=TRUE", "interpretation=Empirical evidence only; completion is not a validity theorem."
  )
  writeLines(validation, file.path(run_dir, "validation.txt"))
  list(performance = perf, status = fit_rows, diagnostics = diag, validation = validation)
}
