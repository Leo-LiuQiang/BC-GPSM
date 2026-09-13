atomic_write_csv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(pattern = paste0(".", basename(path), "-"), tmpdir = dirname(path))
  on.exit(unlink(temporary), add = TRUE)
  utils::write.csv(x, temporary, row.names = FALSE, na = "")
  if (file.exists(path) && unlink(path) != 0L) {
    stop("Could not replace ", path, ".", call. = FALSE)
  }
  if (!file.rename(temporary, path)) {
    stop("Could not atomically move the table to ", path, ".", call. = FALSE)
  }
  invisible(path)
}

collapse_messages <- function(x) {
  x <- unique(x[!is.na(x) & nzchar(x)])
  if (length(x)) paste(x, collapse = " | ") else NA_character_
}

summarize_performance <- function(results, manifest) {
  combinations <- expand.grid(
    scenario_id = manifest$scenarios$scenario_id,
    method_id = manifest$methods$method_id,
    contrast = names(simulation_truth()),
    stringsAsFactors = FALSE
  )
  rows <- lapply(seq_len(nrow(combinations)), function(i) {
    key <- combinations[i, , drop = FALSE]
    x <- results[
      results$scenario_id == key$scenario_id &
        results$method_id == key$method_id &
        results$contrast == key$contrast,
      , drop = FALSE
    ]
    success <- x$status == "success"
    good <- x[success, , drop = FALSE]
    truth <- simulation_truth()[[key$contrast]]
    error <- good$estimate - truth
    empirical_sd <- if (nrow(good) > 1L) stats::sd(good$estimate) else NA_real_
    interval_se <- good$interval_width / (2 * stats::qnorm(0.975))
    mean_interval_se <- if (nrow(good)) mean(interval_se) else NA_real_
    coverage <- if (nrow(good)) mean(good$covered) else NA_real_
    data.frame(
      scenario_id = key$scenario_id,
      method_id = key$method_id,
      contrast = key$contrast,
      truth = truth,
      n_requested = manifest$reps,
      n_attempted = nrow(x),
      n_success = nrow(good),
      n_failed = sum(!success),
      failure_rate = if (nrow(x)) mean(!success) else NA_real_,
      mean_estimate = if (nrow(good)) mean(good$estimate) else NA_real_,
      bias = if (nrow(good)) mean(error) else NA_real_,
      empirical_sd = empirical_sd,
      rmse = if (nrow(good)) sqrt(mean(error^2)) else NA_real_,
      mean_interval_se = mean_interval_se,
      se_ratio = if (is.finite(empirical_sd) && empirical_sd > 0) {
        mean_interval_se / empirical_sd
      } else {
        NA_real_
      },
      coverage = coverage,
      mean_width = if (nrow(good)) mean(good$interval_width) else NA_real_,
      median_width = if (nrow(good)) stats::median(good$interval_width) else NA_real_,
      mcse_bias = if (nrow(good) > 1L) empirical_sd / sqrt(nrow(good)) else NA_real_,
      mcse_coverage = if (nrow(good) && is.finite(coverage)) {
        sqrt(coverage * (1 - coverage) / nrow(good))
      } else {
        NA_real_
      },
      mean_elapsed_seconds = if (nrow(x)) mean(x$elapsed_seconds) else NA_real_,
      warning_replications = length(unique(x$replication[!is.na(x$warnings)])),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out <- merge(out, manifest$scenarios, by = "scenario_id", all.x = TRUE, sort = FALSE)
  out <- merge(
    out,
    manifest$methods[, c("method_id", "label", "gps_model", "outcome_model")],
    by = "method_id", all.x = TRUE, sort = FALSE
  )
  out[order(match(out$scenario_id, manifest$scenarios$scenario_id),
            match(out$method_id, manifest$methods$method_id),
            match(out$contrast, names(simulation_truth()))), , drop = FALSE]
}

summarize_failures <- function(results, manifest) {
  per_fit <- results[!duplicated(results[, c("scenario_id", "replication", "method_id")]), ]
  combinations <- expand.grid(
    scenario_id = manifest$scenarios$scenario_id,
    method_id = manifest$methods$method_id,
    stringsAsFactors = FALSE
  )
  rows <- lapply(seq_len(nrow(combinations)), function(i) {
    key <- combinations[i, , drop = FALSE]
    x <- per_fit[
      per_fit$scenario_id == key$scenario_id & per_fit$method_id == key$method_id,
      , drop = FALSE
    ]
    data.frame(
      scenario_id = key$scenario_id,
      method_id = key$method_id,
      attempted = nrow(x),
      successful = sum(x$status == "success"),
      failed = sum(x$status != "success"),
      failure_rate = if (nrow(x)) mean(x$status != "success") else NA_real_,
      warning_replications = sum(!is.na(x$warnings)),
      errors = collapse_messages(x$error),
      warnings = collapse_messages(x$warnings),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

summarize_diagnostics <- function(objects, manifest) {
  diagnostics <- do.call(rbind, lapply(objects, function(object) {
    data.frame(
      scenario_id = object$scenario_id,
      replication = object$replication,
      as.data.frame(object$diagnostics, stringsAsFactors = FALSE),
      check.names = FALSE
    )
  }))
  rows <- lapply(manifest$scenarios$scenario_id, function(id) {
    x <- diagnostics[diagnostics$scenario_id == id, , drop = FALSE]
    data.frame(
      scenario_id = id,
      replications = nrow(x),
      arm_A_min = min(x$arm_A),
      arm_B_min = min(x$arm_B),
      arm_C_min = min(x$arm_C),
      minimum_arm_size = min(x$min_arm),
      median_min_arm_size = stats::median(x$min_arm),
      mean_min_propensity = mean(x$mean_min_propensity),
      mean_observed_propensity_below_0_05 = mean(x$observed_propensity_below_0_05),
      mean_all_propensities_below_0_05 = mean(x$all_propensities_below_0_05),
      mean_normalized_entropy = mean(x$mean_normalized_entropy),
      stringsAsFactors = FALSE
    )
  })
  list(replication = diagnostics, scenario = do.call(rbind, rows))
}

full_design_complete <- function(manifest) {
  scenarios <- manifest$scenarios
  methods <- manifest$methods
  core_expected <- expand.grid(
    n = c(500L, 1500L),
    gps_form = c("linear", "nonlinear"),
    outcome_form = c("linear", "nonlinear"),
    overlap = c("moderate", "poor"),
    allocation = "balanced",
    heterogeneity = "constant",
    stringsAsFactors = FALSE
  )
  stress_expected <- do.call(rbind, lapply(c(500L, 1500L), function(n) {
    data.frame(
      n = n,
      gps_form = c("linear", "linear", "nonlinear"),
      outcome_form = c("linear", "linear", "nonlinear"),
      overlap = c("moderate", "moderate", "poor"),
      allocation = c("rare_c", "balanced", "rare_c"),
      heterogeneity = c("constant", "heterogeneous", "heterogeneous"),
      stringsAsFactors = FALSE
    )
  }))
  expected <- rbind(core_expected, stress_expected)
  design_columns <- names(expected)
  design_key <- function(x) do.call(paste, c(x[design_columns], sep = "::"))
  nrow(scenarios) == nrow(expected) &&
    !anyDuplicated(design_key(scenarios)) &&
    setequal(design_key(scenarios), design_key(expected)) &&
    all(c("logit_none", "logit_lm", "gam_gam") %in% methods$method_id)
}

summarize_run <- function(run_dir, strict = TRUE, failure_threshold = NULL) {
  run_dir <- normalizePath(run_dir, mustWork = TRUE)
  manifest_path <- file.path(run_dir, "manifest.rds")
  if (!file.exists(manifest_path)) stop("No run manifest found in ", run_dir, ".", call. = FALSE)
  manifest <- readRDS(manifest_path)
  if (is.null(failure_threshold)) {
    failure_threshold <- manifest$failure_threshold %||% 0.05
  }
  expected <- unlist(lapply(manifest$scenarios$scenario_id, function(id) {
    vapply(seq_len(manifest$reps), function(replication) {
      checkpoint_path(run_dir, id, replication)
    }, character(1))
  }), use.names = FALSE)
  missing <- expected[!file.exists(expected)]
  paths <- expected[file.exists(expected)]
  objects <- lapply(paths, function(path) {
    tryCatch(
      readRDS(path),
      error = function(e) structure(
        list(message = conditionMessage(e)), class = "checkpoint_read_error"
      )
    )
  })
  validation_errors <- vapply(objects, function(object) {
    if (inherits(object, "checkpoint_read_error")) {
      return(paste0("unreadable checkpoint: ", object$message))
    }
    validate_replication_object(object, manifest)
  }, character(1))
  invalid <- paths[!is.na(validation_errors)]
  if (length(invalid)) {
    details <- paste(basename(invalid), validation_errors[!is.na(validation_errors)], sep = ": ")
    stop("Invalid replication checkpoints: ", paste(details, collapse = "; "), ".", call. = FALSE)
  }
  if (!length(objects)) stop("No completed replication checkpoints were found.", call. = FALSE)

  results <- do.call(rbind, lapply(objects, `[[`, "results"))
  row_key <- paste(results$scenario_id, results$replication, results$method_id,
                   results$contrast, sep = "::")
  duplicate_rows <- sum(duplicated(row_key))
  performance <- summarize_performance(results, manifest)
  failures <- summarize_failures(results, manifest)
  diagnostics <- summarize_diagnostics(objects, manifest)

  table_dir <- file.path(run_dir, "tables")
  atomic_write_csv(results, file.path(table_dir, "replication_results.csv"))
  atomic_write_csv(performance, file.path(table_dir, "performance_by_contrast.csv"))
  atomic_write_csv(failures, file.path(table_dir, "failure_summary.csv"))
  atomic_write_csv(diagnostics$replication, file.path(table_dir, "replication_diagnostics.csv"))
  atomic_write_csv(diagnostics$scenario, file.path(table_dir, "scenario_diagnostics.csv"))

  max_failure <- if (nrow(failures)) max(failures$failure_rate, na.rm = TRUE) else NA_real_
  nominal_coverage_mcse <- sqrt(0.95 * 0.05 / manifest$reps)
  complete <- !length(missing)
  structurally_valid <- duplicate_rows == 0L && !length(invalid)
  acceptable_failures <- is.finite(max_failure) && max_failure <= failure_threshold
  warning_free <- !any(failures$warning_replications > 0L)
  clean_package_source <- identical(manifest$package$git_dirty, FALSE) &&
    !is.na(manifest$package$git_commit)
  full_design <- full_design_complete(manifest)
  full_precision <- manifest$reps >= 1000L && manifest$nboot >= 999L &&
    manifest$folds >= 5L
  publication_ready <- manifest$phase == "full" && full_design && full_precision &&
    complete && structurally_valid && acceptable_failures && warning_free &&
    clean_package_source
  validation <- c(
    paste0("run_id=", manifest$run_id),
    paste0("phase=", manifest$phase),
    paste0("expected_checkpoints=", length(expected)),
    paste0("completed_checkpoints=", length(paths)),
    paste0("missing_checkpoints=", length(missing)),
    paste0("invalid_checkpoints=", length(invalid)),
    paste0("duplicate_result_rows=", duplicate_rows),
    paste0("maximum_method_scenario_failure_rate=", format(max_failure, digits = 8)),
    paste0("failure_rate_threshold=", format(failure_threshold, digits = 8)),
    paste0("nominal_coverage_mcse_at_0.95=", format(nominal_coverage_mcse, digits = 8)),
    paste0("structurally_valid=", structurally_valid),
    paste0("complete=", complete),
    paste0("acceptable_failures=", acceptable_failures),
    paste0("warning_free=", warning_free),
    paste0("clean_package_source=", clean_package_source),
    paste0("full_design_complete=", full_design),
    paste0("full_precision_settings=", full_precision),
    paste0("publication_ready=", publication_ready),
    if (manifest$phase == "pilot") {
      "interpretation=Pilot metrics validate execution only and must not be reported as Monte Carlo evidence."
    } else {
      "interpretation=Full-run metrics require scientific review before manuscript integration."
    }
  )
  writeLines(validation, file.path(run_dir, "run_validation.txt"))
  if (isTRUE(strict) &&
      (!complete || !structurally_valid || !acceptable_failures || !warning_free)) {
    stop("Run validation failed; inspect ", file.path(run_dir, "run_validation.txt"), ".", call. = FALSE)
  }
  invisible(list(
    manifest = manifest,
    performance = performance,
    failures = failures,
    diagnostics = diagnostics,
    validation = validation
  ))
}
