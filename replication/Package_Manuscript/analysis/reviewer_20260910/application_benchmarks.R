# Modest operational timings. Each cell MUST run in a fresh R process.
# Source application_diagnostics.R first. Timing probes do not use randomness.
rr_benchmark_cells <- function() expand.grid(n = c(6000L, 12000L), nboot = c(500L, 4000L),
  data_seed = c(2026091011L, 2026091012L), KEEP.OUT.ATTRS = FALSE)
rr_benchmark_data <- function(n, seed) {
  set.seed(seed)
  dat <- data.frame(treatment = factor(sample(rep(c("A", "B", "C"), length.out = n)), levels = c("A", "B", "C")),
    outcome = 0, age = rnorm(n, 40, 10), weight = rnorm(n, 75, 15),
    baseline = rnorm(n), baseline2 = rnorm(n), binary1 = rbinom(n, 1, .4),
    binary2 = rbinom(n, 1, .2), stratum = sample(1:3, n, TRUE), duration = rexp(n))
  dat$outcome <- c(0, .5, 1)[as.integer(dat$treatment)] + .1 * (dat$age - 40) +
    .7 * dat$baseline + .3 * dat$binary1 + .2 * dat$stratum + rnorm(n)
  dat
}
rr_time_trace <- function(name, where, key) {
  enter <- substitute(.rr_started <- proc.time()[["elapsed"]])
  leave <- substitute({
    .rr_e <- get(".rr_component_timing", envir = .GlobalEnv)
    .rr_e$times[KEY] <- .rr_e$times[KEY] + proc.time()[["elapsed"]] - .rr_started
    .rr_e$calls[KEY] <- .rr_e$calls[KEY] + 1L
  }, list(KEY = key))
  trace(name, tracer = enter, exit = leave, where = where, print = FALSE)
}
rr_multiplier_replay <- function(fit) {
  d <- BC.GPSM::matching_design(fit); b <- d$bootstrap
  had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  if (had_seed) oldseed <- get(".Random.seed", .GlobalEnv)
  on.exit(if(had_seed) assign(".Random.seed", oldseed, .GlobalEnv) else rm(".Random.seed", envir = .GlobalEnv))
  assign(".Random.seed", b$rng_state, .GlobalEnv)
  started <- rr_elapsed(); n <- ncol(d$tau); tau_t <- t(d$tau)
  delta <- matrix(NA_real_, b$nboot, nrow(d$tau))
  for (i in seq_len(b$nboot)) {
    W <- if(b$boot_weight == "exp") stats::rexp(n) else as.numeric(stats::rmultinom(1, n, rep(1/n, n)))
    delta[i, ] <- drop(crossprod(W - mean(W), tau_t))/n
  }
  low <- rowMeans(d$tau) - apply(delta, 2L, stats::quantile, .975, names = FALSE)
  high <- rowMeans(d$tau) - apply(delta, 2L, stats::quantile, .025, names = FALSE)
  elapsed <- rr_elapsed() - started
  discrepancy <- max(abs(c(low - fit$ci_lower, high - fit$ci_upper)))
  stopifnot(is.finite(discrepancy), discrepancy < 1e-12)
  list(elapsed_seconds = elapsed, max_CI_discrepancy = discrepancy)
}
rr_application_benchmark_cell <- function(output_root, n, nboot, data_seed) {
  stopifnot(getRversion() == "4.4.2", n >= 30L, nboot >= 20L)
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  dat <- rr_benchmark_data(n, data_seed)
  data_hash <- digest::digest(dat, algo = "sha256")
  settings <- list(n = n, nboot = nboot, data_seed = data_seed, data_hash = data_hash,
    folds = 5L, fold_seed = 2026091021L, gps_seed = 2026091022L, outcome_seed = 2026091023L,
    gps_model = "logit", outcome_model = "lm", match_ratio = 1L, boot_weight = "exp", two_step_calibration = FALSE)
  ns <- asNamespace("BC.GPSM")
  installed_functions <- c("dr_gpsm", "gps_matching", "pmatch_fit_ps_fold", "matching_diagnostics")
  writeLines(unlist(lapply(installed_functions, function(nm) c(paste0("# ", nm), deparse(get(nm, ns)), ""))),
     file.path(output_root, "installed_functions.R.txt"))
  e <- new.env(parent = emptyenv()); keys <- c("score_helper", "outcome_lm_fit", "outcome_lm_predict", "matching")
  e$times <- setNames(numeric(length(keys)), keys); e$calls <- setNames(integer(length(keys)), keys)
  assign(".rr_component_timing", e, .GlobalEnv)
  tracing <- list(c("pmatch_fit_ps_fold", "BC.GPSM", "score_helper"), c("lm", "stats", "outcome_lm_fit"),
    c("predict.lm", "stats", "outcome_lm_predict"), c("gps_matching", "BC.GPSM", "matching"))
  for (z in tracing) rr_time_trace(z[1L], asNamespace(z[2L]), z[3L])
  on.exit({for(z in tracing) untrace(z[1L], where = asNamespace(z[2L])); rm(".rr_component_timing", envir = .GlobalEnv)}, add = TRUE)
  call <- c(list(data = dat, treatment = 1L, treatment_ref = "A", covariate = 3:ncol(dat), outcome = 2L),
    settings[setdiff(names(settings), c("n", "data_seed", "data_hash"))])
  # Both the pinned historical and new explicitly experimental interfaces work.
  if ("inference" %in% names(formals(BC.GPSM::dr_gpsm))) {
    call$inference <- "experimental_multiplier"; call$bootstrap_seed <- 2026091024L
  }
  settings$bootstrap_seed <- call$bootstrap_seed
  settings$inference <- if (is.null(call$inference)) "legacy always-on; validity unresolved" else call$inference
  settings$package_version <- as.character(packageVersion("BC.GPSM"))
  warnings <- character()
  invisible(gc()); baseline_mb <- sum(gc(reset = TRUE)[, 2L]); began <- rr_elapsed()
  fit <- withCallingHandlers(do.call(BC.GPSM::dr_gpsm, call), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")})
  total <- rr_elapsed() - began; gc_result <- gc(); peak_mb <- sum(gc_result[, match("max used", colnames(gc_result)) + 1L])
  component <- data.frame(component = keys, elapsed_seconds = unname(e$times), calls = unname(e$calls))
  # Diagnostic extraction is timed after the fit, separately from fitting.
  started <- rr_elapsed(); diagnostics <- BC.GPSM::matching_diagnostics(fit); diagnostic_elapsed <- rr_elapsed() - started
  replay <- rr_multiplier_replay(fit)
  saveRDS(fit, file.path(output_root, "fit.rds")); saveRDS(diagnostics, file.path(output_root, "diagnostics.rds"))
  summary <- data.frame(n = n, nboot = nboot, data_seed = data_seed, package_version = settings$package_version,
    full_elapsed_seconds = total, score_helper_seconds = e$times["score_helper"],
    outcome_lm_fit_seconds = e$times["outcome_lm_fit"], outcome_lm_predict_seconds = e$times["outcome_lm_predict"],
    matching_seconds = e$times["matching"], multiplier_replay_seconds = replay$elapsed_seconds,
    diagnostic_seconds = diagnostic_elapsed, CI_replay_max_error = replay$max_CI_discrepancy,
    fit_object_bytes = as.numeric(object.size(fit)), fit_RDS_bytes = file.info(file.path(output_root, "fit.rds"))$size,
    baseline_R_heap_MB = baseline_mb, fit_peak_R_heap_MB = peak_mb)
  rr_csv(summary, file.path(output_root, "summary.csv")); rr_csv(component, file.path(output_root, "components.csv"))
  jsonlite::write_json(settings, file.path(output_root, "SETTINGS.json"), auto_unbox = TRUE, pretty = TRUE)
  writeLines(unique(warnings), file.path(output_root, "WARNINGS.txt")); writeLines(capture.output(sessionInfo()), file.path(output_root, "SESSION.txt"))
  rr_source_manifest(file.path(find.package("BC.GPSM"), "DESCRIPTION"), file.path(output_root, "package_manifest.csv"))
  invisible(summary)
}
rr_application_benchmarks <- function(output_root, cells = rr_benchmark_cells(), library_dir, runner_path) {
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  # Each system2 call waits for completion: no overlapping timed cells.
  runner_path <- normalizePath(runner_path); library_dir <- normalizePath(library_dir)
  for(i in seq_len(nrow(cells))) {
    z <- cells[i, ]; tag <- paste0("n", z$n, "_b", z$nboot, "_seed", z$data_seed)
    out <- file.path(output_root, tag); dir.create(out, recursive = TRUE, showWarnings = FALSE)
    args <- c("--no-echo", "--no-restore", paste0("--file=", shQuote(runner_path)), "--args", "mode=cell",
      paste0("library=", shQuote(library_dir)), paste0("output=", shQuote(normalizePath(out))),
      paste0("n=", z$n), paste0("nboot=", z$nboot), paste0("data_seed=", z$data_seed))
    status <- system2(file.path(R.home("bin"), "exec", "R"), args,
       stdout = file.path(out, "RUN.log"), stderr = file.path(out, "RUN.log"))
    if(status != 0L) stop("Benchmark child failed: ", tag)
  }
  files <- file.path(output_root, paste0("n", cells$n, "_b", cells$nboot, "_seed", cells$data_seed), "summary.csv")
  results <- rr_bind(lapply(files, read.csv)); rr_csv(results, file.path(output_root, "benchmark_results.csv"))
  invisible(results)
}
