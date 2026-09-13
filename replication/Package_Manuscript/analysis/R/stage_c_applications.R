script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(normalizePath(script)), "stage_c_support.R"))
ctx <- sc_context()
source(file.path(ctx$analysis, "R", "stage_c_frames.R"))
source(file.path(ctx$analysis, "R", "_benchmarks.R"))
dataset <- match.arg(sc_arg("dataset", "actg175"), c("actg175", "project_star"))
started <- proc.time()[["elapsed"]]
frame <- stage_c_application_frame(dataset, ctx$analysis)
data <- frame$data; covariates <- frame$covariates
offset <- if (ctx$mode == "short") 50000L else 0L
gps_seeds <- c(logit = 20260925L, gam = 20260926L, gbm = 20260927L) + offset
outcome_seeds <- c(none = 20261024L, lm = 20261025L, rf = 20261026L, gam = 20261027L, gbm = 20261028L) + offset
common_fold_seed <- 20260825L + offset
split_seeds <- common_fold_seed + if (ctx$mode == "full") 0:4 else 0:1
fit_seed <- 20260725L + offset
gps_params <- list(gbm = list(n.cores = 1L))
outcome_params <- list(rf = list(ntree = 2000L), gam = list(df_max = 6L), gbm = list(n.cores = 1L))
specs <- if (ctx$mode == "full") expand.grid(gps_model = c("logit", "gam", "gbm"),
                         outcome_model = c("none", "lm", "rf", "gam", "gbm"), stringsAsFactors = FALSE) else
  data.frame(gps_model = "logit", outcome_model = "lm")
settings <- list(reference = frame$reference, covariates = covariates, n = nrow(data),
                 specs = specs, gps_seeds = gps_seeds, outcome_seeds = outcome_seeds,
                 common_fold_seed = common_fold_seed, split_seeds = split_seeds, fit_seed = fit_seed,
                 folds = ctx$manifest$folds, nboot = ctx$manifest$application_nboot,
                 match_ratio = 1L, boot_weight = "exp", two_step_calibration = FALSE,
                 gps_params = gps_params, outcome_params = outcome_params,
                 comparator_seed = 20260721L + offset)
component <- sc_component(ctx, file.path("applications", dataset), settings,
               c(normalizePath(script), file.path(ctx$analysis, "R", c("stage_c_frames.R", "_benchmarks.R"))),
               file.path(ctx$analysis, "data", "raw", paste0(dataset, ".rds")))
directory <- component$directory
for (name in c("fits", "diagnostics")) dir.create(file.path(directory, name), showWarnings = FALSE)
frame_path <- file.path(directory, "frames.rds")
if (file.exists(frame_path)) {
  if (!identical(readRDS(frame_path), frame)) stop("Analytic frame changed.")
} else sc_atomic_rds(frame, frame_path)
result_table <- function(fit) data.frame(contrast = names(fit$estimate), estimate = unname(fit$estimate),
                                         ci_lower = unname(fit$ci_lower), ci_upper = unname(fit$ci_upper))
run_fit <- function(gps, outcome, fold_seed = common_fold_seed) {
  tag <- if (fold_seed == common_fold_seed) paste(gps, outcome, sep = "_") else paste0("split_", fold_seed)
  path <- file.path(directory, "fits", paste0(tag, ".rds"))
  fit_settings <- list(component_signature = component$signature, gps_model = gps, outcome_model = outcome,
                       fold_seed = fold_seed, gps_seed = unname(gps_seeds[gps]), outcome_seed = unname(outcome_seeds[outcome]))
  if (file.exists(path)) {
    record <- readRDS(path)
    if (!identical(record$settings, fit_settings)) stop("Stale application checkpoint: ", path)
    if (!isTRUE(record$success)) stop("Saved application failure requires review: ", path)
  } else {
    message(dataset, " starting ", tag)
    warnings <- character(); fit_start <- proc.time()[["elapsed"]]
    record <- tryCatch(withCallingHandlers({
      set.seed(fit_seed)
      fit <- BC.GPSM::dr_gpsm(data, treatment = 1L, treatment_ref = frame$reference,
                             covariate = match(covariates, names(data)), outcome = 2L,
                             gps_model = gps, outcome_model = outcome, folds = settings$folds,
                             fold_seed = fold_seed, gps_seed = fit_settings$gps_seed, outcome_seed = fit_settings$outcome_seed,
                             match_ratio = 1L, nboot = settings$nboot, boot_weight = "exp",
                             two_step_calibration = FALSE, gps_params = gps_params, outcome_params = outcome_params)
      design <- BC.GPSM::matching_design(fit)
      stopifnot(identical(as.integer(design$row_index), seq_len(nrow(data))),
                max(abs(rowSums(design$weights) - nrow(data))) < 1e-10,
                max(abs(rowMeans(design$tau) - fit$estimate)) < 1e-10,
                all(is.finite(c(fit$estimate, fit$ci_lower, fit$ci_upper))))
      list(success = TRUE, fit = fit, results = result_table(fit), diagnostics = BC.GPSM::matching_diagnostics(fit))
    }, warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") }),
    error = function(e) list(success = FALSE, error = conditionMessage(e)))
    record$settings <- fit_settings
    record$provenance <- list(package = ctx$pin, loading = "installed namespace", run_signature = ctx$manifest$signature,
                              component_signature = component$signature, analysis_settings = settings,
                              source_manifest = component$sources, input_manifest = component$inputs)
    record$elapsed_seconds <- proc.time()[["elapsed"]] - fit_start
    record$warnings <- unique(warnings)
    sc_atomic_rds(record, path)
    if (!isTRUE(record$success)) stop("Application fit failed: ", record$error)
    message(dataset, " completed ", tag, " in ", round(record$elapsed_seconds, 2), " seconds")
  }
  for (name in names(record$diagnostics)) if (is.data.frame(record$diagnostics[[name]])) {
    utils::write.csv(record$diagnostics[[name]], file.path(directory, "diagnostics", paste0(tag, "_", name, ".csv")), row.names = FALSE)
  }
  record
}
primary <- run_fit("logit", "lm")
grid <- lapply(seq_len(nrow(specs)), function(i) run_fit(specs$gps_model[i], specs$outcome_model[i]))
names(grid) <- paste(specs$gps_model, specs$outcome_model, sep = "_")
baseline_folds <- BC.GPSM::matching_design(primary$fit)$fold_id
paired <- do.call(rbind, lapply(names(grid), function(tag) {
  record <- grid[[tag]]; design <- BC.GPSM::matching_design(record$fit)
  gps <- record$settings$gps_model
  baseline <- BC.GPSM::matching_design(grid[[which(specs$gps_model == gps)[1L]]]$fit)
  data.frame(specification = tag, shared_folds = identical(design$fold_id, baseline_folds),
             shared_probabilities = identical(design$probabilities, baseline$probabilities),
             shared_matches = identical(design$matches, baseline$matches))
}))
stopifnot(all(paired$shared_folds), all(paired$shared_probabilities), all(paired$shared_matches))
utils::write.csv(paired, file.path(directory, "paired_design_checks.csv"), row.names = FALSE)
grid_results <- do.call(rbind, lapply(grid, function(record) transform(record$results,
   gps_model = record$settings$gps_model, outcome_model = record$settings$outcome_model,
   elapsed_seconds = record$elapsed_seconds, warnings = length(record$warnings))))
utils::write.csv(grid_results, file.path(directory, "paired_grid_results.csv"), row.names = FALSE)
splits <- lapply(split_seeds, function(seed) if (seed == common_fold_seed) primary else run_fit("logit", "lm", seed))
split_results <- do.call(rbind, lapply(seq_along(splits), function(i) transform(splits[[i]]$results, fold_seed = split_seeds[i])))
utils::write.csv(split_results, file.path(directory, "split_sensitivity_results.csv"), row.names = FALSE)
split_summary <- do.call(rbind, lapply(split(split_results, split_results$contrast), function(z) data.frame(
  contrast = z$contrast[1L], repetitions = nrow(z), minimum = min(z$estimate), maximum = max(z$estimate),
  range = diff(range(z$estimate)), mean = mean(z$estimate), sd = stats::sd(z$estimate),
  primary = z$estimate[z$fold_seed == common_fold_seed])))
utils::write.csv(split_summary, file.path(directory, "split_sensitivity_summary.csv"), row.names = FALSE)

benchmark_path <- file.path(directory, "benchmarks.rds")
if (file.exists(benchmark_path)) {
  benchmarks <- readRDS(benchmark_path)
  if (!identical(benchmarks$signature, component$signature)) stop("Stale comparator checkpoint.")
} else {
  pairs <- utils::combn(levels(data$treatment), 2L)
  labels <- paste(pairs[2L, ], "vs", pairs[1L, ])
  set.seed(settings$comparator_seed); bench_started <- proc.time()[["elapsed"]]
  benchmarks <- list(signature = component$signature, seed = settings$comparator_seed,
    results = rbind(run_ancova(data, "treatment", "outcome", character(), labels, "Unadjusted mean difference (HC3)"),
                    run_ancova(data, "treatment", "outcome", covariates, labels, "Covariate-adjusted ANCOVA (HC3)"),
                    if (dataset == "actg175") run_sgpsm(data, "treatment", "outcome", covariates, labels) else NULL))
  benchmarks$elapsed_seconds <- proc.time()[["elapsed"]] - bench_started
  sc_atomic_rds(benchmarks, benchmark_path)
}
utils::write.csv(benchmarks$results, file.path(directory, "benchmark_results.csv"), row.names = FALSE)
expected_fits <- nrow(specs) + length(split_seeds) - 1L
actual_fits <- list.files(file.path(directory, "fits"), pattern = "[.]rds$", full.names = TRUE)
stopifnot(length(actual_fits) == expected_fits)
if (ctx$mode == "full") {
  old <- file.path(ctx$analysis, "output", "stage_B_20260908", dataset, "paired_grid_results.csv")
  if (file.exists(old)) {
    previous <- utils::read.csv(old)
    keys <- c("contrast", "gps_model", "outcome_model")
    comparison <- merge(grid_results, previous, by = keys, suffixes = c("_installed", "_stage_b"))
    stopifnot(nrow(comparison) == nrow(grid_results), nrow(comparison) == nrow(previous))
    for (field in c("estimate", "ci_lower", "ci_upper")) comparison[[paste0(field, "_delta")]] <-
      comparison[[paste0(field, "_installed")]] - comparison[[paste0(field, "_stage_b")]]
    utils::write.csv(comparison, file.path(directory, "stage_b_numeric_comparison.csv"), row.names = FALSE)
  }
}
writeLines(c(paste0("mode=", ctx$mode), paste0("package_fits=", expected_fits), paste0("analytic_n=", nrow(data)),
             paste0("folds=", settings$folds), paste0("nboot=", settings$nboot),
             "package_loading=installed namespace", "comparators=recomputed from the same raw-data analytic frame",
             "interpretation=STAR estimates and fold sensitivity remain descriptive."), file.path(directory, "validation.txt"))
sc_finish_component(ctx, component, c("frames.rds", "paired_grid_results.csv", "paired_design_checks.csv",
                    "split_sensitivity_results.csv", "split_sensitivity_summary.csv", "benchmark_results.csv", "validation.txt"), started)
