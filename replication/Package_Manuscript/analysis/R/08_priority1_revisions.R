source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "_common.R"))
source(file.path(dirname(script_path()), "_publication.R"))
ensure_dirs()
load_local_drgpsm()

reps <- arg_integer("reps", 100L)
nboot <- arg_integer("nboot", 199L)
n_sample <- arg_integer("n", 750L)
folds <- arg_integer("folds", 5L)
workers <- arg_integer("workers", 1L)
overwrite <- arg_logical("overwrite", FALSE)
run_phase <- match.arg(arg_value("phase", "all"), c("all", "km", "design"))
if (reps < 1L || nboot < 19L || n_sample < 250L || folds < 2L || workers < 1L) {
  stop("Invalid robustness-study settings.")
}
run_signature <- paste(
  unname(tools::md5sum(script_path())),
  getOption("drgpsm.local.source_id"), reps, nboot, n_sample, folds,
  sep = "|"
)

atomic_save_rds <- function(object, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary <- paste0(path, ".tmp-", Sys.getpid())
  saveRDS(object, temporary, version = 2)
  if (!file.rename(temporary, path)) stop("Could not atomically write ", path)
  invisible(path)
}

softmax_rows <- function(eta) {
  eta <- eta - apply(eta, 1L, max)
  out <- exp(eta)
  out / rowSums(out)
}

simulate_k_arm <- function(k, overlap, replication) {
  set.seed(931000L + 10000L * k + 1000L * match(overlap, c("moderate", "poor")) + replication)
  x <- matrix(stats::rnorm(n_sample * 6L), nrow = n_sample, ncol = 6L)
  colnames(x) <- paste0("x", seq_len(6L))
  coefficient_bank <- rbind(
    c( 0.50, -0.30,  0.20,  0.15,  0.00,  0.20),
    c(-0.35,  0.45,  0.15, -0.20,  0.20,  0.00),
    c( 0.20,  0.15, -0.45,  0.30, -0.15,  0.10),
    c(-0.25, -0.20,  0.35,  0.15,  0.25, -0.10)
  )
  overlap_scale <- c(moderate = 0.65, poor = 1.05)[[overlap]]
  eta_nonreference <- overlap_scale * x %*% t(coefficient_bank[seq_len(k - 1L), , drop = FALSE])
  treatment_probability <- softmax_rows(cbind(0, eta_nonreference))
  treatment_levels <- LETTERS[seq_len(k)]
  u <- stats::runif(n_sample)
  cumulative <- t(apply(treatment_probability, 1L, cumsum))
  treatment_code <- 1L + rowSums(cumulative[, -k, drop = FALSE] < u)
  treatment <- factor(treatment_levels[treatment_code], levels = treatment_levels)

  base_mean <- 1 + 0.60 * x[, 1L] - 0.35 * x[, 2L] + 0.25 * x[, 3L] +
    0.20 * x[, 4L] + 0.20 * x[, 5L] - 0.25 * x[, 6L]
  treatment_effect <- 0.5 * (seq_len(k) - 1L)
  outcome <- base_mean + treatment_effect[treatment_code] + stats::rnorm(n_sample)
  data <- data.frame(treatment = treatment, x, outcome = outcome, check.names = FALSE)

  pairs <- utils::combn(treatment_levels, 2L, simplify = FALSE)
  truth <- vapply(pairs, function(pair) {
    treatment_effect[match(pair[2L], treatment_levels)] -
      treatment_effect[match(pair[1L], treatment_levels)]
  }, numeric(1))
  names(truth) <- vapply(pairs, function(pair) paste0(pair[2L], "v", pair[1L]), character(1))
  list(data = data, truth = truth, arm_counts = table(treatment))
}

method_grid <- data.frame(
  method = c("Logit + linear", "GAM + GAM"),
  gps_model = c("logit", "gam"), outcome_model = c("lm", "gam"),
  stringsAsFactors = FALSE
)
donor_grid <- c(1L, 2L, 4L)
task_grid <- expand.grid(
  k = c(4L, 5L), overlap = c("moderate", "poor"),
  replication = seq_len(reps), stringsAsFactors = FALSE
)
checkpoint_dir <- final_output(
  "validation", sprintf("km_robustness_r%d_n%d_b%d_f%d", reps, n_sample, nboot, folds)
)
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)

run_task <- function(task_index) {
  task <- task_grid[task_index, , drop = FALSE]
  checkpoint <- file.path(
    checkpoint_dir,
    sprintf("K%d_%s_rep%04d.rds", task$k, task$overlap, task$replication)
  )
  if (file.exists(checkpoint) && !overwrite) {
    existing <- readRDS(checkpoint)
    if (is.list(existing) && identical(existing$run_signature, run_signature) &&
        is.data.frame(existing$results)) {
      return(existing$results)
    }
    stop("Checkpoint does not match the active robustness specification: ", checkpoint)
  }
  sim <- simulate_k_arm(task$k, task$overlap, task$replication)
  rows <- list()
  row_index <- 0L
  for (method_index in seq_len(nrow(method_grid))) {
    method <- method_grid[method_index, , drop = FALSE]
    for (m in donor_grid) {
      warning_messages <- character()
      started <- proc.time()[["elapsed"]]
      fit <- tryCatch(
        withCallingHandlers({
          seed_base <- 9400000L + task$replication + 10000L * task$k +
            1000L * match(task$overlap, c("moderate", "poor")) +
            100L * method_index + 10L * m
          set.seed(seed_base)
          dr_gpsm(
            data = sim$data, treatment = 1L, treatment_ref = "A",
            covariate = 2:7, outcome = 8L,
            gps_model = method$gps_model,
            outcome_model = method$outcome_model,
            folds = folds, fold_seed = seed_base + 1L,
            gps_seed = seed_base + 2L, outcome_seed = seed_base + 3L,
            match_ratio = m, nboot = nboot, boot_weight = "exp",
            outcome_params = list(gam = list(df_max = 4L))
          )
        }, warning = function(w) {
          warning_messages <<- c(warning_messages, conditionMessage(w))
          invokeRestart("muffleWarning")
        }),
        error = function(e) e
      )
      elapsed <- proc.time()[["elapsed"]] - started
      warning_text <- if (length(warning_messages)) paste(unique(warning_messages), collapse = " | ") else NA_character_
      if (inherits(fit, "error")) {
        contrast_names <- names(sim$truth)
        result <- data.frame(
          contrast = contrast_names, truth = unname(sim$truth),
          estimate = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
          covered = NA, interval_width = NA_real_, status = "error",
          error = conditionMessage(fit), warnings = warning_text,
          stringsAsFactors = FALSE
        )
      } else {
        contrast_names <- names(sim$truth)
        if (!setequal(names(fit$estimate), contrast_names)) {
          stop("Unexpected contrast names in K/M robustness fit.")
        }
        result <- data.frame(
          contrast = contrast_names, truth = unname(sim$truth[contrast_names]),
          estimate = unname(fit$estimate[contrast_names]),
          ci_lower = unname(fit$ci_lower[contrast_names]),
          ci_upper = unname(fit$ci_upper[contrast_names]),
          covered = unname(fit$ci_lower[contrast_names]) <= unname(sim$truth[contrast_names]) &
            unname(fit$ci_upper[contrast_names]) >= unname(sim$truth[contrast_names]),
          interval_width = unname(fit$ci_upper[contrast_names] - fit$ci_lower[contrast_names]),
          status = "ok", error = NA_character_, warnings = warning_text,
          stringsAsFactors = FALSE
        )
      }
      row_index <- row_index + 1L
      rows[[row_index]] <- transform(
        result, k = task$k, overlap = task$overlap,
        replication = task$replication, method = method$method,
        match_ratio = m, elapsed_seconds = elapsed,
        arm_minimum = min(sim$arm_counts)
      )
    }
  }
  result <- do.call(rbind, rows)
  atomic_save_rds(list(run_signature = run_signature, results = result), checkpoint)
  result
}

started <- proc.time()[["elapsed"]]
if (run_phase != "design") {
task_indices <- seq_len(nrow(task_grid))
if (workers > 1L && .Platform$OS.type != "windows") {
  results <- parallel::mclapply(
    task_indices, run_task, mc.cores = workers, mc.preschedule = FALSE
  )
} else {
  results <- lapply(task_indices, run_task)
}
km_results <- do.call(rbind, results)
elapsed <- proc.time()[["elapsed"]] - started
expected_rows <- reps * 2L * (
  choose(4L, 2L) * nrow(method_grid) * length(donor_grid) +
    choose(5L, 2L) * nrow(method_grid) * length(donor_grid)
)
if (nrow(km_results) != expected_rows) {
  stop("K/M robustness archive has ", nrow(km_results), " rows; expected ", expected_rows, ".")
}

summarize_cell <- function(cell) {
  successful <- cell[cell$status == "ok", , drop = FALSE]
  contrast_summary <- do.call(rbind, lapply(split(successful, successful$contrast), function(z) {
    data.frame(
      contrast = z$contrast[1L], bias = mean(z$estimate - z$truth),
      mse = mean((z$estimate - z$truth)^2), coverage = mean(z$covered),
      width = mean(z$interval_width), stringsAsFactors = FALSE
    )
  }))
  failed_replications <- length(unique(cell$replication[cell$status != "ok"]))
  data.frame(
    replications = length(unique(cell$replication)),
    successful_replications = length(unique(successful$replication)),
    failed_replications = failed_replications,
    minimum_arm_size = min(cell$arm_minimum),
    mae_bias = mean(abs(contrast_summary$bias)),
    rmse = sqrt(mean(contrast_summary$mse)),
    coverage_mean = mean(contrast_summary$coverage),
    coverage_min = min(contrast_summary$coverage),
    coverage_max = max(contrast_summary$coverage),
    worst_coverage_contrast = contrast_summary$contrast[which.min(contrast_summary$coverage)],
    mean_width = mean(contrast_summary$width),
    mean_elapsed_seconds = mean(successful$elapsed_seconds),
    stringsAsFactors = FALSE
  )
}
km_cells <- split(
  km_results,
  interaction(km_results$k, km_results$overlap, km_results$method,
              km_results$match_ratio, drop = TRUE)
)
km_summary <- do.call(rbind, lapply(km_cells, function(cell) {
  cbind(
    cell[1L, c("k", "overlap", "method", "match_ratio"), drop = FALSE],
    summarize_cell(cell)
  )
}))
km_summary <- km_summary[order(
  km_summary$k, match(km_summary$overlap, c("moderate", "poor")),
  match(km_summary$method, method_grid$method), km_summary$match_ratio
), , drop = FALSE]
row.names(km_summary) <- NULL

utils::write.csv(
  km_results, final_output("tables", "km_robustness_results.csv"), row.names = FALSE
)
utils::write.csv(
  km_summary, final_output("tables", "km_robustness_summary.csv"), row.names = FALSE
)
} else {
  km_results <- utils::read.csv(final_output("tables", "km_robustness_results.csv"))
  km_summary <- utils::read.csv(final_output("tables", "km_robustness_summary.csv"))
  expected_rows <- reps * 2L * (choose(4L, 2L) + choose(5L, 2L)) * nrow(method_grid) * length(donor_grid)
  if (nrow(km_results) != expected_rows) stop("The supplied K/M results do not match this profile.")
  elapsed <- 0
}
if (run_phase == "km") {
  write_provenance("km_robustness", elapsed, list(reps = reps, n = n_sample, folds = folds,
    nboot = nboot, expected_rows = expected_rows, failed_fits = sum(km_summary$failed_replications)))
  quit(save = "no", status = 0L)
}

# Contrast-specific coverage ranges for the already completed 1,000-replication
# three-arm publication validation.
full_contrast <- utils::read.csv(
  final_output("tables", "full_validation_performance_by_contrast.csv"),
  stringsAsFactors = FALSE
)
primary_contrast <- full_contrast[
  full_contrast$method_id == "logit_lm" & full_contrast$n == 1500 &
    full_contrast$allocation == "balanced" &
    full_contrast$heterogeneity == "constant", , drop = FALSE
]
coverage_cells <- split(
  primary_contrast,
  interaction(primary_contrast$overlap, primary_contrast$gps_form,
              primary_contrast$outcome_form, drop = TRUE)
)
coverage_range <- do.call(rbind, lapply(coverage_cells, function(cell) {
  data.frame(
    overlap = cell$overlap[1L], gps_form = cell$gps_form[1L],
    outcome_form = cell$outcome_form[1L],
    coverage_mean = mean(cell$coverage), coverage_min = min(cell$coverage),
    coverage_max = max(cell$coverage),
    minimum_coverage_contrast = cell$contrast[which.min(cell$coverage)],
    stringsAsFactors = FALSE
  )
}))
coverage_range <- coverage_range[order(
  match(coverage_range$overlap, c("moderate", "poor")),
  match(coverage_range$gps_form, c("linear", "nonlinear")),
  match(coverage_range$outcome_form, c("linear", "nonlinear"))
), , drop = FALSE]
utils::write.csv(
  coverage_range,
  final_output("tables", "full_validation_primary_n1500_coverage_range.csv"),
  row.names = FALSE
)

make_stratified_folds <- function(treatment, folds, seed) {
  set.seed(seed)
  ids_by_arm <- split(seq_along(treatment), treatment)
  out <- vector("list", folds)
  for (ids in ids_by_arm) {
    ids <- sample(ids)
    pieces <- split(ids, rep(seq_len(folds), length.out = length(ids)))
    for (fold in seq_len(folds)) out[[fold]] <- c(out[[fold]], pieces[[fold]])
  }
  lapply(out, sort)
}

oof_design <- function(data, covariates, reference, match_ratio,
                       fold_seed = 20260825L, gps_seed = 20260925L) {
  processed <- gps_pre_process(
    data = data, treatment = 1L, treatment_ref = reference,
    covariate = match(covariates, names(data)), gps_model = "logit",
    fit_gps = FALSE
  )
  treatment <- processed[[1L]]
  levels_t <- levels(treatment)
  n <- nrow(processed)
  k <- length(levels_t)
  probabilities <- matrix(NA_real_, nrow = n, ncol = k,
                          dimnames = list(NULL, levels_t))
  fold_ids <- make_stratified_folds(treatment, 5L, fold_seed)
  for (fold in seq_along(fold_ids)) {
    evaluation <- fold_ids[[fold]]
    training <- setdiff(seq_len(n), evaluation)
    score_fit <- pmatch_fit_ps_fold(
      train_df = processed[training, , drop = FALSE],
      eval_df = processed[evaluation, , drop = FALSE],
      t_name = names(processed)[1L], x_names = covariates,
      model = "logit", tr_levels = levels_t, seed = gps_seed + fold
    )
    probabilities[evaluation, ] <- as.matrix(score_fit$e_hat_eval)[, levels_t, drop = FALSE]
  }
  probabilities <- pmax(probabilities, 1e-6)
  probabilities <- probabilities / rowSums(probabilities)
  coordinates <- log(probabilities[, -1L, drop = FALSE] / probabilities[, 1L])
  coordinates <- pmin(pmax(coordinates, -10), 10)
  coordinates <- scale(coordinates)
  coordinates[is.na(coordinates)] <- 0

  x <- stats::model.matrix(~ . - 1, data = processed[, covariates, drop = FALSE])
  x <- x[, apply(x, 2L, stats::sd) > 0, drop = FALSE]
  reuse <- list()
  distance_rows <- list()
  for (target in levels_t) {
    donors <- which(treatment == target)
    recipients <- setdiff(seq_len(n), donors)
    nearest <- RANN::nn2(
      data = coordinates[donors, , drop = FALSE],
      query = coordinates[recipients, , drop = FALSE],
      k = match_ratio, treetype = "kd", searchtype = "priority"
    )
    donor_indices <- donors[as.vector(nearest$nn.idx)]
    counts <- tabulate(donor_indices, nbins = n)
    weight <- numeric(n)
    weight[donors] <- 1 + counts[donors] / match_ratio
    reuse[[target]] <- weight
    distance_rows[[target]] <- data.frame(
      target = target, median_distance = stats::median(nearest$nn.dists),
      q99_distance = unname(stats::quantile(nearest$nn.dists, 0.99)),
      effective_sample_size = sum(weight)^2 / sum(weight^2),
      stringsAsFactors = FALSE
    )
  }
  pairs <- utils::combn(levels_t, 2L, simplify = FALSE)
  balance <- do.call(rbind, lapply(pairs, function(pair) {
    first <- pair[1L]
    second <- pair[2L]
    first_rows <- which(treatment == first)
    second_rows <- which(treatment == second)
    pooled_sd <- sqrt(
      (apply(x[first_rows, , drop = FALSE], 2L, stats::var) +
         apply(x[second_rows, , drop = FALSE], 2L, stats::var)) / 2
    )
    pooled_sd[!is.finite(pooled_sd) | pooled_sd == 0] <- NA_real_
    before <- abs(colMeans(x[second_rows, , drop = FALSE]) -
                    colMeans(x[first_rows, , drop = FALSE])) / pooled_sd
    weighted_mean <- function(weight) drop(crossprod(weight, x)) / sum(weight)
    after <- abs(weighted_mean(reuse[[second]]) - weighted_mean(reuse[[first]])) / pooled_sd
    data.frame(
      pair = paste(second, "vs", first), covariate = colnames(x),
      before = before, after = after, change = after - before,
      stringsAsFactors = FALSE
    )
  }))
  balance <- balance[stats::complete.cases(balance), , drop = FALSE]
  list(
    probabilities = probabilities, balance = balance,
    distances = do.call(rbind, distance_rows)
  )
}

pairwise_levels <- list(
  "ZDV+ddIvZDV" = c("ZDV+ddI", "ZDV"),
  "ZDV+zalvZDV" = c("ZDV+zal", "ZDV"),
  "ddIvZDV" = c("ddI", "ZDV"),
  "ZDV+zalvZDV+ddI" = c("ZDV+zal", "ZDV+ddI"),
  "ddIvZDV+ddI" = c("ddI", "ZDV+ddI"),
  "ddIvZDV+zal" = c("ddI", "ZDV+zal")
)
pairwise_labels <- c(
  "ZDV+ddIvZDV" = "ZDV + ddI vs ZDV",
  "ZDV+zalvZDV" = "ZDV + zalcitabine vs ZDV",
  "ddIvZDV" = "ddI vs ZDV",
  "ZDV+zalvZDV+ddI" = "ZDV + zalcitabine vs ZDV + ddI",
  "ddIvZDV+ddI" = "ddI vs ZDV + ddI",
  "ddIvZDV+zal" = "ddI vs ZDV + zalcitabine"
)

orient_effects <- function(fit) {
  contrast <- attr(fit, "metadata", exact = TRUE)$contrast
  vapply(names(pairwise_levels), function(key) {
    pair <- pairwise_levels[[key]]
    row <- which(contrast[, pair[1L]] == 1 & contrast[, pair[2L]] == -1)
    sign <- 1
    if (!length(row)) {
      row <- which(contrast[, pair[1L]] == -1 & contrast[, pair[2L]] == 1)
      sign <- -1
    }
    if (length(row) != 1L) stop("Could not orient ACTG contrast ", key)
    sign * unname(fit$estimate[row])
  }, numeric(1))
}

actg <- readRDS(final_output("tables", "actg175_analysis.rds"))
primary_score <- oof_design(actg$data, actg$covariates, "ZDV", 1L)
common_support_threshold <- 0.15
common_keep <- apply(primary_score$probabilities, 1L, min) >= common_support_threshold
if (sum(common_keep) < 0.80 * nrow(actg$data)) {
  stop("The prespecified common-support threshold retained fewer than 80% of ACTG observations.")
}

actg_specs <- rbind(
  expand.grid(
    reference = levels(actg$data$treatment), match_ratio = donor_grid,
    support_rule = "Full sample", stringsAsFactors = FALSE
  ),
  data.frame(
    reference = "ZDV", match_ratio = donor_grid,
    support_rule = "min estimated probability >= 0.15",
    stringsAsFactors = FALSE
  )
)
design_rows <- list()
effect_rows <- list()
balance_rows <- list()
for (spec_index in seq_len(nrow(actg_specs))) {
  spec <- actg_specs[spec_index, , drop = FALSE]
  data_spec <- if (spec$support_rule == "Full sample") actg$data else actg$data[common_keep, , drop = FALSE]
  design <- oof_design(
    data_spec, actg$covariates, spec$reference, spec$match_ratio
  )
  set.seed(20260721L + spec_index)
  fit <- dr_gpsm(
    data = data_spec, treatment = 1L, treatment_ref = spec$reference,
    covariate = match(actg$covariates, names(data_spec)), outcome = 2L,
    gps_model = "logit", outcome_model = "lm", folds = 5L,
    fold_seed = 20260825L, gps_seed = 20260925L,
    outcome_seed = 20261025L, match_ratio = spec$match_ratio,
    nboot = 99L, boot_weight = "exp"
  )
  worst <- design$balance[which.max(design$balance$after), , drop = FALSE]
  design_rows[[spec_index]] <- data.frame(
    reference = spec$reference, match_ratio = spec$match_ratio,
    support_rule = spec$support_rule, retained_n = nrow(data_spec),
    maximum_smd_before = max(design$balance$before),
    maximum_smd_after = worst$after,
    worst_pair = worst$pair, worst_covariate = worst$covariate,
    median_distance_max = max(design$distances$median_distance),
    q99_distance_max = max(design$distances$q99_distance),
    minimum_effective_sample_size = min(design$distances$effective_sample_size),
    stringsAsFactors = FALSE
  )
  effects <- orient_effects(fit)
  effect_rows[[spec_index]] <- data.frame(
    reference = spec$reference, match_ratio = spec$match_ratio,
    support_rule = spec$support_rule,
    contrast = unname(pairwise_labels[names(effects)]),
    estimate = unname(effects), stringsAsFactors = FALSE
  )
  balance_rows[[spec_index]] <- transform(
    design$balance, reference = spec$reference,
    match_ratio = spec$match_ratio, support_rule = spec$support_rule
  )
}
actg_design <- do.call(rbind, design_rows)
actg_effects <- do.call(rbind, effect_rows)
actg_balance <- do.call(rbind, balance_rows)
actg_design$design_selected_by_balance <- FALSE
actg_design$design_selected_by_balance[which.min(actg_design$maximum_smd_after)] <- TRUE

utils::write.csv(
  actg_design, final_output("tables", "actg175_design_sensitivity.csv"), row.names = FALSE
)
utils::write.csv(
  actg_effects, final_output("tables", "actg175_design_sensitivity_effects.csv"), row.names = FALSE
)
utils::write.csv(
  actg_balance, final_output("tables", "actg175_design_sensitivity_balance.csv"), row.names = FALSE
)

write_provenance(
  "priority1_revisions", elapsed,
  list(
    robustness_replications = reps, robustness_n = n_sample,
    robustness_treatment_arms = "4,5", robustness_match_ratios = "1,2,4",
    robustness_overlap = "moderate,poor", robustness_methods = "logit+lm,gam+gam",
    robustness_folds = folds, robustness_bootstrap_draws = nboot,
    robustness_expected_rows = expected_rows,
    robustness_failed_fits = sum(km_summary$failed_replications),
    actg_common_support_threshold = common_support_threshold,
    actg_common_support_retained_n = sum(common_keep),
    actg_design_specifications = nrow(actg_specs),
    intervals = "pointwise"
  )
)

print(km_summary)
print(coverage_range)
print(actg_design)
