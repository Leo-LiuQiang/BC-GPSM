# Sampling order within each arm is part of the reproducibility contract.
.bcgpsm_assign_folds <- function(treatment, rows, folds, fold_id, assignment, seed) {
  n <- length(rows)
  if (!is.null(fold_id)) {
    id <- as.integer(fold_id[rows])
  } else {
    set.seed(seed)
    if (assignment == "stratified") {
      id <- integer(n)
      for (arm in split(seq_len(n), treatment)) {
        id[sample(arm)] <- rep(seq_len(folds), length.out = length(arm))
      }
    } else {
      id <- sample(rep(seq_len(folds), length.out = n))
    }
  }

  indices <- lapply(seq_len(folds), function(f) which(id == f))
  if (any(lengths(indices) == 0L)) {
    stop("Every supplied fold must retain at least one complete analysis row.", call. = FALSE)
  }
  for (f in seq_len(folds)) {
    if (any(table(treatment[id != f]) == 0L)) {
      if (is.null(fold_id)) {
        stop(sprintf("Random fold %d leaves a treatment arm without training observations; use `fold_assignment = 'stratified'`, fewer folds, or another `fold_seed`.", f),
             call. = FALSE)
      }
      stop(sprintf("Fold %d: every treatment arm must have at least one training observation.", f), call. = FALSE)
    }
  }
  list(id = id, indices = indices)
}

.bcgpsm_analysis <- function(data, treatment, treatment_ref, covariate, outcome,
                             folds, fold_seed, fold_id, fold_assignment,
                             matching_scope, match_ratio, alr_reference, binary = FALSE) {
  prepared <- .bcgpsm_prepare_data(data, treatment, treatment_ref, covariate)
  # Preserve the data frame and row-name conventions of gps_pre_process()
  # without allocating the diagnostic GPS columns.
  data <- cbind(prepared$data)
  trt_fac <- data[[treatment]]
  lev <- levels(trt_fac)
  if (is.null(treatment_ref)) treatment_ref <- lev[1L]
  # A numeric reference can select a factor position instead of a label.
  if (lev[1L] != treatment_ref) {
    if (binary) {
      stop("Internal error: the reference treatment is not the first level after preprocessing.",
           call. = FALSE)
    }
    stop(sprintf("Internal: treatment_ref='%s' is not the first level after preprocessing (first='%s').",
                 treatment_ref, lev[1L]))
  }
  y <- as.numeric(data[[outcome]])
  if (binary && length(unique(y)) < 2L) {
    stop("The retained outcome has no variation: every observation is an event, or none is.", call. = FALSE)
  }

  # Within-fold coordinates use the original order, independent of the contrasts.
  if (is.null(alr_reference)) {
    alr_reference <- prepared$original_levels[length(lev)]
  }
  alr_reference <- as.character(alr_reference)
  if (length(alr_reference) != 1L || !alr_reference %in% lev) {
    stop("`alr_reference` must be one observed treatment level.", call. = FALSE)
  }
  within_fold <- matching_scope == "fold"
  reference <- if (within_fold) alr_reference else lev[1L]

  # Retain the table dimension labels stored by the two classes.
  arm_counts <- table(trt_fac, dnn = if (binary) "trt_fac" else "")
  if (is.null(fold_id) && any(arm_counts < folds)) {
    arm <- names(arm_counts)[which(arm_counts < folds)[1L]]
    count <- arm_counts[[arm]]
    stop(sprintf(
      "Cannot create reliable cross-fitting folds: treatment arm '%s' has %d %s, but `folds = %d`. Each treatment arm needs at least `folds` observations. Reduce `folds`, combine or remove the rare arm, or use more data.",
      arm, count, if (count == 1L) "observation" else "observations", folds
    ), call. = FALSE)
  }
  if (any(arm_counts < match_ratio)) {
    arm <- names(arm_counts)[which(arm_counts < match_ratio)[1L]]
    stop(sprintf("Treatment arm '%s' has %d observations, fewer than `match_ratio = %d`. Reduce `match_ratio` or use more observations in that arm.",
                 arm, arm_counts[[arm]], match_ratio), call. = FALSE)
  }

  assignment <- .bcgpsm_assign_folds(trt_fac, prepared$retained_rows, folds, fold_id,
                                     fold_assignment, fold_seed)
  list(data = data, row_index = prepared$retained_rows, treatment = trt_fac, outcome = y,
       variables = list(treatment = names(data)[treatment], covariates = names(data)[covariate],
                        outcome = names(data)[outcome]),
       levels = lev, treatment_ref = treatment_ref, arm_counts = arm_counts,
       contrast = build_contrast(lev, ref = treatment_ref),
       fold_id = assignment$id, folds = assignment$indices, matching_scope = matching_scope,
       coordinate_reference = reference, coordinate_levels = setdiff(lev, reference),
       probability_floor = if (within_fold) 1e-12 else 1e-6,
       log_cap = if (within_fold) Inf else 10)
}

# Fit the GPS before the outcome model in each fold. Interleaving these calls
# preserves the original random streams, including when bootstrap_seed is NULL.
.bcgpsm_cross_fit <- function(analysis, gps_model, gps_params, gps_tune,
                              gps_tune_control, gps_tune_grids, gps_seed,
                              predict_outcomes, gps_formula = NULL) {
  n <- nrow(analysis$data)
  lev <- analysis$levels
  vars <- analysis$variables
  K <- length(lev)
  probabilities <- probabilities_raw <- matrix(NA_real_, n, K, dimnames = list(NULL, lev))
  loggps <- loggps_raw <- matrix(NA_real_, n, K - 1L,
                                 dimnames = list(NULL, paste0("loggps_", analysis$coordinate_levels)))
  predictions <- matrix(NA_real_, K, n, dimnames = list(lev, NULL))
  diagnostics <- vector("list", length(analysis$folds))
  cap <- analysis$log_cap

  for (f in seq_along(analysis$folds)) {
    test <- analysis$folds[[f]]
    train_df <- analysis$data[-test, , drop = FALSE]
    eval_df <- analysis$data[test, , drop = FALSE]
    if (is.null(gps_formula)) {
      e_hat <- pmatch_fit_ps_fold(
        train_df, eval_df, vars$treatment, vars$covariates, model = gps_model,
        tune = gps_tune, tune_control = gps_tune_control, tune_grid = gps_tune_grids,
        gps_params = gps_params, tr_levels = lev, seed = gps_seed + f
      )$e_hat_eval
    } else {
      e_hat <- .bcgpsm_bin_formula_gps(train_df, eval_df, vars$treatment, gps_formula,
                                       gps_params, lev, gps_seed + f)
    }
    coords <- .bcgpsm_log_ratios(e_hat, analysis$coordinate_levels,
                                  analysis$coordinate_reference, analysis$probability_floor)
    probabilities_raw[test, ] <- e_hat
    probabilities[test, ] <- coords$probabilities
    loggps_raw[test, ] <- coords$raw
    loggps[test, ] <- if (is.finite(cap)) pmin(pmax(coords$raw, -cap), cap) else coords$raw

    outcome <- predict_outcomes(train_df, eval_df, f, coords$raw)
    stopifnot(nrow(outcome$predictions) == K, ncol(outcome$predictions) == length(test))
    predictions[, test] <- outcome$predictions
    diagnostics[f] <- list(outcome$diagnostics)
  }
  if (anyNA(loggps) || anyNA(predictions)) {
    stop("Internal error: out-of-fold nuisance predictions are incomplete.", call. = FALSE)
  }
  list(probabilities_raw = probabilities_raw, probabilities = probabilities,
       loggps_raw = loggps_raw, loggps = loggps, outcome_predictions = predictions,
       diagnostics = diagnostics)
}

.bcgpsm_match <- function(analysis, oof, treatment, outcome, covariate,
                          match_on, cov_distance, standardize, match_ratio) {
  within_fold <- analysis$matching_scope == "fold"
  # Coordinates always travel separately so names like loggps_B cannot
  # overwrite input columns. Keep the legacy row labels for pooled fits.
  coords <- oof$loggps
  if (!within_fold && .row_names_info(analysis$data, 1L) > 0L) {
    rownames(coords) <- rownames(analysis$data)
  }
  data <- analysis$data
  data[[outcome]] <- analysis$outcome
  gps_matching(
    data, treatment, outcome, pred = oof$outcome_predictions, contrast = analysis$contrast,
    match_on = match_on, covariate = covariate, cov_distance = cov_distance,
    standardize = standardize, match_ratio = match_ratio,
    return_tau = TRUE, do_boot = FALSE, return_design = TRUE,
    fold_id = if (within_fold) analysis$fold_id else NULL,
    coordinates = coords, scale_coordinates = !within_fold,
    ties = if (within_fold) "first" else "rann"
  )
}
