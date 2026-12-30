#' Bias-corrected GPS matching for binary outcomes
#'
#' Binary-outcome companion to [BC.GPSM()]. It uses the same cross-fitted
#' generalized propensity score (GPS) matching estimator, by default matching
#' within each evaluation fold, but the treatment-specific outcome models are
#' probability models, and results are reported as treatment-specific marginal
#' risks with three pairwise effect scales: the risk difference (RD), the risk
#' ratio (RR), and the marginal odds ratio (OR).
#'
#' @details
#' **Estimands.** For treatment \eqn{t} the marginal risk is
#' \eqn{\mu_t = P\{Y(t) = 1\}} in the full analysis population. For the
#' contrast named `"avb"`, RD is \eqn{\mu_a - \mu_b}, RR is
#' \eqn{\mu_a / \mu_b}, and the marginal OR is
#' \eqn{\{\mu_a / (1 - \mu_a)\} / \{\mu_b / (1 - \mu_b)\}}. Ratios are always
#' formed from marginal risks; individual conditional odds ratios are never
#' averaged. Contrast names and directions follow [build_contrast()], exactly
#' as in [BC.GPSM()].
#'
#' The RD is the ATE of [BC.GPSM()] on the probability scale. With the same
#' folds, seeds, GPS model, outcome predictions and matching options, the two
#' functions return identical RD estimates; for example
#' `outcome_model = "gam"`, `"intercept"`, or `"unadjusted"` in both.
#'
#' **Estimators.** `"bias_corrected"` is the linear bias-corrected matching
#' estimator of [BC.GPSM()] applied to out-of-fold outcome probabilities:
#' \eqn{\hat\mu_t = n^{-1} \sum_i \hat\psi_{t,i}} with
#' \eqn{\hat\psi_{t,i} = \hat m_t(X_i) + 1(T_i = t)(1 + K_{t,i}/M)
#' \{Y_i - \hat m_t(X_i)\}}, where \eqn{K_{t,i}} counts how often unit
#' \eqn{i} serves as a donor for units in other arms and \eqn{M} is
#' `match_ratio`. These risks need not lie in \eqn{[0, 1]}.
#'
#' `"targeted"` is a bounded, TMLE-style substitution variant. For each arm,
#' the out-of-fold predictions are updated on the logit scale,
#' \eqn{\mathrm{logit}\,\tilde m_t = \mathrm{logit}\,\hat m_t + \hat\epsilon_t},
#' where \eqn{\hat\epsilon_t} solves the matching-weighted score equation
#' \eqn{\sum_{i: T_i = t} (1 + K_{t,i}/M) \{Y_i - \tilde m_t(X_i)\} = 0}.
#' The augmentation term of the bias-corrected estimator then vanishes, so
#' \eqn{\tilde\mu_t = n^{-1} \sum_i \tilde m_t(X_i)} lies in \eqn{[0, 1]}.
#' The matching weights \eqn{1 + K_{t,i}/M} take the role of the inverse
#' propensity weights in a weighted-intercept TMLE fluctuation. Both variants
#' are computed whenever an outcome model is fitted; `estimator` selects the
#' one used for `estimate`, `coef()`, and `confint()` defaults.
#'
#' **Boundaries.** Every row of the results carries a status: `"ok"`,
#' `"boundary_risk"` (a risk equals 0 or 1, so a log ratio is undefined), or
#' `"risk_outside_unit_interval"` (a bias-corrected risk left \eqn{[0, 1]}).
#' Undefined ratios are returned as `NA`; risks are never clipped silently.
#'
#' **Inference.** By default (`inference = "multiplier"`) all stored arm
#' contributions are centered within folds and perturbed jointly with the same
#' independent multipliers, as in [BC.GPSM()]; every draw is mapped through the
#' risk, RD, log RR, and log OR transformations, and basic (reverse-percentile)
#' intervals at `level` are reported, with RR and OR intervals exponentiated
#' from the log scale. For the bias-corrected RD these are the intervals of
#' [BC.GPSM()] for the same contributions and `bootstrap_seed`.
#' `inference = "wald"` applies the first-order delta method to the same
#' fold-centered contributions, using the standard deviation
#' \eqn{\sqrt{\sum_i (g_i - \bar g_{b(i)})^2} / n}, with log-scale intervals
#' for RR and OR; this mirrors influence-curve intervals for TMLE. The
#' methodological manuscript establishes the multiplier bootstrap for
#' real-valued outcomes, which covers the RD; the RR and OR intervals add the
#' usual delta-method step. With pooled matching (`matching_scope = "pooled"`)
#' the contributions are centered over the whole sample, and both interval
#' types are labeled experimental, as before 0.2.0.
#'
#' **Models.** `outcome_model` is required. `"logit"` fits a logistic
#' regression separately in each training arm, by default with all covariates
#' as main effects; `outcome_formula` supplies another right-hand side, such
#' as `~ x1 + x2 + x1:x2`. `"gam"` fits binomial GAMs as in [BC.GPSM()].
#' `"rf"`, `"gbm"`, `"xgboost"`, and `"ranger"` return predicted event
#' probabilities, never class labels. `"intercept"` uses each training arm's
#' event rate, and `"unadjusted"` gives plain matching with zero augmentation
#' (no targeted variant). `gps_formula` supplies a right-hand side for the
#' `"logit"` GPS model, for example to add interactions. Formulas may use only
#' covariate columns. If a training arm contains only events or only
#' non-events, its predictions fall back to that arm's event rate and the fold
#' is recorded in the diagnostics with a warning. Logistic-regression warnings
#' (for example, fitted probabilities of 0 or 1) are collected and summarized.
#'
#' Data handling, folds, matching scope and geometry, probability flooring,
#' the log-ratio reference and RNG restoration follow [BC.GPSM()]; results of
#' versions before 0.2.0 are reproduced with `matching_scope = "pooled"`,
#' `folds = 5`, `fold_assignment = "stratified"` and `inference = "none"`
#' (or `"experimental_multiplier"` with `nboot = 500`). The outcome must be numeric
#' 0/1 or a factor with recognized binary labels (see [BC.GPSM()]), with both
#' values observed. The returned object also inherits from `bcgpsm`, so
#' [matching_design()], [matching_diagnostics()], and [nobs()] work directly.
#'
#' @inheritParams BC.GPSM
#' @param outcome_model Required choice: `"logit"`, `"gam"`, `"rf"`, `"gbm"`,
#'   `"xgboost"`, `"ranger"`, `"intercept"`, or `"unadjusted"`.
#' @param gps_formula Optional one-sided formula for `gps_model = "logit"`,
#'   for example `~ x1 + x2 + x1:x2`. `NULL` uses all covariates as main
#'   effects, as in [BC.GPSM()].
#' @param outcome_formula Optional one-sided formula for
#'   `outcome_model = "logit"`. `NULL` uses all covariates as main effects.
#' @param estimator Primary estimator: `"bias_corrected"` (default) or
#'   `"targeted"`. Both are computed when an outcome model is fitted.
#' @param outcome_params Optional named list of learner settings, keyed by
#'   outcome model, for example
#'   `list(logit = list(maxit = 50), rf = list(ntree = 500))`.
#' @param outcome_tune Logical; optional \pkg{caret} log-loss tuning for
#'   `outcome_model = "rf"` or `"gbm"`.
#' @param outcome_tune_control Optional \code{caret::trainControl()} for
#'   outcome tuning; the default is 5-fold cross-validated log loss.
#' @param outcome_tune_grids Optional named list of tuning grids, for example
#'   `list(rf = data.frame(mtry = 1:3))`.
#' @param probability_bound Small positive number. Outcome probabilities are
#'   bounded to `[probability_bound, 1 - probability_bound]` only inside the
#'   logit offset of the targeted update (default `1e-6`).
#' @param inference `"multiplier"` (default), `"wald"`, or `"none"`. See
#'   Details. `"experimental_multiplier"` and `"experimental_wald"` request the
#'   pre-0.2.0 globally centered intervals with pooled matching, and are
#'   treated as `"multiplier"` and `"wald"` with within-fold matching.
#' @param nboot Number of multiplier draws (default 999); used only when
#'   `inference = "multiplier"`.
#'
#' @return An object of class `c("bcgpsm_binary", "bcgpsm", "list")`. It is a
#'   valid `bcgpsm` object whose `estimate`, `ci_lower`, and `ci_upper`
#'   components hold the primary estimator's risk differences (`NULL` bounds
#'   when `inference = "none"`). The full binary results are stored in
#'   the `"binary"` attribute and are available through the methods in
#'   [bcgpsm-binary-methods]: `coef(fit, scale = "OR")`,
#'   `confint(fit, scale = "RR")`, `as.data.frame(fit)` (all estimators,
#'   scales, standard errors, intervals and statuses), `summary()`, and
#'   `plot()`. The retained design additionally stores both sets of
#'   contributions (`psi_bias_corrected`, `psi_targeted`), the targeted
#'   predictions, and the fitted fluctuation parameters.
#'
#' @seealso [BC.GPSM()], [bcgpsm-binary-methods], [matching_design()]
#' @export
#'
#' @examples
#' set.seed(1)
#' n <- 120
#' dat <- data.frame(
#'   trt = factor(rep(c("A", "B", "C"), each = 40)),
#'   x1 = rnorm(n),
#'   x2 = runif(n)
#' )
#' risk <- plogis(-0.6 + 0.5 * (dat$trt == "B") + 0.9 * (dat$trt == "C") +
#'   0.7 * dat$x1 - 0.4 * dat$x2)
#' dat$y <- rbinom(n, 1, risk)
#'
#' fit <- BC.GPSM.binary(
#'   data = dat,
#'   treatment = 1,
#'   treatment_ref = "A",
#'   covariate = 2:3,
#'   outcome = 4,
#'   gps_model = "logit",
#'   outcome_model = "logit",
#'   folds = 2
#' )
#'
#' fit
#' coef(fit, scale = "risk")
#' coef(fit, scale = "OR")
#' coef(fit, scale = "OR", estimator = "targeted")
BC.GPSM.binary <- function(data,
                           treatment,
                           treatment_ref = NULL,
                           covariate,
                           outcome,
                           gps_model = c("logit", "gbm", "gam", "xgboost", "ranger"),
                           outcome_model,
                           gps_formula = NULL,
                           outcome_formula = NULL,
                           estimator = c("bias_corrected", "targeted"),
                           folds = 2,
                           fold_seed = 12345,
                           fold_id = NULL,
                           match_on = c("gps", "covariates"),
                           cov_distance = c("mahalanobis", "euclidean"),
                           standardize = FALSE,
                           match_ratio = 1L,
                           gps_params = NULL,
                           outcome_params = NULL,
                           gps_tune = FALSE,
                           gps_tune_control = NULL,
                           gps_tune_grids = NULL,
                           gps_seed = 12345,
                           outcome_tune = FALSE,
                           outcome_tune_control = NULL,
                           outcome_tune_grids = NULL,
                           outcome_seed = 12345,
                           probability_bound = 1e-6,
                           inference = c("multiplier", "wald", "none",
                                         "experimental_multiplier", "experimental_wald"),
                           nboot = 999,
                           boot_weight = c("exp", "normal", "multinom"),
                           bootstrap_seed = 12345,
                           matching_scope = c("fold", "pooled"),
                           fold_assignment = c("random", "stratified"),
                           alr_reference = NULL,
                           level = 0.95) {

  restore_rng <- .bcgpsm_preserve_rng()
  on.exit(restore_rng(), add = TRUE)
  folds_supplied <- !missing(folds)

  if (missing(outcome_model)) {
    stop("Choose `outcome_model` explicitly: 'logit', 'gam', 'rf', 'gbm', 'xgboost', 'ranger', 'intercept', or 'unadjusted'.",
         call. = FALSE)
  }
  fit_call <- .bcgpsm_fit_call(match.call(), binary = TRUE)
  .bcgpsm_validate_input(data, treatment, covariate, outcome)
  n_input <- nrow(data)

  gps_model <- match.arg(gps_model)
  if (identical(outcome_model, "lm")) {
    stop("`BC.GPSM.binary()` uses probability models; choose `outcome_model = 'logit'` (or use `BC.GPSM()` for a linear probability model).",
         call. = FALSE)
  }
  outcome_model <- match.arg(outcome_model, .bcgpsm_bin_outcome_models)
  estimator <- match.arg(estimator)
  if (estimator == "targeted" && outcome_model == "unadjusted") {
    stop("`estimator = 'targeted'` requires an outcome model; `outcome_model = 'unadjusted'` has none.", call. = FALSE)
  }
  inference <- match.arg(inference)
  matching_scope <- match.arg(matching_scope)
  fold_assignment <- match.arg(fold_assignment)
  .bcgpsm_validate_level(level)
  within_fold <- matching_scope == "fold"
  if (within_fold && inference %in% c("experimental_multiplier", "experimental_wald")) {
    new_mode <- sub("^experimental_", "", inference)
    warning(sprintf("`inference = '%s'` refers to the pre-0.2.0 pooled intervals; within-fold matching uses `inference = '%s'`.",
                    inference, new_mode), call. = FALSE)
    inference <- new_mode
  }
  # Pooled matching keeps the pre-0.2.0 experimental interval modes.
  if (!within_fold && inference %in% c("multiplier", "wald")) inference <- paste0("experimental_", inference)
  match_on <- match.arg(match_on)
  cov_distance <- match.arg(cov_distance)
  boot_weight <- match.arg(boot_weight)
  if (within_fold && boot_weight == "multinom") {
    stop("Multinomial weights are not independent multipliers; use `boot_weight = 'exp'` or 'normal' with within-fold matching.",
         call. = FALSE)
  }
  uses_draws <- inference %in% c("multiplier", "experimental_multiplier")

  folds <- .bcgpsm_validate_folds(folds, folds_supplied, fold_id, n_input,
                                   fold_seed, gps_seed, outcome_seed, bootstrap_seed)
  nboot <- .bcgpsm_positive_integer(nboot, "nboot")
  match_ratio <- .bcgpsm_positive_integer(match_ratio, "match_ratio")
  if (!is.numeric(probability_bound) || length(probability_bound) != 1L ||
      !is.finite(probability_bound) || probability_bound <= 0 || probability_bound >= 0.5) {
    stop("`probability_bound` must be one number strictly between 0 and 0.5.", call. = FALSE)
  }
  for (flag in c("standardize", "gps_tune", "outcome_tune")) {
    value <- get(flag)
    if (!is.logical(value) || length(value) != 1L || is.na(value)) {
      stop(sprintf("`%s` must be TRUE or FALSE.", flag), call. = FALSE)
    }
  }

  cov_vars <- names(data)[covariate]
  trt_var <- names(data)[treatment]
  outcome_var <- names(data)[outcome]

  gps_formula <- .bcgpsm_bin_rhs(gps_formula, "gps_formula", cov_vars)
  outcome_formula <- .bcgpsm_bin_rhs(outcome_formula, "outcome_formula", cov_vars)
  if (!is.null(gps_formula) && gps_model != "logit") {
    stop("`gps_formula` is used only with `gps_model = 'logit'`.", call. = FALSE)
  }
  if (!is.null(gps_formula) && isTRUE(gps_tune)) {
    stop("`gps_formula` cannot be combined with `gps_tune = TRUE`.", call. = FALSE)
  }
  if (!is.null(outcome_formula) && outcome_model != "logit") {
    stop("`outcome_formula` is used only with `outcome_model = 'logit'`.", call. = FALSE)
  }
  if (isTRUE(outcome_tune) && !outcome_model %in% c("rf", "gbm")) {
    stop("`outcome_tune = TRUE` is implemented only for `outcome_model = 'rf'` or 'gbm'.", call. = FALSE)
  }
  if (!is.null(outcome_params) && !is.list(outcome_params)) {
    stop("`outcome_params` must be NULL or a named list.", call. = FALSE)
  }

  ## -- binary outcome --------------------------------------------------------
  missing_outcomes <- sum(is.na(data[[outcome_var]]))
  if (missing_outcomes > 0L) {
    stop(sprintf("The `outcome` column '%s' contains %d missing value%s; remove or impute them before fitting.",
                 outcome_var, missing_outcomes, if (missing_outcomes == 1L) "" else "s"),
         call. = FALSE)
  }
  outcome_raw <- data[[outcome_var]]
  if (is.logical(outcome_raw)) outcome_raw <- as.numeric(outcome_raw)
  if (is.character(outcome_raw)) outcome_raw <- factor(outcome_raw)
  outcome_mapping <- .bcgpsm_outcome_numeric(outcome_raw)
  if (!all(outcome_mapping$values %in% c(0, 1))) {
    stop("`BC.GPSM.binary()` requires a binary outcome coded 0/1 or a recognized two-level factor; use `BC.GPSM()` for continuous outcomes.",
         call. = FALSE)
  }
  data[[outcome_var]] <- outcome_mapping$values

  if (isTRUE(gps_tune) && is.null(gps_tune_control)) {
    gps_tune_control <- .bcgpsm_gps_control()
  }

  analysis <- .bcgpsm_analysis(
    data, treatment, treatment_ref, covariate, outcome, folds, fold_seed,
    fold_id, fold_assignment, matching_scope, match_ratio, alr_reference, binary = TRUE
  )
  contrast <- analysis$contrast
  trt_fac <- analysis$treatment
  trt_lev <- analysis$levels
  y <- analysis$outcome
  n <- length(y)
  K <- length(trt_lev)
  oof <- .bcgpsm_cross_fit(
    analysis, gps_model, gps_params, gps_tune, gps_tune_control, gps_tune_grids, gps_seed,
    predict_outcomes = function(train, eval, fold, raw) {
      .bcgpsm_bin_predict_outcomes(
        train, eval, fold, trt_var, trt_lev, cov_vars, outcome_var, outcome_model,
        outcome_formula, outcome_params, outcome_tune, outcome_tune_control,
        outcome_tune_grids, outcome_seed
      )
    },
    gps_formula = gps_formula
  )
  pred_oof <- oof$outcome_predictions
  training_events <- do.call(rbind, lapply(oof$diagnostics, `[[`, "events"))
  training_nonevents <- do.call(rbind, lapply(oof$diagnostics, `[[`, "nonevents"))
  dimnames(training_events) <- dimnames(training_nonevents) <-
    list(paste0("fold", seq_len(folds)), trt_lev)
  fold_notes <- do.call(c, lapply(oof$diagnostics, `[[`, "notes"))
  learner_notes <- if (length(fold_notes)) do.call(rbind, fold_notes) else
    data.frame(fold = integer(), treatment = character(), note = character(), stringsAsFactors = FALSE)
  if (nrow(learner_notes) > 0L) {
    warning(sprintf("Outcome-model issues in %d fold-arm fit(s) (for example: %s). See summary(fit)$diagnostics$learner_notes.",
                    nrow(unique(learner_notes[, c("fold", "treatment")])), learner_notes$note[1L]),
            call. = FALSE)
  }

  g <- .bcgpsm_match(analysis, oof, treatment, outcome, covariate,
                     match_on, cov_distance, standardize, match_ratio)

  ## -- estimators ---------------------------------------------------------------
  psi <- list(bias_corrected = g$psi)
  risk <- list(bias_corrected = rowMeans(g$psi))
  targeting <- NULL
  if (outcome_model != "unadjusted") {
    targeting <- .bcgpsm_bin_target(pred_oof, y, trt_fac, g$design$weights, trt_lev, probability_bound)
    w_obs <- g$design$weights
    psi_tg <- targeting$predictions
    for (k in seq_len(K)) {
      idx <- which(trt_fac == trt_lev[k])
      psi_tg[k, idx] <- psi_tg[k, idx] + w_obs[k, idx] * (y[idx] - psi_tg[k, idx])
    }
    psi$targeted <- psi_tg
    risk$targeted <- rowMeans(targeting$predictions)
  }
  estimators <- names(psi)

  ## -- inference ------------------------------------------------------------------
  draws <- NULL
  bootstrap_rng <- NULL
  if (inference != "none") {
    if (!within_fold) warning(.bcgpsm_bin_inference_scope(inference), call. = FALSE)
    if (uses_draws) {
      bootstrap_rng <- .bcgpsm_bootstrap_rng(bootstrap_seed)
      if (within_fold) {
        # One set of multipliers for every estimator and arm: fold-centered
        # arm contributions, stacked so that the draws are shared.
        stacked <- do.call(rbind, psi)
        delta <- .bcgpsm_fold_multiplier_draws(stacked, analysis$fold_id, nboot, boot_weight)
        draws <- lapply(seq_along(psi), function(e) delta[, (e - 1L) * K + seq_len(K), drop = FALSE])
        names(draws) <- names(psi)
      } else {
        W <- .bcgpsm_bin_multiplier_weights(n, nboot, boot_weight)
        draws <- lapply(psi, function(p) W %*% t(p) / n)
      }
    }
  }
  results <- do.call(rbind, lapply(estimators, function(e) {
    out <- .bcgpsm_bin_effects(psi[[e]], risk[[e]], contrast, inference,
                               if (is.null(draws)) NULL else draws[[e]],
                               fold_id = if (within_fold) analysis$fold_id else NULL,
                               level = level)
    cbind(estimator = e, out, stringsAsFactors = FALSE)
  }))
  rownames(results) <- NULL

  primary <- results[results$estimator == estimator, , drop = FALSE]
  rd <- primary[primary$scale == "RD", , drop = FALSE]
  rd <- rd[match(rownames(contrast), rd$parameter), , drop = FALSE]
  has_ci <- inference != "none"
  if (has_ci && (anyNA(rd$ci_lower) || anyNA(rd$ci_upper))) {
    stop("Internal error: risk-difference intervals could not be computed.", call. = FALSE)
  }

  status_flags <- results[results$status != "ok", c("estimator", "scale", "parameter", "status"), drop = FALSE]
  if (nrow(status_flags) > 0L) {
    warning(sprintf("Some estimates are at or beyond the probability boundary (%s); affected ratios are NA. See as.data.frame(fit).",
                    paste(unique(status_flags$status), collapse = ", ")), call. = FALSE)
  }

  ## -- assemble -------------------------------------------------------------------
  primary_psi <- psi[[estimator]]
  tau_primary <- t(vapply(seq_len(nrow(contrast)), function(p) {
    primary_psi[which(contrast[p, ] == 1), ] - primary_psi[which(contrast[p, ] == -1), ]
  }, numeric(n)))
  if (n == 1L) tau_primary <- matrix(tau_primary, nrow = nrow(contrast))
  dimnames(tau_primary) <- list(rownames(contrast), NULL)

  confidence_level <- if (has_ci) level else NULL
  design <- .bcgpsm_design(
    analysis, oof, g, bootstrap_rng, if (uses_draws) nboot else 0L, boot_weight,
    bootstrap_seed, inference, confidence_level, psi = primary_psi, tau = tau_primary,
    extra = list(
      psi_bias_corrected = psi$bias_corrected,
      psi_targeted = psi$targeted,
      outcome_predictions_targeted = if (is.null(targeting)) NULL else targeting$predictions,
      targeting = if (is.null(targeting)) NULL else targeting[c("epsilon", "status")]
    ),
    probability_bound = probability_bound
  )

  event_counts <- table(factor(trt_fac, levels = trt_lev), factor(y, levels = c(0, 1)))
  risk_matrix <- do.call(cbind, risk)
  dimnames(risk_matrix) <- list(trt_lev, estimators)
  binary <- list(
    version = 1L,
    primary = estimator,
    estimators = estimators,
    risks = risk_matrix,
    estimates = results,
    targeting = if (is.null(targeting)) NULL else
      list(epsilon = targeting$epsilon, status = targeting$status,
           probability_bound = probability_bound),
    diagnostics = list(
      events = stats::setNames(as.integer(event_counts[, "1"]), trt_lev),
      arm_counts = stats::setNames(as.integer(analysis$arm_counts[trt_lev]), trt_lev),
      crude_risk = stats::setNames(as.numeric(tapply(y, trt_fac, mean)[trt_lev]), trt_lev),
      training_events = training_events,
      training_nonevents = training_nonevents,
      learner_notes = learner_notes,
      prediction_range = t(apply(pred_oof, 1L, range)),
      status_flags = status_flags
    ),
    inference = list(mode = inference,
                     nboot = if (uses_draws) nboot else 0L,
                     boot_weight = boot_weight, bootstrap_seed = bootstrap_seed,
                     confidence_level = confidence_level,
                     matching_scope = matching_scope)
  )
  colnames(binary$diagnostics$prediction_range) <- c("min", "max")

  fit <- .new_bcgpsm(
    estimate = stats::setNames(rd$estimate, rownames(contrast)),
    ci_lower = if (has_ci) stats::setNames(rd$ci_lower, rownames(contrast)) else NULL,
    ci_upper = if (has_ci) stats::setNames(rd$ci_upper, rownames(contrast)) else NULL,
    metadata = list(
      call = fit_call,
      n_input = n_input,
      nobs = n,
      arm_counts = analysis$arm_counts,
      treatment_levels = trt_lev,
      treatment_ref = analysis$treatment_ref,
      variables = analysis$variables,
      settings = list(
        outcome_family = "binomial",
        gps_model = gps_model,
        outcome_model = outcome_model,
        gps_formula = if (is.null(gps_formula)) NULL else deparse1(gps_formula),
        outcome_formula = if (is.null(outcome_formula)) NULL else deparse1(outcome_formula),
        estimator = estimator,
        folds = folds,
        fold_seed = fold_seed,
        fold_id_supplied = !is.null(fold_id),
        match_on = match_on,
        cov_distance = cov_distance,
        standardize = standardize,
        match_ratio = match_ratio,
        nboot = if (uses_draws) nboot else 0L,
        inference = inference,
        bootstrap_seed = bootstrap_seed,
        boot_weight = boot_weight,
        gps_tune = gps_tune,
        gps_seed = gps_seed,
        outcome_tune = outcome_tune,
        outcome_seed = outcome_seed,
        gps_params = gps_params,
        outcome_params = outcome_params,
        probability_bound = probability_bound,
        matching_scope = matching_scope,
        fold_assignment = if (is.null(fold_id)) fold_assignment else "supplied",
        alr_reference = analysis$coordinate_reference,
        level = level
      ),
      contrast = contrast,
      outcome_event_level = outcome_mapping$event_level,
      confidence_level = confidence_level,
      inference_mode = inference,
      inference = .bcgpsm_bin_inference_scope(inference, matching_scope)
    ),
    design = design
  )
  class(fit) <- c("bcgpsm_binary", class(fit))
  attr(fit, "binary") <- binary
  fit
}

.bcgpsm_bin_outcome_models <- c("logit", "gam", "rf", "gbm", "xgboost", "ranger",
                                "intercept", "unadjusted")

.bcgpsm_bin_inference_scope <- function(mode, scope = "pooled") {
  if (is.null(scope)) scope <- "pooled"
  if (identical(mode, "none")) return("Point estimates only; intervals were not requested.")
  if (identical(scope, "fold")) {
    return(switch(mode,
      multiplier = "Fold-centered multiplier intervals for the within-fold estimator (log scale for RR and OR); valid when the remaining matching bias is negligible.",
      wald = "Fold-centered delta-method intervals for the within-fold estimator (log scale for RR and OR); valid when the remaining matching bias is negligible."))
  }
  switch(mode,
         experimental_multiplier = "Experimental nominal pointwise intervals from centered multipliers on frozen arm contributions (log scale for RR and OR); bootstrap validity for pooled matching remains unestablished.",
         experimental_wald = "Experimental nominal pointwise delta-method intervals from frozen arm contributions (log scale for RR and OR); their sampling validity for pooled matching remains unestablished.")
}

.bcgpsm_bin_rhs <- function(formula, argument, allowed) {
  if (is.null(formula)) return(NULL)
  if (is.character(formula) && length(formula) == 1L) {
    formula <- tryCatch(stats::as.formula(formula), error = function(e) NULL)
  }
  if (!inherits(formula, "formula") || length(formula) != 2L) {
    stop(sprintf("`%s` must be a one-sided formula such as ~ x1 + x2 + x1:x2.", argument), call. = FALSE)
  }
  vars <- all.vars(formula)
  bad <- setdiff(vars, allowed)
  if (length(vars) == 0L || length(bad) > 0L) {
    stop(sprintf("`%s` may use only the covariate columns (%s)%s.", argument,
                 paste(allowed, collapse = ", "),
                 if (length(bad)) paste0("; not allowed: ", paste(bad, collapse = ", ")) else ""),
         call. = FALSE)
  }
  formula
}

.bcgpsm_bin_two_sided <- function(rhs, response) {
  stats::as.formula(call("~", as.name(response), rhs[[2L]]), env = environment(rhs))
}

.bcgpsm_bin_formula_gps <- function(train_df, eval_df, trt_var, gps_formula,
                                     gps_params, trt_lev, seed) {
  set.seed(seed)
  train_df[[trt_var]] <- factor(train_df[[trt_var]], levels = trt_lev)
  form <- .bcgpsm_bin_two_sided(gps_formula, trt_var)
  user <- if (is.list(gps_params) && is.list(gps_params$logit)) gps_params$logit else list()
  fit <- suppressWarnings(.bcgpsm_multinom(form, train_df, user))
  .bcgpsm_multinom_prob(fit, eval_df, trt_lev)
}

.bcgpsm_bin_tune_control <- function(tune_control) {
  .drgpsm_require_optional("caret", "outcome_tune=TRUE")
  if (!is.null(tune_control)) return(tune_control)
  caret::trainControl(method = "cv", number = 5, classProbs = TRUE,
                      summaryFunction = caret::mnLogLoss,
                      savePredictions = "final", allowParallel = FALSE)
}

.bcgpsm_bin_predict_outcomes <- function(df_train, df_test, f, trt_var, trt_lev, cov_vars,
                                          outcome_var, outcome_model, outcome_formula,
                                          outcome_params, outcome_tune, outcome_tune_control,
                                          outcome_tune_grids, outcome_seed) {
  K <- length(trt_lev)
  training_events <- training_nonevents <- integer(K)
  predictions <- matrix(NA_real_, K, nrow(df_test))
  fold_notes <- list()
  set.seed(outcome_seed + f)
  for (k in seq_len(K)) {
    df_k <- df_train[df_train[[trt_var]] == trt_lev[k], , drop = FALSE]
    training_events[k] <- as.integer(sum(df_k[[outcome_var]] == 1))
    training_nonevents[k] <- as.integer(sum(df_k[[outcome_var]] == 0))
    fitted_k <- .bcgpsm_bin_fit_outcome(
      model = outcome_model, df_train = df_k, df_test = df_test,
      outcome_var = outcome_var, cov_vars = cov_vars,
      outcome_formula = outcome_formula,
      params = .bcgpsm_model_params(outcome_params, outcome_model),
      tune = outcome_tune, tune_control = outcome_tune_control,
      tune_grids = outcome_tune_grids, seed = outcome_seed + f
    )
    pred_k <- as.numeric(fitted_k$pred)
    if (length(pred_k) != nrow(df_test) || any(!is.finite(pred_k))) {
      stop(sprintf("Fold %d, arm '%s': the outcome model returned invalid predictions.", f, trt_lev[k]),
           call. = FALSE)
    }
    predictions[k, ] <- pmin(pmax(pred_k, 0), 1)
    if (length(fitted_k$notes)) {
      fold_notes[[length(fold_notes) + 1L]] <- data.frame(
        fold = f, treatment = trt_lev[k], note = fitted_k$notes, stringsAsFactors = FALSE
      )
    }
  }
  list(predictions = predictions,
       diagnostics = list(events = training_events, nonevents = training_nonevents,
                          notes = fold_notes))
}

# Fit one arm's outcome model on `df_train` and return event probabilities for
# `df_test`, plus notes about degenerate fits or learner warnings.
.bcgpsm_bin_fit_outcome <- function(model, df_train, df_test, outcome_var, cov_vars,
                                    outcome_formula = NULL, params = NULL,
                                    tune = FALSE, tune_control = NULL,
                                    tune_grids = NULL, seed = 12345) {
  y <- as.numeric(df_train[[outcome_var]])
  n_test <- nrow(df_test)
  if (model == "unadjusted") return(list(pred = rep(0, n_test), notes = character()))
  if (model == "intercept") return(list(pred = rep(mean(y), n_test), notes = character()))
  if (length(unique(y)) < 2L) {
    return(list(pred = rep(mean(y), n_test),
                notes = sprintf("single-class training arm (all %s); arm event rate used",
                                if (all(y == 1)) "events" else "non-events")))
  }
  params <- if (is.list(params)) params else list()
  notes <- character()
  collect <- function(expr) {
    withCallingHandlers(expr, warning = function(w) {
      notes <<- c(notes, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  }

  pred <- switch(
    model,
    logit = {
      form <- .bcgpsm_bin_two_sided(outcome_formula %||% stats::reformulate(cov_vars), outcome_var)
      control <- do.call(stats::glm.control, params[intersect(names(params), c("epsilon", "maxit"))])
      fit <- collect(stats::glm(form, family = stats::binomial(), data = df_train, control = control))
      collect(stats::predict(fit, newdata = df_test, type = "response"))
    },
    gam = {
      .drgpsm_require_optional("mgcv", "outcome_model='gam'")
      gp <- utils::modifyList(list(df_max = 6L, method = "REML", min_unique_smooth = 5L), params)
      form <- .bcgpsm_gam_formula(df_train, outcome_var, cov_vars, gp)
      fit <- mgcv::gam(formula = form, family = stats::binomial(), data = df_train, method = gp$method)
      stats::predict(fit, newdata = df_test, type = "response")
    },
    rf = {
      .drgpsm_require_optional("randomForest", "outcome_model='rf'")
      df2 <- df_train
      df2[[outcome_var]] <- .bcgpsm_bin_one_zero(y)
      form <- stats::reformulate(cov_vars, response = outcome_var)
      if (isTRUE(tune)) {
        grid <- if (is.list(tune_grids) && !is.null(tune_grids$rf)) tune_grids$rf else
          data.frame(mtry = unique(pmax(1, floor(sqrt(length(cov_vars))) + c(-1, 0, 1))))
        fit <- caret::train(form, data = df2, method = "rf",
                            trControl = .bcgpsm_bin_tune_control(tune_control),
                            tuneGrid = .bcgpsm_validate_tunegrid("rf", grid),
                            metric = "logLoss", maximize = FALSE)
      } else {
        rp <- utils::modifyList(.bcgpsm_rf_defaults(), params)
        if (is.null(rp$mtry)) rp$mtry <- max(1L, floor(sqrt(length(cov_vars))))
        args <- c(list(formula = form, data = df2), rp)
        args <- args[!vapply(args, is.null, logical(1))]
        fit <- do.call(randomForest::randomForest, args)
      }
      .drgpsm_prob_one(stats::predict(fit, newdata = df_test, type = "prob"))
    },
    gbm = {
      .drgpsm_require_optional("gbm", "outcome_model='gbm'")
      form <- stats::reformulate(cov_vars, response = outcome_var)
      if (isTRUE(tune)) {
        df2 <- df_train
        df2[[outcome_var]] <- .bcgpsm_bin_one_zero(y)
        grid <- if (is.list(tune_grids) && !is.null(tune_grids$gbm)) tune_grids$gbm else
          expand.grid(n.trees = c(1500, 3000), interaction.depth = c(2, 3, 4),
                      shrinkage = c(0.01, 0.005), n.minobsinnode = c(5, 10))
        fit <- caret::train(form, data = df2, method = "gbm", distribution = "bernoulli",
                            trControl = .bcgpsm_bin_tune_control(tune_control),
                            tuneGrid = .bcgpsm_validate_tunegrid("gbm", grid),
                            metric = "logLoss", maximize = FALSE, verbose = FALSE)
        .drgpsm_prob_one(stats::predict(fit, newdata = df_test, type = "prob"))
      } else {
        gp <- utils::modifyList(.bcgpsm_gbm_defaults(), params)
        filtered <- .bcgpsm_filter_to_formals(gbm::gbm, gp)
        fit <- collect(do.call(gbm::gbm, c(list(formula = form, data = df_train,
                                                distribution = "bernoulli"), filtered)))
        best <- if (!is.null(gp$cv.folds) && gp$cv.folds > 1L) {
          gbm::gbm.perf(fit, method = "cv", plot.it = FALSE)
        } else gp$n.trees
        gbm::predict.gbm(fit, newdata = df_test, n.trees = max(1L, as.integer(best)),
                         type = "response")
      }
    },
    xgboost = {
      fit <- .drgpsm_fit_xgboost_outcome(df = df_train, x_names = cov_vars, y = y,
                                         is_binary = TRUE, params = params, seed = seed)
      .drgpsm_predict_xgboost_outcome(fit, newdata = df_test, x_names = cov_vars)
    },
    ranger = {
      df2 <- df_train
      df2[[outcome_var]] <- .bcgpsm_bin_one_zero(y)
      fit <- .drgpsm_fit_ranger_outcome(df = df2, x_names = cov_vars, outcome_var = outcome_var,
                                        is_binary = TRUE, params = params, seed = seed)
      .drgpsm_predict_ranger_outcome(fit, newdata = df_test)
    }
  )
  list(pred = as.numeric(pred), notes = unique(notes))
}

# Matching-weighted logistic fluctuation (one intercept per arm). The score
# sum_{T_i = t} w_ti (Y_i - expit(offset_i + eps)) is strictly decreasing in eps.
.bcgpsm_bin_target <- function(pred, y, trt_fac, weights, lev, bound) {
  K <- length(lev)
  m_star <- matrix(NA_real_, nrow = K, ncol = length(y), dimnames = list(lev, NULL))
  eps <- stats::setNames(rep(NA_real_, K), lev)
  status <- stats::setNames(rep("converged", K), lev)
  for (k in seq_len(K)) {
    idx <- which(trt_fac == lev[k])
    w <- weights[k, idx]
    yk <- y[idx]
    offset_all <- stats::qlogis(pmin(pmax(pred[k, ], bound), 1 - bound))
    offset <- offset_all[idx]
    if (sum(w * yk) <= 0) {
      eps[k] <- -Inf; m_star[k, ] <- 0; status[k] <- "no_events_in_arm"; next
    }
    if (sum(w * (1 - yk)) <= 0) {
      eps[k] <- Inf; m_star[k, ] <- 1; status[k] <- "all_events_in_arm"; next
    }
    score <- function(e) sum(w * (yk - stats::plogis(offset + e)))
    lower <- -1
    upper <- 1
    for (iter in seq_len(60L)) if (score(lower) <= 0) lower <- 2 * lower else break
    for (iter in seq_len(60L)) if (score(upper) >= 0) upper <- 2 * upper else break
    root <- stats::uniroot(score, c(lower, upper), tol = 1e-12, maxiter = 1000L)$root
    eps[k] <- root
    m_star[k, ] <- stats::plogis(offset_all + root)
  }
  list(predictions = m_star, epsilon = eps, status = status)
}
