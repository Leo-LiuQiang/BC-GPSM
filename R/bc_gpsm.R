#' Bias-corrected GPS matching estimator
#'
#' Implements the bias-corrected generalized propensity score (GPS) matching
#' estimator of the companion methodological manuscript: cross-fitted nuisance
#' models, nearest-neighbor matching within each evaluation fold on the
#' estimated log-ratio coordinates of the GPS, bias correction with out-of-fold
#' outcome models, and fold-centered multiplier intervals. GPS models include
#' multinomial logistic regression, GBM, GAM, XGBoost, and ranger. Flexible
#' learners require optional packages.
#'
#' @details
#' `BC.GPSM()` is the preferred entry point from version 0.1.0.9002.
#' `dr_gpsm()` is a fully compatible alias: both names refer to the same
#' function, with identical arguments, defaults, and computational behavior.
#' Saved fitted objects and calls using the earlier name remain supported.
#' Explicit calls retain the entry-point name in the stored call. A function
#' object passed to `do.call()` does not identify which alias supplied it;
#' those calls retain the compact legacy label `dr_gpsm`.
#'
#' Choose `outcome_model` explicitly. `"intercept"` uses each training arm's
#' mean separately within each fold; its augmentation need not cancel across
#' folds. `"unadjusted"` sets all outcome predictions to zero and gives plain
#' matching on the selected coordinates. `"none"` is a deprecated alias for
#' `"intercept"`, with a warning. Other choices fit covariate outcome models.
#'
#' **Estimator (default, `matching_scope = "fold"`).** The sample is split at
#' random into `folds` evaluation folds (two by default). For each fold, the
#' GPS and the treatment-specific outcome models are fitted on the other folds
#' and applied to the fold. Every observation is then matched only to
#' observations of the target arm in its own fold, by Euclidean distance on the
#' estimated log-ratio coordinates \eqn{\log(\hat e_t / \hat e_r)}, where
#' \eqn{r} is `alr_reference` (the last treatment level by default). Fitted
#' probabilities are floored at `1e-12` and renormalized; the coordinates are
#' neither capped nor scaled. Equal distances are resolved by the lowest row
#' index. The estimate averages the bias-corrected contributions over all
#' observations, which weights the fold estimates by fold size. This is the
#' estimator whose double robustness, multiplier bootstrap and bias-aware
#' interval the methodological manuscript establishes.
#'
#' **Inference.** By default (`inference = "multiplier"`), intervals are basic
#' (reverse-percentile) multiplier intervals at `level`: the contributions are
#' centered within folds and perturbed with independent Exp(1) - 1 multipliers
#' (or N(0, 1) with `boot_weight = "normal"`), holding the fitted models and the
#' matches fixed. They are asymptotically valid when the remaining matching
#' bias is negligible relative to sampling error, which requires an accurate
#' outcome model or a small matching remainder. [bias_aware_interval()] widens
#' them for a stated bound on that bias. Clustered and simultaneous inference
#' are unsupported.
#'
#' **Pooled matching (`matching_scope = "pooled"`).** This reproduces the
#' estimator of versions before 0.2.0: one match over the pooled out-of-fold
#' predictions, probabilities floored at `1e-6`, log-ratios relative to
#' `treatment_ref` capped at +/-10 and standardized, `RANN::nn2()` tie order,
#' and globally centered multipliers labeled experimental. The methodological
#' manuscript's results do not cover it. Results of earlier versions are
#' reproduced with `matching_scope = "pooled"`, `folds = 5`,
#' `fold_assignment = "stratified"` and `inference = "none"` (or
#' `"experimental_multiplier"` with `nboot = 500` for their intervals).
#' Residual calibration, multinomial weights, XGBoost, and ranger remain
#' experimental.
#'
#' Treatment, covariate, and outcome indices must identify distinct named
#' columns. Missing outcomes are rejected; rows missing treatment or covariates
#' are removed. Numeric binary outcomes use 0/1. Recognized binary factor labels
#' use the event label 1, yes, true, case, event, or one, paired with 0, no,
#' false, control, non-event, nonevent, or zero (case insensitive). This mapping
#' is applied before nuisance fitting and matching, regardless of factor order.
#' Encode other factor outcomes explicitly as numeric 0/1. Non-finite outcomes
#' are rejected. Each arm needs at least `match_ratio` potential donors.
#'
#' Random folds (the default) assign observations by a seeded permutation that
#' does not depend on the data, as the methodological manuscript assumes.
#' Stratified folds balance every arm across folds (the default before 0.2.0).
#' Generated folds require at least `folds` observations in every arm, every
#' training split must contain every arm, and with within-fold matching every
#' fold must contain at least `match_ratio` observations of every arm that has
#' recipients in it. Supplied folds need at least one retained evaluation
#' observation per fold. Learners may impose additional sample-size
#' requirements. Supplied labels refer to the original input rows.
#'
#' Caller RNG state is restored on return or error. Fold generation, nuisance
#' fitting, and multiplier draws use their recorded seeds. `bootstrap_seed = NULL`
#' explicitly continues the post-learner RNG stream for legacy reproduction;
#' its multiplier draws can depend on learner random-number consumption.
#' The default bootstrap seed isolates these draws. The legacy `hist = TRUE`
#' option fits a separate full-sample GPS display and emits a warning; use
#' [matching_diagnostics()] to inspect the retained out-of-fold design.
#'
#' With pooled matching, zero-variance GPS coordinates contribute zero distance
#' after scaling. Zero or near-constant coordinates, substantial duplicate donor
#' coordinates, and severe weight concentration produce operational warnings;
#' see [matching_diagnostics()]. Warnings are not statistical decision
#' thresholds, and their absence does not establish stability or adequate
#' overlap.
#'
#' @param data Data frame with treatment, covariates, and outcome variables
#' @param treatment Column index of the treatment variable
#' @param treatment_ref Reference treatment level for the reported contrasts.
#'   If \code{NULL}, the last observed treatment level is used. It is moved to
#'   the first factor level internally. With `matching_scope = "pooled"` it is
#'   also the denominator of the log-ratio coordinates.
#' @param covariate Numeric vector of covariate column indices
#' @param outcome Column index of the outcome variable
#' @param gps_model Choice of GPS model: 'logit', 'gbm', 'gam', 'xgboost', or
#'   'ranger'. All choices except 'logit' require optional packages.
#' @param outcome_model Required choice: 'intercept', 'unadjusted', 'lm', 'rf',
#'   'gbm', 'gam', 'xgboost', or 'ranger'. Deprecated 'none' aliases 'intercept'.
#' @param folds Number of cross-fitting folds (default 2). With within-fold
#'   matching each donor pool holds about n / `folds` observations, so the
#'   matching bias grows with `folds`; two is recommended.
#' @param nboot Number of multiplier draws (default 999); ignored when
#'   `inference = "none"`.
#' @param hist Logical; TRUE to save a diagnostic full-sample GPS histogram
#' @param hist_path File path (pdf/png/jpg) to save histogram if hist = TRUE
#' @param gps_params Optional named list of hyperparameters per GPS model
#' @param outcome_params Optional named list of hyperparameters per outcome model
#' @param match_on 'gps' (default) or 'covariates'
#' @param cov_distance For covariate matching: 'euclidean' or 'mahalanobis' (default 'mahalanobis')
#' @param standardize If TRUE, center/scale covariate features before matching (default FALSE)
#' @param match_ratio Integer >= 1; number of matches per unit per target group (default 1)
#' @param gps_tune Logical; if TRUE, enable optional caret tuning for GPS
#'   ('logit','gbm').
#' @param gps_tune_control Optional \code{caret::trainControl()} for GPS tuning; default is 5-fold CV
#' @param gps_tune_grids Optional named list of GPS tuning grids (e.g., \code{list(gbm = ..., logit = ...)})
#' @param gps_seed Integer seed for GPS tuning and fitting (default 12345)
#' @param outcome_tune Logical; if TRUE, enable optional caret tuning for outcome
#'   models ('rf','gbm').
#' @param outcome_tune_control Optional \code{caret::trainControl()} for outcome tuning
#' @param outcome_tune_grids Optional named list of outcome tuning grids (e.g., \code{list(rf = ..., gbm = ...)})
#' @param outcome_seed Integer seed for outcome tuning and fitting (default 12345)
#' @param fold_seed Integer seed for fold assignment (default 12345).
#' @param boot_weight Multiplier scheme: `"exp"` (default, Exp(1) - 1),
#'   `"normal"` (N(0, 1)), or `"multinom"` (centered multinomial counts; pooled
#'   matching only).
#' @param inference `"multiplier"` (default) computes fold-centered multiplier
#'   intervals at `level`; `"none"` returns point estimates only.
#'   `"experimental_multiplier"` requests the pre-0.2.0 globally centered
#'   intervals with pooled matching, and is treated as `"multiplier"` with
#'   within-fold matching. Intervals for pooled matching carry a warning.
#' @param bootstrap_seed Nonnegative integer multiplier seed (default 12345),
#'   or NULL to continue the post-learner stream for legacy reproduction.
#' @param fold_id Optional integer fold labels, one per original input row.
#'   Labels must be consecutive from 1. If supplied, the number of folds is
#'   inferred unless `folds` is also supplied, in which case they must agree.
#' @param two_step_calibration Logical; if TRUE, apply two-step residual
#'   calibration using ridge on GPS index V. Available only with
#'   `matching_scope = "pooled"`; it is not part of the within-fold estimator.
#' @param calib_shrinkage Numeric in \code{[0,1]}; shrinkage multiplier applied to the calibration step size gamma.
#' @param matching_scope `"fold"` (default) matches every observation only
#'   within its own evaluation fold, on unscaled log-ratio coordinates;
#'   `"pooled"` reproduces the pre-0.2.0 pooled matching. See Details.
#' @param fold_assignment `"random"` (default) or `"stratified"` (balances
#'   every arm across folds; the pre-0.2.0 default). Ignored when `fold_id` is
#'   supplied.
#' @param alr_reference Treatment level used as the denominator of the
#'   log-ratio matching coordinates with `matching_scope = "fold"`. `NULL`
#'   (default) uses the last observed treatment level. It defines the matching
#'   distance only; contrasts are reported against `treatment_ref`.
#' @param level Confidence level of the intervals (default 0.95).
#'
#' @return An object of class `bcgpsm`. It remains a list with the
#' backward-compatible components:
#' \describe{
#'   \item{estimate}{Named numeric vector of bias-corrected ATE estimates for each contrast.}
#'   \item{ci_lower}{Named lower interval bounds at `level`; NULL when `inference = "none"`.}
#'   \item{ci_upper}{Named upper interval bounds at `level`; NULL when `inference = "none"`.}
#' }
#' The object also records compact analysis metadata as an attribute and has
#' standard [print()], [summary()], [plot()], [coef()], [confint()], and
#' [nobs()] methods; see [bcgpsm-methods].
#' [matching_design()] retrieves the retained analysis rows, folds, nuisance
#' predictions, actual donor graph, distances, weights, and contributions.
#' [matching_diagnostics()] summarizes that design without refitting.
#'
#' @references Zhang, M., Liu, Q. and Liu, Y. (2026). Bias-corrected
#'   generalized propensity score matching with multiple treatment groups.
#'   Unpublished manuscript.
#' @seealso [bias_aware_interval()], [matching_design()], [BC.GPSM.binary()]
#' @export
#' @importFrom stats na.omit
#'
#' @examples
#' set.seed(1)
#' n <- 75
#' dat <- data.frame(
#'   trt = factor(rep(c("A", "B", "C"), each = 25)),
#'   x1 = rnorm(n),
#'   x2 = runif(n)
#' )
#' dat$y <- 1 + 0.4 * (dat$trt == "B") + 0.8 * (dat$trt == "C") +
#'   dat$x1 + rnorm(n, sd = 0.5)
#'
#' fit <- BC.GPSM(
#'   data = dat,
#'   treatment = 1,
#'   treatment_ref = "A",
#'   covariate = 2:3,
#'   outcome = 4,
#'   gps_model = "logit",
#'   outcome_model = "lm",
#'   folds = 2,
#'   nboot = 10
#' )
#'
#' fit$estimate
BC.GPSM <- function(data,
                    treatment,
                    treatment_ref = NULL,
                    covariate,
                    outcome,
                    gps_model = c("logit","gbm","gam","xgboost","ranger"),
                    outcome_model,
                    folds = 2,
                    fold_seed = 12345,
                    nboot = 999,
                    boot_weight = c("exp","normal","multinom"),
                    hist = FALSE,
                    hist_path = NULL,
                    gps_params = NULL,
                    outcome_params = NULL,
                    match_on = c("gps","covariates"),
                    cov_distance = c("mahalanobis","euclidean"),
                    standardize = FALSE,
                    match_ratio = 1L,
                    gps_tune = FALSE,
                    gps_tune_control = NULL,
                    gps_tune_grids = NULL,
                    gps_seed = 12345,
                    outcome_tune = FALSE,
                    outcome_tune_control = NULL,
                    outcome_tune_grids = NULL,
                    outcome_seed = 12345,
                    two_step_calibration = FALSE,
                    calib_shrinkage = 1,
                    inference = c("multiplier", "none", "experimental_multiplier"),
                    bootstrap_seed = 12345,
                    fold_id = NULL,
                    matching_scope = c("fold", "pooled"),
                    fold_assignment = c("random", "stratified"),
                    alr_reference = NULL,
                    level = 0.95) {

  restore_rng <- .bcgpsm_preserve_rng()
  on.exit(restore_rng(), add = TRUE)
  folds_supplied <- !missing(folds)
  if (missing(outcome_model)) {
    stop("Choose `outcome_model` explicitly: 'unadjusted', 'intercept', or a fitted outcome model.", call. = FALSE)
  }
  fit_call <- .bcgpsm_fit_call(match.call())
  .bcgpsm_validate_input(data, treatment, covariate, outcome)
  n_input <- nrow(data)

  gps_model     <- match.arg(gps_model)
  outcome_model <- match.arg(outcome_model, c("intercept", "unadjusted", "none", "lm", "rf", "gbm", "gam", "xgboost", "ranger"))
  if (outcome_model == "none") {
    warning("`outcome_model = 'none'` is deprecated; use 'intercept' for training-arm means or 'unadjusted' for zero augmentation.", call. = FALSE)
    outcome_model <- "intercept"
  }
  inference <- match.arg(inference)
  matching_scope <- match.arg(matching_scope)
  fold_assignment <- match.arg(fold_assignment)
  .bcgpsm_validate_level(level)
  if (inference == "experimental_multiplier" && matching_scope == "fold") {
    warning("`inference = 'experimental_multiplier'` refers to the pre-0.2.0 pooled intervals; within-fold matching uses `inference = 'multiplier'`.",
            call. = FALSE)
    inference <- "multiplier"
  }
  match_on      <- match.arg(match_on)
  cov_distance  <- match.arg(cov_distance)

  folds <- .bcgpsm_validate_folds(folds, folds_supplied, fold_id, n_input,
                                   fold_seed, gps_seed, outcome_seed, bootstrap_seed)
  nboot <- .bcgpsm_positive_integer(nboot, "nboot")
  match_ratio <- .bcgpsm_positive_integer(match_ratio, "match_ratio")

  boot_weight <- match.arg(boot_weight)
  if (matching_scope == "fold" && boot_weight == "multinom") {
    stop("Multinomial weights are not independent multipliers; use `boot_weight = 'exp'` or 'normal' with within-fold matching.",
         call. = FALSE)
  }
  if (!is.logical(two_step_calibration) || length(two_step_calibration) != 1L ||
      is.na(two_step_calibration)) {
    stop("`two_step_calibration` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(calib_shrinkage) || length(calib_shrinkage) != 1L ||
      is.na(calib_shrinkage) || !is.finite(calib_shrinkage) ||
      calib_shrinkage < 0 || calib_shrinkage > 1) {
    stop("`calib_shrinkage` must be one number between 0 and 1.", call. = FALSE)
  }

  outcome_var <- names(data)[outcome]
  missing_outcomes <- sum(is.na(data[[outcome_var]]))
  if (missing_outcomes > 0L) {
    suffix <- if (missing_outcomes == 1L) "value" else "values"
    stop(
      sprintf(
        "The `outcome` column '%s' contains %d missing %s. `BC.GPSM()` does not currently model missing outcomes; remove or impute them before fitting.",
        outcome_var, missing_outcomes, suffix
      ),
      call. = FALSE
    )
  }
  outcome_mapping <- .bcgpsm_outcome_numeric(data[[outcome_var]])
  data[[outcome_var]] <- outcome_mapping$values

  if (isTRUE(two_step_calibration) && outcome_model %in% c("intercept", "unadjusted")) {
    stop(
      "`two_step_calibration = TRUE` requires an outcome model; choose `outcome_model = 'lm'`, 'rf', 'gbm', 'gam', 'xgboost', or 'ranger'.",
      call. = FALSE
    )
  }
  if (isTRUE(two_step_calibration) && matching_scope == "fold") {
    stop("`two_step_calibration` is not part of the within-fold estimator; use `matching_scope = 'pooled'` to apply it.",
         call. = FALSE)
  }
  if (isTRUE(two_step_calibration)) {
    .drgpsm_require_optional("glmnet", "two_step_calibration=TRUE")
  }

  if (isTRUE(gps_tune) && is.null(gps_tune_control)) {
    gps_tune_control <- .bcgpsm_gps_control()
  }

  if (isTRUE(hist)) {
    if (is.null(hist_path)) stop("When hist=TRUE, please provide hist_path.")
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
      stop("Package 'ggplot2' is required when hist=TRUE.")
    }
    warning("`hist = TRUE` is a legacy full-sample GPS display, not the retained out-of-fold matching design; use matching_diagnostics() for fitted-design diagnostics.", call. = FALSE)
    dat_hist <- gps_pre_process(
      data = data,
      treatment = treatment,
      treatment_ref = treatment_ref,
      covariate = covariate,
      gps_model = gps_model,
      gps_params = gps_params,
      tune = gps_tune,
      tune_control = gps_tune_control,
      tune_grids = gps_tune_grids,
      seed = gps_seed,
      fit_gps = TRUE
    )
    p <- gps_histogram(dat_hist)
    ggplot2::ggsave(filename = hist_path, plot = p, width = 8, height = 8)
  }

  analysis <- .bcgpsm_analysis(
    data, treatment, treatment_ref, covariate, outcome, folds, fold_seed,
    fold_id, fold_assignment, matching_scope, match_ratio, alr_reference
  )
  contrast <- analysis$contrast
  within_fold <- matching_scope == "fold"
  vars <- analysis$variables
  is_binary <- identical(sort(unique(analysis$outcome)), c(0, 1))
  oof <- .bcgpsm_cross_fit(
    analysis, gps_model, gps_params, gps_tune, gps_tune_control, gps_tune_grids, gps_seed,
    predict_outcomes = function(train, eval, fold, raw) {
      pred <- .bcgpsm_predict_outcomes(
        train, eval, vars$treatment, analysis$levels, vars$covariates, vars$outcome,
        is_binary, outcome_model, outcome_params, outcome_tune, outcome_tune_control,
        outcome_tune_grids, outcome_seed, fold,
        calibration_coords = if (two_step_calibration) as.matrix(raw) else NULL,
        calib_shrinkage = calib_shrinkage
      )
      list(predictions = pred)
    }
  )
  g <- .bcgpsm_match(analysis, oof, treatment, outcome, covariate,
                     match_on, cov_distance, standardize, match_ratio)

  tau_all <- g$tau
  est <- rowMeans(tau_all)

  ci_lower <- ci_upper <- bootstrap_rng <- NULL
  if (inference != "none") {
    if (!within_fold) warning(.bcgpsm_inference_scope("experimental_multiplier", "pooled"), call. = FALSE)
    bootstrap_rng <- .bcgpsm_bootstrap_rng(bootstrap_seed)
    intervals <- if (within_fold) {
      .bcgpsm_fold_multiplier_intervals(tau_all, analysis$fold_id, nboot, boot_weight, level)
    } else {
      .bcgpsm_multiplier_intervals(tau_all, nboot, boot_weight, level)
    }
    ci_lower <- intervals$ci_lower
    ci_upper <- intervals$ci_upper
  }
  confidence_level <- if (inference == "none") NULL else level
  design <- .bcgpsm_design(
    analysis, oof, g, bootstrap_rng, if (inference == "none") 0L else nboot,
    boot_weight, bootstrap_seed, inference, confidence_level
  )

  .new_bcgpsm(
    estimate = stats::setNames(as.numeric(est), rownames(contrast)),
    ci_lower = if (is.null(ci_lower)) NULL else stats::setNames(as.numeric(ci_lower), rownames(contrast)),
    ci_upper = if (is.null(ci_upper)) NULL else stats::setNames(as.numeric(ci_upper), rownames(contrast)),
    metadata = list(
      call = fit_call,
      n_input = n_input,
      nobs = nrow(analysis$data),
      arm_counts = analysis$arm_counts,
      treatment_levels = analysis$levels,
      treatment_ref = analysis$treatment_ref,
      variables = vars,
      settings = list(
        gps_model = gps_model,
        outcome_model = outcome_model,
        folds = folds,
        fold_seed = fold_seed,
        fold_id_supplied = !is.null(fold_id),
        match_on = match_on,
        cov_distance = cov_distance,
        standardize = standardize,
        match_ratio = match_ratio,
        nboot = if (inference == "none") 0L else nboot,
        inference = inference,
        bootstrap_seed = bootstrap_seed,
        boot_weight = boot_weight,
        gps_tune = gps_tune,
        gps_seed = gps_seed,
        outcome_tune = outcome_tune,
        outcome_seed = outcome_seed,
        gps_params = gps_params,
        outcome_params = outcome_params,
        two_step_calibration = two_step_calibration,
        calib_shrinkage = calib_shrinkage,
        matching_scope = matching_scope,
        fold_assignment = if (is.null(fold_id)) fold_assignment else "supplied",
        alr_reference = analysis$coordinate_reference,
        level = level
      ),
      contrast = contrast,
      outcome_event_level = outcome_mapping$event_level,
      confidence_level = confidence_level,
      inference_mode = inference,
      inference = .bcgpsm_inference_scope(inference, matching_scope)
    ),
    design = design
  )
}

#' @rdname BC.GPSM
#' @export
dr_gpsm <- BC.GPSM
