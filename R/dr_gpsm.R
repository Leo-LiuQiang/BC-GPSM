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
  fold_id_input <- fold_id
  if (missing(outcome_model)) {
    stop("Choose `outcome_model` explicitly: 'unadjusted', 'intercept', or a fitted outcome model.", call. = FALSE)
  }
  fit_call <- match.call()
  # `do.call()` can embed the entire function and data object in `match.call()`.
  # Retain a readable, compact call; the analysis design is stored separately.
  call_head <- fit_call[[1L]]
  if (is.call(call_head) && length(call_head) == 3L &&
      is.symbol(call_head[[1L]]) && as.character(call_head[[1L]]) %in% c("::", ":::")) {
    call_head <- call_head[[3L]]
  }
  fit_call[[1L]] <- if (is.symbol(call_head) &&
    as.character(call_head) %in% c("BC.GPSM", "dr_gpsm")) call_head else quote(dr_gpsm)
  if (!is.symbol(fit_call$data)) fit_call$data <- quote(data)

  ## -- helpers --
  .merge_defaults <- function(defaults, user) {
    if (is.null(user)) return(defaults)
    stopifnot(is.list(user))
    for (nm in names(user)) defaults[[nm]] <- user[[nm]]
    defaults
  }
  .filter_to_formals <- function(fun, args) {
    keep <- intersect(names(args), names(formals(fun)))
    list(keep = args[keep], dropped = setdiff(names(args), keep))
  }
  get_outcome_user <- function(name) {
    if (is.null(outcome_params) || !is.list(outcome_params)) return(NULL)
    outcome_params[[name]]
  }
  `%||%` <- function(a,b) if (is.null(a)) b else a

  # separate caret defaults for classification vs regression
  .default_tc_cls <- function(summary = c("multi","two")) {
    .drgpsm_require_optional("caret", "model tuning")
    summary <- match.arg(summary)
    caret::trainControl(
      method = "cv", number = 5,
      classProbs = TRUE,
      summaryFunction = switch(summary,
                               multi = caret::multiClassSummary,
                               two   = caret::twoClassSummary
      ),
      savePredictions = "final",
      allowParallel   = FALSE
    )
  }

  .default_tc_reg <- function() {
    .drgpsm_require_optional("caret", "model tuning")
    caret::trainControl(
      method = "cv", number = 5,
      classProbs = FALSE,
      summaryFunction = caret::defaultSummary, # RMSE/RSquared/MAE
      savePredictions = "final",
      allowParallel   = FALSE
    )
  }

  .validate_tunegrid <- function(method, grid) {
    .drgpsm_require_optional("caret", "model tuning")
    mi_all <- caret::getModelInfo(method)
    if (length(mi_all) == 0L || is.null(mi_all[[method]])) {
      stop(sprintf("caret method '%s' not found in getModelInfo()", method))
    }
    expected <- mi_all[[method]]$parameters$parameter
    if (!is.data.frame(grid) || !setequal(colnames(grid), expected)) {
      stop(sprintf('Invalid tuneGrid for method "%s"; please use getModelInfo("%s")[[1]]$parameters to build the proper tuning grid',
                   method, method))
    }
    invisible(TRUE)
  }

  # coercion: enforce binary outcome as factor(one/zero), with "one" as event (first level)
  .coerce_binary_outcome <- function(df, outcome_var) {
    yy <- df[[outcome_var]]
    yy_chr <- as.character(yy)

    low <- tolower(yy_chr)
    yy_chr <- ifelse(low %in% c("1","yes","true","case","event","one"), "one",
                     ifelse(low %in% c("0","no","false","control","non-event","nonevent","zero"), "zero", yy_chr))

    if (!all(stats::na.omit(yy_chr) %in% c("one","zero"))) {
      yy_num <- suppressWarnings(as.numeric(yy_chr))
      if (all(stats::na.omit(yy_num) %in% c(0,1))) {
        yy_chr <- ifelse(yy_num == 1, "one", "zero")
      } else {
        stop("Binary outcome detected, but cannot coerce outcome values to {0,1} or {one,zero}.")
      }
    }

    df[[outcome_var]] <- factor(yy_chr, levels = c("one","zero"))
    df
  }

  .coerce_binary_outcome01 <- function(df, outcome_var) {
    yy <- df[[outcome_var]]
    yy_chr <- as.character(yy)
    low <- tolower(yy_chr)
    yy_chr <- ifelse(low %in% c("1","yes","true","case","event","one"), "1",
                     ifelse(low %in% c("0","no","false","control","non-event","nonevent","zero"), "0", yy_chr))
    yy_num <- suppressWarnings(as.numeric(yy_chr))
    if (!all(stats::na.omit(yy_num) %in% c(0,1))) {
      stop("Binary outcome detected, but cannot coerce to numeric {0,1} for gbm.")
    }
    df[[outcome_var]] <- yy_num
    df
  }

  .safe_prob_one <- function(prob_mat) {
    prob_mat <- as.data.frame(prob_mat)

    if ("one" %in% colnames(prob_mat)) {
      return(as.numeric(prob_mat[["one"]]))
    }

    if (ncol(prob_mat) == 2L) {
      # fallback: prefer column 2 (often event prob); but "one" should exist if we coerced correctly
      return(as.numeric(prob_mat[[2L]]))
    }

    stop("predict(..., type='prob') returned no column named 'one' and not a 2-class matrix.")
  }


  .y_to_01 <- function(yvec, is_binary) {
    if (!is_binary) return(as.numeric(yvec))
    if (is.factor(yvec)) {
      # you coerced binary outcome to levels c("one","zero") in your tuning helpers
      return(as.numeric(yvec == levels(yvec)[1L]))  # first level as event
    }
    # numeric 0/1 already
    as.numeric(yvec)
  }

  .is_whole_number <- function(x) {
    is.numeric(x) && length(x) == 1L && !is.na(x) && is.finite(x) &&
      x == floor(x)
  }

  .validate_column_index <- function(index, argument, multiple = FALSE) {
    valid_length <- if (multiple) length(index) >= 1L else length(index) == 1L
    if (!is.numeric(index) || !valid_length || anyNA(index) ||
        any(!is.finite(index)) || any(index != floor(index))) {
      expected <- if (multiple) "one or more integer column indices" else "one integer column index"
      stop(sprintf("`%s` must contain %s.", argument, expected), call. = FALSE)
    }
    if (any(index < 1L | index > ncol(data))) {
      stop(
        sprintf(
          "`%s` contains a column index outside 1:%d. Check the column positions in `data`.",
          argument, ncol(data)
        ),
        call. = FALSE
      )
    }
    invisible(TRUE)
  }

  ## -- args and preprocessing --
  # The caller's foreach backend is left registered. The package's default
  # caret controls set allowParallel = FALSE, so tuning stays serial unless a
  # user-supplied control allows parallel resampling.
  if (!is.data.frame(data)) {
    stop("`data` must be a data.frame.", call. = FALSE)
  }
  if (nrow(data) == 0L || ncol(data) == 0L) {
    stop("`data` must contain at least one row and one column.", call. = FALSE)
  }
  n_input <- nrow(data)
  if (is.null(names(data)) || any(!nzchar(names(data))) || anyDuplicated(names(data))) {
    stop("Every column in `data` must have a unique, non-empty name.", call. = FALSE)
  }
  .validate_column_index(treatment, "treatment")
  .validate_column_index(covariate, "covariate", multiple = TRUE)
  .validate_column_index(outcome, "outcome")
  if (anyDuplicated(covariate)) {
    stop("`covariate` must not contain duplicate column indices.", call. = FALSE)
  }
  if (treatment %in% covariate || outcome %in% covariate || treatment == outcome) {
    stop(
      "`treatment`, `covariate`, and `outcome` must refer to distinct columns.",
      call. = FALSE
    )
  }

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

  if (!.is_whole_number(folds) || folds < 2L) {
    stop("`folds` must be a single integer greater than or equal to 2.", call. = FALSE)
  }
  folds <- as.integer(folds)
  if (!is.null(fold_id_input)) {
    if (!is.numeric(fold_id_input) || length(fold_id_input) != nrow(data) ||
        anyNA(fold_id_input) || any(!is.finite(fold_id_input)) ||
        any(fold_id_input != floor(fold_id_input)) || any(fold_id_input < 1L) ||
        any(fold_id_input > nrow(data))) {
      stop("`fold_id` must contain one positive integer fold label per original input row.", call. = FALSE)
    }
    supplied_nfolds <- max(fold_id_input)
    if (supplied_nfolds < 2L || !identical(sort(unique(as.integer(fold_id_input))), seq_len(supplied_nfolds))) {
      stop("`fold_id` labels must be consecutive integers from 1 to at least 2.", call. = FALSE)
    }
    if (folds_supplied && folds != supplied_nfolds) {
      stop("Explicit `folds` must agree with the number of `fold_id` labels.", call. = FALSE)
    }
    folds <- as.integer(supplied_nfolds)
  }
  .bcgpsm_validate_seed(fold_seed, "fold_seed")
  .bcgpsm_validate_seed(gps_seed, "gps_seed", offset = folds)
  .bcgpsm_validate_seed(outcome_seed, "outcome_seed", offset = folds)
  .bcgpsm_validate_seed(bootstrap_seed, "bootstrap_seed", allow_null = TRUE)
  if (!.is_whole_number(nboot) || nboot < 1L) {
    stop("`nboot` must be a single integer greater than or equal to 1.", call. = FALSE)
  }
  nboot <- as.integer(nboot)
  if (!.is_whole_number(match_ratio) || match_ratio < 1L) {
    stop("`match_ratio` must be a single integer greater than or equal to 1.", call. = FALSE)
  }
  match_ratio <- as.integer(match_ratio)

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

  outcome_var_input <- names(data)[outcome]
  missing_outcomes <- sum(is.na(data[[outcome_var_input]]))
  if (missing_outcomes > 0L) {
    suffix <- if (missing_outcomes == 1L) "value" else "values"
    stop(
      sprintf(
        "The `outcome` column '%s' contains %d missing %s. `BC.GPSM()` does not currently model missing outcomes; remove or impute them before fitting.",
        outcome_var_input, missing_outcomes, suffix
      ),
      call. = FALSE
    )
  }
  outcome_mapping <- .bcgpsm_outcome_numeric(data[[outcome_var_input]])
  data[[outcome_var_input]] <- outcome_mapping$values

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

  gps_tune_control_use <- gps_tune_control
  if (isTRUE(gps_tune) && is.null(gps_tune_control_use)) {
    gps_tune_control_use <- .default_tc_cls("multi")
  }

  dat_processed <- gps_pre_process(
    data = data,
    treatment = treatment,
    treatment_ref = treatment_ref,
    covariate = covariate,
    gps_model = gps_model,
    gps_params = gps_params,
    tune = gps_tune,
    tune_control = gps_tune_control_use,
    tune_grids = gps_tune_grids,
    seed = gps_seed,
    fit_gps = FALSE
  )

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
      tune_control = gps_tune_control_use,
      tune_grids = gps_tune_grids,
      seed = gps_seed,
      fit_gps = TRUE
    )
    p <- gps_histogram(dat_hist)
    ggplot2::ggsave(filename = hist_path, plot = p, width = 8, height = 8)
  }

  trt_var  <- names(data)[treatment]
  trt_lev  <- levels(dat_processed[[trt_var]])
  if (is.null(treatment_ref)) treatment_ref <- trt_lev[1L]
  contrast <- build_contrast(trt_lev, ref = treatment_ref)

  # ensure reference level aligns with trt_lev[1]
  if (trt_lev[1] != treatment_ref) {
    stop(sprintf(
      "Internal: treatment_ref='%s' is not the first level after preprocessing (first='%s').",
      treatment_ref, trt_lev[1]
    ))
  }

  n <- nrow(dat_processed)
  retained_rows <- which(stats::complete.cases(data[, unique(c(treatment, covariate)), drop = FALSE]))
  stopifnot(length(retained_rows) == n)

  # Log-ratio reference for within-fold matching: the last level of the
  # original treatment factor unless supplied; it does not follow treatment_ref.
  original_levels <- levels(factor(data[[trt_var]][retained_rows]))
  if (is.null(alr_reference)) alr_reference <- original_levels[length(original_levels)]
  if (!is.character(alr_reference) && !is.factor(alr_reference)) alr_reference <- as.character(alr_reference)
  alr_reference <- as.character(alr_reference)
  if (length(alr_reference) != 1L || !alr_reference %in% trt_lev) {
    stop("`alr_reference` must be one observed treatment level.", call. = FALSE)
  }
  coordinate_levels <- if (matching_scope == "fold") setdiff(trt_lev, alr_reference) else trt_lev[-1L]
  coordinate_reference <- if (matching_scope == "fold") alr_reference else trt_lev[1L]

  arm_counts <- table(dat_processed[[trt_var]])
  if (is.null(fold_id_input) && any(arm_counts < folds)) {
    bad_arm <- names(arm_counts)[which(arm_counts < folds)[1L]]
    bad_n <- unname(arm_counts[[bad_arm]])
    suffix <- if (bad_n == 1L) "observation" else "observations"
    stop(
      sprintf(
        "Cannot create reliable cross-fitting folds: treatment arm '%s' has %d %s, but `folds = %d`. Each treatment arm needs at least `folds` observations. Reduce `folds`, combine or remove the rare arm, or use more data.",
        bad_arm, bad_n, suffix, folds
      ),
      call. = FALSE
    )
  }
  if (any(arm_counts < match_ratio)) {
    bad_arm <- names(arm_counts)[which(arm_counts < match_ratio)[1L]]
    bad_n <- unname(arm_counts[[bad_arm]])
    stop(
      sprintf(
        "Treatment arm '%s' has %d observations, fewer than `match_ratio = %d`. Reduce `match_ratio` or use more observations in that arm.",
        bad_arm, bad_n, match_ratio
      ),
      call. = FALSE
    )
  }

  make_folds <- function(fac, K) {
    stopifnot(is.factor(fac))
    inds  <- split(seq_along(fac), fac)
    folds <- vector("list", K)
    for (ids in inds) {
      ids <- sample(ids)
      sp  <- split(ids, rep(1:K, length.out = length(ids)))
      for (f in seq_len(K)) folds[[f]] <- c(folds[[f]], sp[[f]])
    }
    lapply(folds, sort)
  }
  trt_fac  <- dat_processed[[trt_var]]
  if (is.null(fold_id_input)) {
    set.seed(fold_seed)
    if (fold_assignment == "stratified") {
      folds_id <- make_folds(trt_fac, folds)
      fold_id <- integer(n)
      for (f in seq_along(folds_id)) fold_id[folds_id[[f]]] <- f
    } else {
      # Random assignment independent of the data (methodological manuscript).
      fold_id <- sample(rep(seq_len(folds), length.out = n))
      folds_id <- lapply(seq_len(folds), function(f) which(fold_id == f))
      for (f in seq_len(folds)) {
        if (any(table(factor(trt_fac[fold_id != f], levels = trt_lev)) == 0L)) {
          stop(sprintf("Random fold %d leaves a treatment arm without training observations; use `fold_assignment = 'stratified'`, fewer folds, or another `fold_seed`.", f),
               call. = FALSE)
        }
      }
    }
  } else {
    fold_id <- as.integer(fold_id_input[retained_rows])
    folds_id <- lapply(seq_len(folds), function(f) which(fold_id == f))
    if (any(lengths(folds_id) == 0L)) {
      stop("Every supplied fold must retain at least one complete analysis row.", call. = FALSE)
    }
    for (f in seq_len(folds)) {
      if (any(table(factor(trt_fac[fold_id != f], levels = trt_lev)) == 0L)) {
        stop(sprintf("Fold %d: every treatment arm must have at least one training observation.", f), call. = FALSE)
      }
    }
  }

  ## -- map original variable names to column indices in dat_processed --
  cov_vars    <- names(data)[covariate]
  outcome_var <- names(data)[outcome]

  treat_col_dp   <- match(trt_var, names(dat_processed))
  outcome_col_dp <- match(outcome_var, names(dat_processed))
  cov_cols_dp    <- match(cov_vars, names(dat_processed))

  if (is.na(treat_col_dp))   stop("Internal error: treatment column not found in dat_processed.")
  if (is.na(outcome_col_dp)) stop("Internal error: outcome column not found in dat_processed.")
  if (any(is.na(cov_cols_dp))) stop("Internal error: some covariate columns not found in dat_processed.")

  y <- dat_processed[[outcome_var]]
  is_binary <- {
    if (is.factor(y)) nlevels(y) == 2L else {
      u <- unique(stats::na.omit(y)); length(u) == 2L && all(sort(u) %in% c(0,1))
    }
  }

  ## -- containers for full-sample OOF nuisances --
  K <- length(trt_lev)

  # OOF GPS index used for matching: n x (K-1), relative to coordinate_reference
  loggps_oof <- matrix(NA_real_, nrow = n, ncol = K - 1L)
  colnames(loggps_oof) <- paste0("loggps_", coordinate_levels)
  eps_ps <- if (matching_scope == "fold") 1e-12 else 1e-6
  log_cap <- if (matching_scope == "fold") Inf else 10
  loggps_raw_oof <- loggps_oof
  probabilities_oof <- matrix(NA_real_, nrow = n, ncol = K,
                              dimnames = list(NULL, trt_lev))
  probabilities_raw_oof <- probabilities_oof

  # OOF outcome regression predictions: K x n
  pred_oof <- matrix(NA_real_, nrow = K, ncol = n,
                     dimnames = list(trt_lev, NULL))

  ## -- cross-fitting loop --
  for (f in seq_along(folds_id)) {
    test  <- folds_id[[f]]
    train <- setdiff(seq_len(n), test)

    ## ---- fold-specific OOF GPS / outcome nuisance estimation on eval fold ----
    df_train <- dat_processed[train, , drop = FALSE]
    df_test  <- dat_processed[test,  , drop = FALSE]

    tab_tr <- table(factor(df_train[[trt_var]], levels = trt_lev))
    if (any(tab_tr == 0L)) stop(sprintf("Fold %d: some treatment has 0 training samples.", f))

    ps_out <- pmatch_fit_ps_fold(
      train_df = df_train,
      eval_df  = df_test,
      t_name   = trt_var,
      x_names  = cov_vars,
      model    = gps_model,
      tune     = gps_tune,
      tune_control = gps_tune_control_use,
      tune_grid    = gps_tune_grids,
      gps_params   = gps_params,
      tr_levels    = trt_lev,
      seed         = gps_seed + f
    )
    e_hat_eval <- ps_out$e_hat_eval
    probabilities_raw_oof[test, ] <- e_hat_eval

    # normalize + build log-ratio coordinates relative to coordinate_reference
    # (alr_reference for within-fold matching; treatment_ref for pooled matching)
    e_hat_eval <- pmax(e_hat_eval, eps_ps)
    e_hat_eval <- e_hat_eval / rowSums(e_hat_eval)

    loggps_raw <- log(e_hat_eval[, coordinate_levels, drop = FALSE] /
                        e_hat_eval[, coordinate_reference])

    # pooled matching caps the coordinates; within-fold matching does not
    loggps_match <- if (is.finite(log_cap)) pmin(pmax(loggps_raw, -log_cap), log_cap) else loggps_raw
    probabilities_oof[test, ] <- e_hat_eval
    loggps_raw_oof[test, ] <- loggps_raw

    # for two-step: use raw V (NOT capped)
    V_hat_eval <- if (isTRUE(two_step_calibration) && !outcome_model %in% c("intercept", "unadjusted")) as.matrix(loggps_raw) else NULL

    # Always define pred_test (K x n_test), including zero augmentation for unadjusted matching
    pred_test <- matrix(0, nrow = length(trt_lev), ncol = nrow(df_test))

    if (outcome_model == "intercept") {
      y_train_num_all <- .y_to_01(df_train[[outcome_var]], is_binary)
      for (k in seq_along(trt_lev)) {
        idx_k <- which(df_train[[trt_var]] == trt_lev[k])
        mk <- mean(y_train_num_all[idx_k])
        pred_test[k, ] <- mk
      }
    } else if (outcome_model != "unadjusted") {

      set.seed(outcome_seed + f)

      fit_fun <-
        switch(outcome_model,
               lm = {
                 function(df) stats::lm(stats::reformulate(cov_vars, response = outcome_var), data = df)
               },

               rf = {
                 if (isTRUE(outcome_tune)) {

                   tc <- if (!is_binary) outcome_tune_control %||% .default_tc_reg()
                   else                  outcome_tune_control %||% .default_tc_cls("two")

                   .drgpsm_require_optional("caret", "outcome_tune=TRUE")
                   .drgpsm_require_optional("randomForest", "outcome_model='rf'")
                   if (is_binary) .drgpsm_require_optional("pROC", "binary outcome tuning")

                   grid <- NULL
                   if (!is.null(outcome_tune_grids) && !is.null(outcome_tune_grids$rf)) {
                     grid <- outcome_tune_grids$rf
                     .validate_tunegrid("rf", grid)
                   } else {
                     grid <- expand.grid(mtry = pmax(1, floor(sqrt(length(cov_vars))) + c(-1, 0, 1)))
                     .validate_tunegrid("rf", grid)
                   }

                   function(df) {
                     df2 <- df
                     if (is_binary) df2 <- .coerce_binary_outcome(df2, outcome_var)
                     form <- stats::reformulate(cov_vars, response = outcome_var)

                     caret::train(
                       form, data = df2,
                       method    = "rf",
                       trControl = tc,
                       tuneGrid  = grid,
                       metric    = if (is_binary) "ROC" else "RMSE"
                     )
                   }

                 } else {

                   rf_def <- rf_def <- list(
                     ntree = 2000L,
                     mtry = NULL,
                     nodesize = 5L,
                     sampsize = NULL
                   )
                   rf_par <- .merge_defaults(rf_def, get_outcome_user("rf"))

                   function(df) {
                     .drgpsm_require_optional("randomForest", "outcome_model='rf'")

                     df2 <- df
                     if (is_binary) df2 <- .coerce_binary_outcome(df2, outcome_var)

                     form <- stats::reformulate(cov_vars, response = outcome_var)

                     p <- length(cov_vars)
                     n <- nrow(df2)

                     if (is.null(rf_par$mtry)) {
                       rf_par$mtry <- if (is_binary) max(1L, floor(sqrt(p))) else max(1L, floor(p / 3))
                     }

                     args <- c(list(formula = form, data = df2), rf_par)

                     args <- args[!vapply(args, is.null, logical(1))]

                     do.call(randomForest::randomForest, args)
                   }
                 }
               },

               gbm = {
                 if (isTRUE(outcome_tune)) {

                   tc <- if (!is_binary) outcome_tune_control %||% .default_tc_reg()
                   else                  outcome_tune_control %||% .default_tc_cls("two")

                   .drgpsm_require_optional("caret", "outcome_tune=TRUE")
                   .drgpsm_require_optional("gbm", "outcome_model='gbm'")
                   if (is_binary) .drgpsm_require_optional("pROC", "binary outcome tuning")

                   grid <- NULL
                   if (!is.null(outcome_tune_grids) && !is.null(outcome_tune_grids$gbm)) {
                     grid <- outcome_tune_grids$gbm
                     .validate_tunegrid("gbm", grid)
                   } else {
                     grid <- expand.grid(
                       n.trees = c(1500, 3000),
                       interaction.depth = c(2, 3, 4),
                       shrinkage = c(0.01, 0.005),
                       n.minobsinnode = c(5, 10)
                     )
                     .validate_tunegrid("gbm", grid)
                   }

                   function(df) {
                     df2 <- df
                     if (is_binary) df2 <- .coerce_binary_outcome(df2, outcome_var)

                     form <- stats::reformulate(cov_vars, response = outcome_var)

                     caret::train(
                       form, data = df2,
                       method       = "gbm",
                       distribution = if (is_binary) "bernoulli" else "gaussian",
                       metric       = if (is_binary) "ROC" else "RMSE",
                       trControl    = tc,
                       tuneGrid     = grid,
                       verbose      = FALSE
                     )
                   }

                 } else {

                   # n.cores = 1L keeps gbm's cross-validation serial; with
                   # n.cores = NULL gbm starts a cluster of all detected cores
                   # for every fit. Override through outcome_params$gbm.
                   gbm_def <- list(
                     n.trees = 3000L,
                     interaction.depth = 3L,
                     shrinkage = 0.01,
                     cv.folds = 5L,
                     n.minobsinnode = 10L,
                     n.cores = 1L,
                     verbose = FALSE
                   )
                   gbm_par <- .merge_defaults(gbm_def, get_outcome_user("gbm"))

                   function(df) {
                     .drgpsm_require_optional("gbm", "outcome_model='gbm'")

                     df2 <- df
                     if (is_binary) df2 <- .coerce_binary_outcome01(df2, outcome_var)

                     form  <- stats::reformulate(cov_vars, response = outcome_var)
                     distn <- if (is_binary) "bernoulli" else "gaussian"

                     filt <- .filter_to_formals(gbm::gbm, gbm_par)

                     do.call(
                       gbm::gbm,
                       c(list(formula = form, data = df2, distribution = distn), filt$keep)
                     )
                   }
                 }
               },

               xgboost = {
                 if (isTRUE(outcome_tune)) {
                   stop("Outcome tuning is not currently implemented for outcome_model='xgboost'; pass settings through outcome_params$xgboost instead.")
                 }
                 xgb_par <- .merge_defaults(
                   .drgpsm_xgboost_outcome_defaults(is_binary, outcome_seed + f),
                   get_outcome_user("xgboost")
                 )

                 function(df) {
                   y_train <- .y_to_01(df[[outcome_var]], is_binary)
                   .drgpsm_fit_xgboost_outcome(
                     df = df,
                     x_names = cov_vars,
                     y = y_train,
                     is_binary = is_binary,
                     params = xgb_par,
                     seed = outcome_seed + f
                   )
                 }
               },

               ranger = {
                 if (isTRUE(outcome_tune)) {
                   stop("Outcome tuning is not currently implemented for outcome_model='ranger'; pass settings through outcome_params$ranger instead.")
                 }
                 ranger_par <- .merge_defaults(
                   .drgpsm_ranger_outcome_defaults(length(cov_vars), is_binary, outcome_seed + f),
                   get_outcome_user("ranger")
                 )

                 function(df) {
                   df2 <- df
                   if (is_binary) df2 <- .coerce_binary_outcome(df2, outcome_var)
                   .drgpsm_fit_ranger_outcome(
                     df = df2,
                     x_names = cov_vars,
                     outcome_var = outcome_var,
                     is_binary = is_binary,
                     params = ranger_par,
                     seed = outcome_seed + f
                   )
                 }
               },

               gam = {
                 .drgpsm_require_optional("mgcv", "outcome_model='gam'")
                 gam_def <- list(df_max = 6L, family = NULL, method = "REML", min_unique_smooth = 5L)
                 gam_par <- .merge_defaults(gam_def, get_outcome_user("gam"))

                 fam_use <- if (!is.null(gam_par$family)) gam_par$family else
                   if (is_binary) stats::binomial() else stats::gaussian()

                 function(df) {
                   rhs_terms <- vapply(cov_vars, function(v) {
                     x <- df[[v]]
                     if (!is.numeric(x)) return(v)
                     u <- length(unique(stats::na.omit(x)))
                     if (u < gam_par$min_unique_smooth) return(v)
                     k_use <- min(as.integer(gam_par$df_max), as.integer(u - 1L))
                     k_use <- max(3L, k_use)
                     sprintf("s(%s, k=%d)", v, k_use)
                   }, character(1))

                   form <- stats::as.formula(paste(outcome_var, "~", paste(rhs_terms, collapse = " + ")))
                   mgcv::gam(formula = form, family = fam_use, data = df, method = gam_par$method)
                 }
               }
        )

      # 1) Fit within-treatment outcome models; predict on df_test only
      for (k in seq_along(trt_lev)) {

        df_k <- df_train[df_train[[trt_var]] == trt_lev[k], , drop = FALSE]
        if (nrow(df_k) == 0L) {
          stop(sprintf("Fold %d: no training observations for treatment '%s'. Increase folds or check sample size per arm.",
                       f, trt_lev[k]))
        }

        fit_k <- fit_fun(df_k)

        # ---- predict on df_test (existing) ----
        if (outcome_model %in% c("rf","gbm") && isTRUE(outcome_tune)) {

          if (is_binary) {
            prob_mat <- stats::predict(fit_k, newdata = df_test, type = "prob")
            p <- .safe_prob_one(prob_mat)
          } else {
            p <- as.numeric(stats::predict(fit_k, newdata = df_test, type = "raw"))
          }
          pred_test[k, ] <- as.numeric(p)

        } else if (outcome_model == "gbm") {

          ntrees <- if (!is.null(fit_k$cv.folds) && fit_k$cv.folds > 0L) {
            gbm::gbm.perf(fit_k, method = "cv", plot.it = FALSE)
          } else fit_k$n.trees

          pred_test[k, ] <- as.numeric(gbm::predict.gbm(fit_k, newdata = df_test,
                                                        n.trees = ntrees, type = "response"))

        } else if (outcome_model == "xgboost") {

          pred_test[k, ] <- .drgpsm_predict_xgboost_outcome(
            fit_k,
            newdata = df_test,
            x_names = cov_vars
          )

        } else if (outcome_model == "lm") {

          pred_test[k, ] <- as.numeric(stats::predict(fit_k, newdata = df_test, type = "response"))

        } else if (outcome_model == "rf") {

          if (is_binary) {
            prob_mat <- stats::predict(fit_k, newdata = df_test, type = "prob")
            pred_test[k, ] <- as.numeric(.safe_prob_one(prob_mat))

          } else {
            pred_test[k, ] <- as.numeric(stats::predict(fit_k, newdata = df_test, type = "response"))
          }

        } else if (outcome_model == "ranger") {

          pred_test[k, ] <- .drgpsm_predict_ranger_outcome(fit_k, newdata = df_test)

        } else if (outcome_model == "gam") {

          pred_test[k, ] <- as.numeric(stats::predict(fit_k, newdata = df_test, type = "response"))
        }
      }

      # 2) Two-step residual calibration (optional, note-style):
      #    For each arm t, fit ridge on eval-fold treated residuals R = Y - m_t(X),
      #    using V_hat (GPS index) as features, then update a_{t,i} = m_t(X_i) + s * r_t(V_i)
      #    for ALL i in the eval fold (s = calib_shrinkage).
      #
      #    Update: default lambda choice = lambda.1se (more stable),
      #            calib_shrinkage default handled by function signature (now 1),
      #            allow fixed lambda via outcome_params$two_step$lambda (numeric).
      if (isTRUE(two_step_calibration)) {

        y_test_num <- .y_to_01(df_test[[outcome_var]], is_binary)

        if (is.null(V_hat_eval)) stop("Internal error: V_hat_eval not prepared.")

        # ---- read optional two-step options from outcome_params (no interface change) ----
        two_step_user <- NULL
        if (!is.null(outcome_params) && is.list(outcome_params)) {
          # accept a few possible keys for robustness
          if (!is.null(outcome_params$two_step)) two_step_user <- outcome_params$two_step
          if (is.null(two_step_user) && !is.null(outcome_params$calibration)) two_step_user <- outcome_params$calibration
          if (is.null(two_step_user) && !is.null(outcome_params$two_step_calibration)) two_step_user <- outcome_params$two_step_calibration
        }
        if (!is.null(two_step_user)) stopifnot(is.list(two_step_user))

        # optional: fixed lambda numeric, or rule "lambda.1se"/"lambda.min"
        lambda_fixed <- if (!is.null(two_step_user$lambda)) two_step_user$lambda else NULL
        lambda_rule  <- if (!is.null(two_step_user$lambda_rule)) two_step_user$lambda_rule else "lambda.1se"
        lambda_rule  <- match.arg(lambda_rule, choices = c("lambda.1se","lambda.min"))

        # optional CV controls
        cv_nfolds <- if (!is.null(two_step_user$nfolds)) as.integer(two_step_user$nfolds) else 5L
        if (!is.finite(cv_nfolds) || cv_nfolds < 2L) cv_nfolds <- 5L

        for (k in seq_along(trt_lev)) {

          idx_eval_t <- which(df_test[[trt_var]] == trt_lev[k])
          # too few treated in eval fold -> skip calibration for this arm
          if (length(idx_eval_t) < 10L) next

          if (is_binary) pred_test[k, ] <- pmin(1, pmax(0, pred_test[k, ]))
          R_eval   <- y_test_num[idx_eval_t] - pred_test[k, idx_eval_t]
          V_eval_t <- V_hat_eval[idx_eval_t, , drop = FALSE]

          # drop columns with ~0 variance to avoid numerical issues (esp. small folds)
          vv <- apply(V_eval_t, 2, stats::var)
          keepj <- which(is.finite(vv) & vv > 0)
          if (length(keepj) == 0L) next
          V_eval_t2 <- V_eval_t[, keepj, drop = FALSE]
          V_all2    <- V_hat_eval[, keepj, drop = FALSE]

          # Fit ridge calibration model
          if (!is.null(lambda_fixed)) {
            # fixed lambda: no CV, deterministic
            lam <- as.numeric(lambda_fixed)
            if (length(lam) != 1L || !is.finite(lam) || lam <= 0) {
              stop("two_step: outcome_params$two_step$lambda must be a single positive number.")
            }

            fit <- glmnet::glmnet(
              x = V_eval_t2, y = R_eval,
              alpha = 0, intercept = TRUE, standardize = TRUE,
              lambda = lam
            )
            r_hat_all <- as.numeric(stats::predict(fit, newx = V_all2, s = lam))

          } else {
            # CV ridge: choose lambda.1se by default (more stable)
            nf <- min(cv_nfolds, length(R_eval))
            nf <- max(2L, nf)
            cv <- glmnet::cv.glmnet(
              x = V_eval_t2, y = R_eval,
              alpha = 0, intercept = TRUE, standardize = TRUE,
              nfolds = nf)

            s_use <- switch(lambda_rule,
                            "lambda.1se" = cv$lambda.1se,
                            "lambda.min" = cv$lambda.min)

            r_hat_all <- as.numeric(stats::predict(cv, newx = V_all2, s = s_use))
          }

          # Update predictions in eval fold: a_t <- m_t + shrinkage * r_hat(V)
          pred_test[k, ] <- pred_test[k, ] + calib_shrinkage * r_hat_all

          # keep probabilities valid for binary outcomes
          if (is_binary) pred_test[k, ] <- pmin(1, pmax(0, pred_test[k, ]))
        }
      }
    }


    stopifnot(nrow(pred_test) == length(trt_lev))
    stopifnot(ncol(pred_test) == length(test))

    # store OOF GPS index for this eval fold
    loggps_oof[test, ] <- loggps_match

    # store OOF outcome predictions for this eval fold
    pred_oof[, test] <- pred_test
  }

  ## -- check full-sample OOF nuisances are complete --
  if (anyNA(loggps_oof)) {
    stop("Internal error: loggps_oof has NA entries; some test indices were not filled.")
  }
  if (anyNA(pred_oof)) {
    stop("Internal error: pred_oof has NA entries; some test indices were not filled.")
  }

  ## -- overwrite full-sample loggps_* with OOF GPS index (pooled matching) --
  dat_match <- dat_processed
  dat_match[[outcome_var]] <- .y_to_01(y, is_binary)
  if (matching_scope == "pooled") {
    for (k in 2:length(trt_lev)) {
      nm <- paste0("loggps_", trt_lev[k])
      dat_match[[nm]] <- as.numeric(loggps_oof[, k - 1L])
    }
  }

  ## -- matching on OOF nuisances: within each evaluation fold, or pooled --
  within_fold <- matching_scope == "fold"
  g <- gps_matching(
    data = dat_match,
    treatment = treat_col_dp,
    outcome = outcome_col_dp,
    pred = pred_oof,
    contrast = contrast,
    match_on = match_on,
    covariate = cov_cols_dp,
    cov_distance = cov_distance,
    standardize = standardize,
    match_ratio = match_ratio,
    return_tau = TRUE,
    do_boot = FALSE,
    return_design = TRUE,
    fold_id = if (within_fold) fold_id else NULL,
    coordinates = if (within_fold) loggps_oof else NULL,
    scale_coordinates = !within_fold,
    ties = if (within_fold) "first" else "rann"
  )

  stopifnot(
    is.matrix(g$tau),
    nrow(g$tau) == nrow(contrast),
    ncol(g$tau) == n
  )

  tau_all <- g$tau
  est <- rowMeans(tau_all)

  ci_lower <- ci_upper <- bootstrap_rng <- NULL
  if (inference != "none") {
    if (!within_fold) warning(.bcgpsm_inference_scope("experimental_multiplier", "pooled"), call. = FALSE)
    if (!is.null(bootstrap_seed)) set.seed(bootstrap_seed)
    if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) stats::runif(1L)
    bootstrap_rng <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    intervals <- if (within_fold) {
      .bcgpsm_fold_multiplier_intervals(tau_all, fold_id, nboot, boot_weight, level)
    } else {
      .bcgpsm_multiplier_intervals(tau_all, nboot, boot_weight, level)
    }
    ci_lower <- intervals$ci_lower
    ci_upper <- intervals$ci_upper
  }
  confidence_level <- if (inference == "none") NULL else level

  design <- c(list(
    version = 1L,
    row_index = retained_rows,
    treatment = trt_fac,
    outcome = dat_match[[outcome_var]],
    covariates = dat_processed[, cov_vars, drop = FALSE],
    fold_id = fold_id,
    probabilities_raw = probabilities_raw_oof,
    probabilities = probabilities_oof,
    loggps_raw = loggps_raw_oof,
    loggps = loggps_oof,
    outcome_predictions = pred_oof
  ), g$design, list(
    psi = g$psi, tau = g$tau,
    matching_scope = matching_scope,
    coordinate_reference = coordinate_reference,
    coordinate_labels = paste(coordinate_levels, "vs", coordinate_reference),
    clipping = list(probability_floor = eps_ps, log_cap = log_cap,
                    probability_floor_applied = probabilities_raw_oof < eps_ps,
                    coordinate_cap_applied = abs(loggps_raw_oof) > log_cap,
                    probability_input = "pmatch_fit_ps_fold output; learner-specific clamping may already have occurred"),
    bootstrap = list(rng_state = bootstrap_rng, rng_kind = RNGkind(),
                     nboot = if (inference == "none") 0L else nboot, boot_weight = boot_weight,
                     bootstrap_seed = bootstrap_seed, inference = inference,
                     centering = if (within_fold) "fold" else "global",
                     confidence_level = confidence_level)
  ))

  .new_bcgpsm(
    estimate = stats::setNames(as.numeric(est), rownames(contrast)),
    ci_lower = if (is.null(ci_lower)) NULL else stats::setNames(as.numeric(ci_lower), rownames(contrast)),
    ci_upper = if (is.null(ci_upper)) NULL else stats::setNames(as.numeric(ci_upper), rownames(contrast)),
    metadata = list(
      call = fit_call,
      n_input = n_input,
      nobs = n,
      arm_counts = arm_counts,
      treatment_levels = trt_lev,
      treatment_ref = treatment_ref,
      variables = list(
        treatment = trt_var,
        covariates = cov_vars,
        outcome = outcome_var
      ),
      settings = list(
        gps_model = gps_model,
        outcome_model = outcome_model,
        folds = folds,
        fold_seed = fold_seed,
        fold_id_supplied = !is.null(fold_id_input),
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
        fold_assignment = if (is.null(fold_id_input)) fold_assignment else "supplied",
        alr_reference = coordinate_reference,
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
