#' Generalized Propensity Score (GPS) Pre-processing (with optional GPS fitting)
#'
#' In the cross-fitted BC-GPSM workflow, this function should primarily:
#'  1) enforce treatment factor + reference level;
#'  2) keep only complete cases (treatment + covariates);
#'  3) ALWAYS create gps_ and loggps_ placeholder columns (NA by default);
#'  4) optionally fit a full-sample GPS model (diagnostic only, e.g., for histogram).
#'
#' @param data A data.frame containing treatment/covariates (and possibly outcome).
#' @param treatment Single numeric column index for treatment.
#' @param treatment_ref Optional reference level. If \code{NULL}, the last
#'   observed treatment level is used. The selected reference is moved to the
#'   first factor level internally because the log-GPS ratios use it as the
#'   denominator.
#' @param covariate Numeric vector of covariate column indices.
#' @param gps_model One of "logit","gbm","gam","xgboost","ranger"
#'   (used only if fit_gps=TRUE). Flexible learners require optional packages;
#'   the XGBoost and ranger backends are experimental and under active testing.
#' @param gps_params Optional named list of model-specific parameters.
#' @param tune Logical; if TRUE, optional \pkg{caret} tuning is used for
#'   "logit" and "gbm" when fit_gps=TRUE.
#' @param tune_control Optional \code{caret::trainControl()} object for tuning.
#' @param tune_grids Optional tuning grids list.
#' @param seed Integer seed.
#' @param fit_gps Logical; if FALSE, do NOT fit GPS; return placeholders only.
#'
#' @return data.frame with original columns + gps_ and loggps_ (always present).
#' @export
#' @importFrom stats na.omit relevel reformulate as.formula
#' @importFrom splines bs
#' @importFrom nnet multinom
#'
#' @examples
#' set.seed(1)
#' n <- 75
#' dat <- data.frame(
#'   trt = factor(rep(c("A", "B", "C"), each = 25)),
#'   x1 = rnorm(n),
#'   x2 = runif(n)
#' )
#'
#' gps_dat <- gps_pre_process(
#'   data = dat,
#'   treatment = 1,
#'   covariate = 2:3,
#'   gps_model = "logit"
#' )
#'
#' levels(gps_dat$trt)
#' head(gps_dat[, grep("^(gps|loggps)_", names(gps_dat))])
gps_pre_process <- function(data,
                            treatment,
                            treatment_ref = NULL,
                            covariate,
                            gps_model = c("logit","gbm","gam","xgboost","ranger"),
                            gps_params = NULL,
                            tune = FALSE,
                            tune_control = NULL,
                            tune_grids = NULL,
                            seed = 12345,
                            fit_gps = TRUE) {

  prepared <- .bcgpsm_prepare_data(data, treatment, treatment_ref, covariate)
  data <- prepared$data
  trt_var <- names(data)[treatment]
  cov_vars <- names(data)[covariate]
  levs <- levels(data[[trt_var]])
  K <- length(levs)
  gps_model <- match.arg(gps_model)
  set.seed(seed)

  # Only this public diagnostic interface appends the GPS columns.
  gps_cols <- matrix(NA_real_, nrow = nrow(data), ncol = K,
                     dimnames = list(NULL, paste0("gps_", levs)))
  loggps_cols <- matrix(NA_real_, nrow = nrow(data), ncol = K - 1L,
                        dimnames = list(NULL, paste0("loggps_", levs[-1])))
  if (isTRUE(fit_gps)) {
    prob <- .bcgpsm_diagnostic_gps(
      data, trt_var, cov_vars, levs, gps_model, gps_params,
      tune, tune_control, tune_grids, seed
    )
    # Full-sample diagnostics clip both tails and use the first level as reference.
    prob <- pmax(pmin(prob, 1 - 1e-6), 1e-6)
    gps_cols[,] <- prob
    loggps_cols[,] <- log(prob[, -1, drop = FALSE] / prob[, 1])
  }
  cbind(data, gps_cols, loggps_cols)
}

# The diagnostic fits use full-sample predictions. Their GBM defaults and
# VGAM spline model differ from the learners in pmatch_fit_ps_fold().
.bcgpsm_diagnostic_gps <- function(data, trt_var, cov_vars, levs, gps_model,
                                   gps_params, tune, tune_control, tune_grids, seed) {
  params <- .bcgpsm_model_params(gps_params, gps_model)
  if (gps_model == "gbm") .drgpsm_require_optional("gbm", "gps_model='gbm'")
  if (gps_model %in% c("logit", "gbm")) {
    form <- stats::reformulate(cov_vars, response = trt_var)
    if (isTRUE(tune)) {
      control <- tune_control %||% .bcgpsm_gps_control(allow_parallel = TRUE)
      return(.bcgpsm_tuned_gps(form, data, data, gps_model, levs, control, tune_grids, params))
    }
  }

  if (gps_model == "logit") {
    fit <- .bcgpsm_multinom(form, data, params)
    prob <- as.matrix(stats::fitted(fit))
    if (length(levs) == 2L && ncol(prob) == 1L) {
      second <- as.numeric(prob)
      prob <- cbind(1 - second, second)
    } else if (ncol(prob) != length(levs)) {
      prob <- .bcgpsm_multinom_prob(fit, data, levs)
    }
  } else if (gps_model == "gbm") {
    options <- .bcgpsm_merge_defaults(.bcgpsm_gbm_defaults(), params)
    filt <- .bcgpsm_filter_to_formals(gbm::gbm, options)
    fit <- suppressWarnings(do.call(
      gbm::gbm,
      c(list(formula = form, data = data, distribution = "multinomial"), filt)
    ))
    best_iter <- if (!is.null(options$cv.folds) && options$cv.folds > 1L) {
      gbm::gbm.perf(fit, method = "cv", plot.it = FALSE)
    } else {
      options$n.trees
    }
    prob <- gbm::predict.gbm(fit, newdata = data, n.trees = best_iter, type = "response")
    if (length(dim(prob)) == 3L) prob <- prob[, , 1L]
    prob <- as.matrix(prob)
  } else if (gps_model == "gam") {
    .drgpsm_require_optional("VGAM", "gps_model='gam' diagnostic fitting")
    make_term <- function(v) {
      x <- data[[v]]
      if (!is.numeric(x)) return(v)
      u <- length(unique(stats::na.omit(x)))
      if (u <= 3L) v else sprintf("splines::bs(%s, df=%d)", v, min(5L, u - 1L))
    }
    rhs <- vapply(cov_vars, make_term, character(1))
    form <- stats::as.formula(paste(trt_var, "~", paste(rhs, collapse = " + ")))
    fit <- suppressWarnings(VGAM::vglm(formula = form, family = VGAM::multinomial(), data = data))
    prob <- as.matrix(stats::predict(fit, type = "response"))
  } else {
    return(.bcgpsm_flexible_gps(gps_model, data, data, trt_var, cov_vars, levs,
                                params, seed, tune, "gps_model"))
  }
  colnames(prob) <- levs
  prob
}
