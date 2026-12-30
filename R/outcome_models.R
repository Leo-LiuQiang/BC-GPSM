# Fit the general estimator's outcome regressions once per training arm.
# Fold seeds and treatment order determine the draws used by stochastic learners.
.bcgpsm_predict_outcomes <- function(df_train, df_test, trt_var, trt_lev,
                                     cov_vars, outcome_var, is_binary,
                                     outcome_model, outcome_params, outcome_tune,
                                     outcome_tune_control, outcome_tune_grids,
                                     outcome_seed, fold, calibration_coords = NULL,
                                     calib_shrinkage = 1) {
  pred <- matrix(0, nrow = length(trt_lev), ncol = nrow(df_test))
  if (outcome_model == "unadjusted") return(pred)
  if (outcome_model == "intercept") {
    y <- as.numeric(df_train[[outcome_var]])
    for (k in seq_along(trt_lev)) {
      pred[k, ] <- mean(y[df_train[[trt_var]] == trt_lev[k]])
    }
    return(pred)
  }

  seed <- outcome_seed + fold
  set.seed(seed)
  tuning <- NULL
  params <- NULL
  if (isTRUE(outcome_tune) && outcome_model %in% c("rf", "gbm")) {
    tuning <- .bcgpsm_outcome_tuning(outcome_model, length(cov_vars), is_binary,
                                      outcome_tune_control, outcome_tune_grids)
  } else {
    if (isTRUE(outcome_tune) && outcome_model %in% c("xgboost", "ranger")) {
      stop(sprintf("Outcome tuning is not currently implemented for outcome_model='%s'; pass settings through outcome_params$%s instead.",
                   outcome_model, outcome_model))
    }
    params <- .bcgpsm_outcome_params(outcome_model, outcome_params, length(cov_vars),
                                     is_binary, seed)
  }

  for (k in seq_along(trt_lev)) {
    train <- df_train[df_train[[trt_var]] == trt_lev[k], , drop = FALSE]
    if (nrow(train) == 0L) {
      stop(sprintf("Fold %d: no training observations for treatment '%s'. Increase folds or check sample size per arm.",
                   fold, trt_lev[k]))
    }
    pred[k, ] <- .bcgpsm_predict_arm(train, df_test, cov_vars, outcome_var,
                                     outcome_model, is_binary, params, tuning, seed)
  }

  if (is.null(calibration_coords)) return(pred)
  .bcgpsm_calibrate_outcomes(pred, df_test[[trt_var]], trt_lev,
                             as.numeric(df_test[[outcome_var]]), is_binary,
                             calibration_coords, outcome_params, calib_shrinkage)
}

# These defaults and the smooth terms are common to both public estimators.
.bcgpsm_rf_defaults <- function() {
  list(ntree = 2000L, mtry = NULL, nodesize = 5L, sampsize = NULL)
}

.bcgpsm_gam_formula <- function(df_train, outcome_var, cov_vars, gp) {
  terms <- vapply(cov_vars, function(v) {
    x <- df_train[[v]]
    if (!is.numeric(x)) return(v)
    u <- length(unique(stats::na.omit(x)))
    if (u < gp$min_unique_smooth) return(v)
    k <- max(3L, min(as.integer(gp$df_max), as.integer(u - 1L)))
    sprintf("s(%s, k=%d)", v, k)
  }, character(1))
  stats::as.formula(paste(outcome_var, "~", paste(terms, collapse = " + ")))
}

.bcgpsm_outcome_params <- function(model, outcome_params, p, is_binary, seed) {
  defaults <- switch(
    model,
    lm = return(NULL),
    rf = .bcgpsm_rf_defaults(),
    gbm = .bcgpsm_gbm_defaults(),
    xgboost = .drgpsm_xgboost_outcome_defaults(is_binary, seed),
    ranger = .drgpsm_ranger_outcome_defaults(p, is_binary, seed),
    gam = {
      .drgpsm_require_optional("mgcv", "outcome_model='gam'")
      list(df_max = 6L, family = NULL, method = "REML", min_unique_smooth = 5L)
    }
  )
  params <- .bcgpsm_merge_defaults(defaults, .bcgpsm_model_params(outcome_params, model))
  if (model == "rf" && is.null(params$mtry)) {
    params$mtry <- if (is_binary) max(1L, floor(sqrt(p))) else max(1L, floor(p / 3))
  }
  if (model == "gam" && is.null(params$family)) {
    params$family <- if (is_binary) stats::binomial() else stats::gaussian()
  }
  params
}

# BC.GPSM uses ROC for binary response tuning and RMSE for regression.
# BC.GPSM.binary has its own log-loss criterion.
.bcgpsm_outcome_tuning <- function(model, p, is_binary, control, grids) {
  .drgpsm_require_optional("caret", "outcome_tune=TRUE")
  if (is.null(control)) {
    control <- caret::trainControl(
      method = "cv", number = 5, classProbs = is_binary,
      summaryFunction = if (is_binary) caret::twoClassSummary else caret::defaultSummary,
      savePredictions = "final", allowParallel = FALSE
    )
  }
  if (model == "rf") {
    .drgpsm_require_optional("randomForest", "outcome_model='rf'")
    grid <- grids$rf %||% expand.grid(mtry = pmax(1, floor(sqrt(p)) + c(-1, 0, 1)))
  } else {
    .drgpsm_require_optional("gbm", "outcome_model='gbm'")
    grid <- grids$gbm %||% expand.grid(n.trees = c(1500, 3000), interaction.depth = c(2, 3, 4),
                                      shrinkage = c(0.01, 0.005), n.minobsinnode = c(5, 10))
  }
  if (is_binary) .drgpsm_require_optional("pROC", "binary outcome tuning")
  .bcgpsm_validate_tunegrid(model, grid)
  list(control = control, grid = grid, metric = if (is_binary) "ROC" else "RMSE")
}

.bcgpsm_predict_arm <- function(train, test, cov_vars, outcome_var, model,
                                is_binary, params, tuning, seed) {
  # The caller has already normalized the outcome to numeric values. Only
  # classification backends need a factor with the event as the first level.
  if (is_binary && (model %in% c("rf", "ranger") || !is.null(tuning))) {
    train[[outcome_var]] <- .bcgpsm_bin_one_zero(train[[outcome_var]])
  }
  if (model %in% c("lm", "rf", "gbm")) {
    form <- stats::reformulate(cov_vars, response = outcome_var)
  }
  distribution <- if (is_binary) "bernoulli" else "gaussian"
  if (!is.null(tuning)) {
    fit <- if (model == "rf") {
      caret::train(form, data = train, method = "rf", trControl = tuning$control,
                   tuneGrid = tuning$grid, metric = tuning$metric)
    } else {
      caret::train(form, data = train, method = "gbm", distribution = distribution,
                   metric = tuning$metric, trControl = tuning$control,
                   tuneGrid = tuning$grid, verbose = FALSE)
    }
    if (is_binary) return(.drgpsm_prob_one(stats::predict(fit, newdata = test, type = "prob")))
    return(as.numeric(stats::predict(fit, newdata = test, type = "raw")))
  }

  switch(
    model,
    lm = {
      fit <- stats::lm(form, data = train)
      as.numeric(stats::predict(fit, newdata = test, type = "response"))
    },
    rf = {
      .drgpsm_require_optional("randomForest", "outcome_model='rf'")
      args <- c(list(formula = form, data = train), params)
      fit <- do.call(randomForest::randomForest, args[!vapply(args, is.null, logical(1))])
      if (is_binary) return(.drgpsm_prob_one(stats::predict(fit, newdata = test, type = "prob")))
      as.numeric(stats::predict(fit, newdata = test, type = "response"))
    },
    gbm = {
      .drgpsm_require_optional("gbm", "outcome_model='gbm'")
      if (is_binary) train[[outcome_var]] <- as.numeric(train[[outcome_var]])
      keep <- .bcgpsm_filter_to_formals(gbm::gbm, params)
      fit <- do.call(gbm::gbm, c(list(formula = form, data = train,
                                     distribution = distribution), keep))
      ntrees <- if (!is.null(fit$cv.folds) && fit$cv.folds > 0L) {
        gbm::gbm.perf(fit, method = "cv", plot.it = FALSE)
      } else fit$n.trees
      as.numeric(gbm::predict.gbm(fit, newdata = test, n.trees = ntrees, type = "response"))
    },
    gam = {
      form <- .bcgpsm_gam_formula(train, outcome_var, cov_vars, params)
      fit <- mgcv::gam(formula = form, family = params$family, data = train, method = params$method)
      as.numeric(stats::predict(fit, newdata = test, type = "response"))
    },
    xgboost = {
      fit <- .drgpsm_fit_xgboost_outcome(train, cov_vars, as.numeric(train[[outcome_var]]),
                                         is_binary, params, seed)
      .drgpsm_predict_xgboost_outcome(fit, test, cov_vars)
    },
    ranger = {
      fit <- .drgpsm_fit_ranger_outcome(train, cov_vars, outcome_var, is_binary, params, seed)
      .drgpsm_predict_ranger_outcome(fit, test)
    }
  )
}

# Pooled two-step calibration uses the uncapped log-ratios. Fit a ridge model
# to each arm's evaluation residuals, then update every row in that fold.
.bcgpsm_calibrate_outcomes <- function(pred, treatment, trt_lev, y, is_binary,
                                       coords, outcome_params, shrinkage) {
  options <- NULL
  if (is.list(outcome_params)) {
    options <- outcome_params$two_step %||% outcome_params$calibration %||%
      outcome_params$two_step_calibration
  }
  if (!is.null(options)) stopifnot(is.list(options))
  rule <- match.arg(options$lambda_rule %||% "lambda.1se", c("lambda.1se", "lambda.min"))
  nfolds <- as.integer(options$nfolds %||% 5L)
  if (!is.finite(nfolds) || nfolds < 2L) nfolds <- 5L

  for (k in seq_along(trt_lev)) {
    idx <- which(treatment == trt_lev[k])
    if (length(idx) < 10L) next
    if (is_binary) pred[k, ] <- pmin(1, pmax(0, pred[k, ]))
    residual <- y[idx] - pred[k, idx]
    variance <- apply(coords[idx, , drop = FALSE], 2L, stats::var)
    keep <- which(is.finite(variance) & variance > 0)
    if (!length(keep)) next
    x <- coords[idx, keep, drop = FALSE]
    if (!is.null(options$lambda)) {
      lambda <- as.numeric(options$lambda)
      if (length(lambda) != 1L || !is.finite(lambda) || lambda <= 0) {
        stop("two_step: outcome_params$two_step$lambda must be a single positive number.")
      }
      fit <- glmnet::glmnet(x, residual, alpha = 0, intercept = TRUE,
                            standardize = TRUE, lambda = lambda)
    } else {
      fit <- glmnet::cv.glmnet(x, residual, alpha = 0, intercept = TRUE,
                               standardize = TRUE, nfolds = min(nfolds, length(idx)))
      lambda <- fit[[rule]]
    }
    adjustment <- stats::predict(fit, newx = coords[, keep, drop = FALSE], s = lambda)
    pred[k, ] <- pred[k, ] + shrinkage * as.numeric(adjustment)
    if (is_binary) pred[k, ] <- pmin(1, pmax(0, pred[k, ]))
  }
  pred
}
