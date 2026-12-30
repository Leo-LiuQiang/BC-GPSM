.drgpsm_require_optional <- function(package, feature) {
  if (!requireNamespace(package, quietly = TRUE)) {
    stop(
      sprintf(
        "Package '%s' is required for %s. Install this optional dependency with install.packages('%s').",
        package, feature, package
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

.drgpsm_null_default <- function(a, b) if (is.null(a)) b else a
`%||%` <- .drgpsm_null_default

# The GPS and outcome models accept the same named overrides.
.bcgpsm_model_params <- function(params, name) {
  if (!is.list(params)) return(NULL)
  params[[name]]
}

.bcgpsm_merge_defaults <- function(defaults, user) {
  if (is.null(user)) return(defaults)
  stopifnot(is.list(user))
  for (nm in names(user)) defaults[[nm]] <- user[[nm]]
  defaults
}

.bcgpsm_filter_to_formals <- function(fun, args) {
  keep <- intersect(names(args), names(formals(fun)))
  args[keep]
}

.bcgpsm_validate_tunegrid <- function(method, grid) {
  .drgpsm_require_optional("caret", "model tuning")
  info <- caret::getModelInfo(method, regex = FALSE)[[method]]
  if (is.null(info)) {
    stop(sprintf("caret method '%s' not found in getModelInfo()", method))
  }
  expected <- info$parameters$parameter
  if (!is.data.frame(grid) || !setequal(colnames(grid), expected)) {
    stop(sprintf('Invalid tuneGrid for method "%s". Expected columns: %s',
                 method, paste(expected, collapse = ", ")), call. = FALSE)
  }
  invisible(grid)
}

.bcgpsm_gbm_defaults <- function() {
  # Keep cross-validation serial unless the caller requests more cores.
  list(n.trees = 3000L, interaction.depth = 3L, shrinkage = 0.01,
       cv.folds = 5L, n.minobsinnode = 10L, n.cores = 1L, verbose = FALSE)
}

.bcgpsm_multinom <- function(formula, data, params = NULL) {
  options <- .bcgpsm_merge_defaults(list(trace = FALSE), params)
  do.call(nnet::multinom, c(list(formula = formula, data = data), options))
}

.bcgpsm_multinom_prob <- function(fit, newdata, tr_levels) {
  prob <- stats::predict(fit, newdata = newdata, type = "probs")
  if (is.null(dim(prob))) {
    if (length(tr_levels) == 2L) {
      # nnet returns the probability of the second level for two classes.
      prob <- cbind(1 - prob, prob)
      colnames(prob) <- tr_levels
    } else {
      # nnet drops the row dimension for a single multiclass prediction.
      prob <- matrix(prob, nrow = 1L, dimnames = list(rownames(newdata), names(prob)))
    }
  }
  if (is.null(colnames(prob))) colnames(prob) <- tr_levels
  as.matrix(prob)[, tr_levels, drop = FALSE]
}

.drgpsm_model_matrix <- function(data, x_names, columns = NULL) {
  form <- stats::reformulate(x_names)
  x <- stats::model.matrix(form, data = data)
  x <- x[, colnames(x) != "(Intercept)", drop = FALSE]

  if (!is.null(columns)) {
    missing_cols <- setdiff(columns, colnames(x))
    if (length(missing_cols) > 0L) {
      zeros <- matrix(0, nrow = nrow(x), ncol = length(missing_cols),
                      dimnames = list(NULL, missing_cols))
      x <- cbind(x, zeros)
    }
    x <- x[, columns, drop = FALSE]
  }

  if (ncol(x) == 0L) {
    stop("No usable covariate columns after constructing the model matrix.")
  }
  storage.mode(x) <- "double"
  x[!is.finite(x)] <- 0
  x
}

.drgpsm_prob_matrix <- function(prob, levels, label, eps = 1e-12) {
  prob <- as.matrix(prob)
  if (ncol(prob) != length(levels)) {
    stop(sprintf(
      "%s: expected %d probability columns, got %d.",
      label, length(levels), ncol(prob)
    ))
  }
  if (is.null(colnames(prob))) colnames(prob) <- levels
  if (!setequal(colnames(prob), levels)) {
    stop(sprintf(
      "%s: probability class mismatch.\n  model: %s\n  expected: %s",
      label,
      paste(colnames(prob), collapse = ", "),
      paste(levels, collapse = ", ")
    ))
  }
  prob <- prob[, levels, drop = FALSE]
  prob[!is.finite(prob)] <- eps
  prob <- pmax(prob, eps)
  prob <- prob / rowSums(prob)
  prob
}

.drgpsm_prob_one <- function(prob_mat) {
  prob_mat <- as.data.frame(prob_mat)
  if ("one" %in% colnames(prob_mat)) return(as.numeric(prob_mat[["one"]]))
  if (ncol(prob_mat) == 2L) return(as.numeric(prob_mat[[2L]]))
  stop("Predicted probability matrix has no column named 'one' and is not two-class.")
}

# These learners share the same prediction path for folds and diagnostics.
.bcgpsm_flexible_gps <- function(model, train_df, eval_df, t_name, x_names, tr_levels,
                                 params, seed, tune, argument) {
  if (isTRUE(tune)) {
    stop(sprintf("GPS tuning is not currently implemented for %s='%s'; pass settings through gps_params$%s instead.",
                 argument, model, model))
  }
  fit <- switch(model, xgboost = .drgpsm_fit_xgboost_gps, ranger = .drgpsm_fit_ranger_gps)
  fit(train_df, eval_df, t_name, x_names, tr_levels, params = params, seed = seed)
}

.drgpsm_xgboost_gps_defaults <- function(seed) {
  .drgpsm_xgboost_defaults(500L, 2, seed)
}

.drgpsm_xgboost_outcome_defaults <- function(is_binary, seed) {
  .drgpsm_xgboost_defaults(if (is_binary) 450L else 550L, if (is_binary) 2 else 3, seed)
}

.drgpsm_xgboost_defaults <- function(nrounds, min_child_weight, seed) {
  list(
    nrounds = nrounds,
    max_depth = 3L,
    eta = 0.03,
    min_child_weight = min_child_weight,
    subsample = 0.85,
    colsample_bytree = 0.85,
    lambda = 1,
    alpha = 0,
    gamma = 0,
    tree_method = "hist",
    nthread = 1L,
    seed = seed,
    verbosity = 0,
    verbose = 0
  )
}

.drgpsm_xgboost_train <- function(x, y, params, objective, eval_metric, num_class = NULL) {
  .drgpsm_require_optional("xgboost", "model='xgboost'")

  nrounds <- as.integer(params$nrounds)
  verbose <- as.integer(params$verbose %||% 0)
  xgb_params <- params[setdiff(names(params), c("nrounds", "verbose"))]
  xgb_params$objective <- objective
  xgb_params$eval_metric <- eval_metric
  if (!is.null(num_class)) xgb_params$num_class <- num_class

  dtrain <- xgboost::xgb.DMatrix(data = x, label = y)
  xgboost::xgb.train(
    params = xgb_params,
    data = dtrain,
    nrounds = nrounds,
    verbose = verbose
  )
}

# Class probabilities from a multi:softprob booster as an n x K matrix (one row
# per observation). xgboost < 3 returns them as one vector, observation by
# observation; xgboost >= 3 already returns the n x K matrix, which must not be
# reshaped again (doing so scrambles the rows).
.drgpsm_xgboost_prob_rows <- function(pred, n, K) {
  if (length(dim(pred)) == 2L) {
    pred <- unname(as.matrix(pred))
    if (nrow(pred) != n || ncol(pred) != K) {
      stop(sprintf(
        "XGBoost GPS: expected a %d x %d probability matrix, got %d x %d.",
        n, K, nrow(pred), ncol(pred)
      ))
    }
    return(pred)
  }
  if (length(pred) != n * K) {
    stop(sprintf(
      "XGBoost GPS: expected %d predicted probabilities (%d rows x %d classes), got %d.",
      n * K, n, K, length(pred)
    ))
  }
  matrix(pred, nrow = n, ncol = K, byrow = TRUE)
}

.drgpsm_fit_xgboost_gps <- function(train_df, eval_df, t_name, x_names,
                                    tr_levels, params = NULL, seed = 12345) {
  .drgpsm_require_optional("xgboost", "gps_model='xgboost'")

  train_x <- .drgpsm_model_matrix(train_df, x_names)
  eval_x <- .drgpsm_model_matrix(eval_df, x_names, columns = colnames(train_x))
  y <- as.integer(factor(train_df[[t_name]], levels = tr_levels)) - 1L

  defaults <- .drgpsm_xgboost_gps_defaults(seed)
  params <- utils::modifyList(defaults, params %||% list())
  fit <- .drgpsm_xgboost_train(
    x = train_x,
    y = y,
    params = params,
    objective = "multi:softprob",
    eval_metric = "mlogloss",
    num_class = length(tr_levels)
  )

  pred <- stats::predict(fit, newdata = xgboost::xgb.DMatrix(data = eval_x))
  pred <- .drgpsm_xgboost_prob_rows(pred, nrow(eval_x), length(tr_levels))
  colnames(pred) <- tr_levels
  .drgpsm_prob_matrix(pred, tr_levels, "XGBoost GPS")
}

.drgpsm_ranger_gps_defaults <- function(p, seed) {
  .drgpsm_ranger_defaults(p, classification = TRUE, seed = seed)
}

.drgpsm_fit_ranger_gps <- function(train_df, eval_df, t_name, x_names,
                                   tr_levels, params = NULL, seed = 12345) {
  .drgpsm_require_optional("ranger", "gps_model='ranger'")

  defaults <- .drgpsm_ranger_gps_defaults(length(x_names), seed)
  params <- utils::modifyList(defaults, params %||% list())
  params$probability <- NULL

  form <- stats::reformulate(x_names, response = t_name)
  args <- c(
    list(formula = form, data = train_df, probability = TRUE),
    params
  )
  args <- args[!vapply(args, is.null, logical(1))]
  fit <- do.call(ranger::ranger, args)

  pred <- stats::predict(
    fit,
    data = eval_df,
    num.threads = params$num.threads %||% 1L,
    verbose = FALSE
  )$predictions
  .drgpsm_prob_matrix(pred, tr_levels, "ranger GPS")
}

.drgpsm_fit_xgboost_outcome <- function(df, x_names, y, is_binary,
                                        params = NULL, seed = 12345) {
  .drgpsm_require_optional("xgboost", "outcome_model='xgboost'")

  x <- .drgpsm_model_matrix(df, x_names)
  defaults <- .drgpsm_xgboost_outcome_defaults(is_binary, seed)
  params <- utils::modifyList(defaults, params %||% list())

  fit <- .drgpsm_xgboost_train(
    x = x,
    y = y,
    params = params,
    objective = if (is_binary) "binary:logistic" else "reg:squarederror",
    eval_metric = if (is_binary) "logloss" else "rmse"
  )

  structure(
    list(model = fit, columns = colnames(x), is_binary = is_binary),
    class = "drgpsm_xgboost_outcome"
  )
}

.drgpsm_predict_xgboost_outcome <- function(fit, newdata, x_names) {
  x <- .drgpsm_model_matrix(newdata, x_names, columns = fit$columns)
  as.numeric(stats::predict(fit$model, newdata = xgboost::xgb.DMatrix(data = x)))
}

.drgpsm_ranger_outcome_defaults <- function(p, is_binary, seed) {
  .drgpsm_ranger_defaults(p, classification = is_binary, seed = seed)
}

.drgpsm_ranger_defaults <- function(p, classification, seed) {
  list(
    num.trees = 1000L,
    mtry = if (classification) max(1L, floor(sqrt(p))) else max(1L, floor(p / 3)),
    min.node.size = if (classification) 10L else 5L,
    sample.fraction = 0.85,
    replace = FALSE,
    respect.unordered.factors = "order",
    oob.error = FALSE,
    num.threads = 1L,
    seed = seed,
    verbose = FALSE
  )
}

.drgpsm_fit_ranger_outcome <- function(df, x_names, outcome_var, is_binary,
                                       params = NULL, seed = 12345) {
  .drgpsm_require_optional("ranger", "outcome_model='ranger'")

  defaults <- .drgpsm_ranger_outcome_defaults(length(x_names), is_binary, seed)
  params <- utils::modifyList(defaults, params %||% list())
  params$probability <- NULL

  form <- stats::reformulate(x_names, response = outcome_var)
  args <- c(
    list(formula = form, data = df, probability = is_binary),
    params
  )
  args <- args[!vapply(args, is.null, logical(1))]
  fit <- do.call(ranger::ranger, args)

  structure(
    list(model = fit, is_binary = is_binary, num.threads = params$num.threads %||% 1L),
    class = "drgpsm_ranger_outcome"
  )
}

.drgpsm_predict_ranger_outcome <- function(fit, newdata) {
  pred <- stats::predict(
    fit$model,
    data = newdata,
    num.threads = fit$num.threads,
    verbose = FALSE
  )$predictions

  if (isTRUE(fit$is_binary)) {
    return(.drgpsm_prob_one(pred))
  }
  as.numeric(pred)
}
