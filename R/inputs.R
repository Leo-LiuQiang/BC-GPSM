# Keep recorded calls compact for do.call() and namespace-qualified entry points.
.bcgpsm_fit_call <- function(fit_call, binary = FALSE) {
  call_head <- fit_call[[1L]]
  if (is.call(call_head) && length(call_head) == 3L &&
      is.symbol(call_head[[1L]]) && as.character(call_head[[1L]]) %in% c("::", ":::")) {
    call_head <- call_head[[3L]]
  }
  if (!is.symbol(call_head)) {
    call_head <- if (binary) quote(BC.GPSM.binary) else quote(dr_gpsm)
  }
  if (!binary && !as.character(call_head) %in% c("BC.GPSM", "dr_gpsm")) {
    call_head <- quote(dr_gpsm)
  }
  fit_call[[1L]] <- call_head
  if (!is.symbol(fit_call$data)) fit_call$data <- quote(data)
  fit_call
}

.bcgpsm_check_index <- function(index, argument, ncol_data, multiple = FALSE) {
  valid_length <- if (multiple) length(index) >= 1L else length(index) == 1L
  if (!is.numeric(index) || !valid_length || anyNA(index) ||
      any(!is.finite(index)) || any(index != floor(index))) {
    expected <- if (multiple) "one or more integer column indices" else "one integer column index"
    stop(sprintf("`%s` must contain %s.", argument, expected), call. = FALSE)
  }
  if (any(index < 1L | index > ncol_data)) {
    stop(sprintf("`%s` contains a column index outside 1:%d. Check the column positions in `data`.",
                 argument, ncol_data), call. = FALSE)
  }
  invisible(TRUE)
}

.bcgpsm_validate_input <- function(data, treatment, covariate, outcome) {
  if (!is.data.frame(data)) stop("`data` must be a data.frame.", call. = FALSE)
  if (nrow(data) == 0L || ncol(data) == 0L) {
    stop("`data` must contain at least one row and one column.", call. = FALSE)
  }
  if (is.null(names(data)) || any(!nzchar(names(data))) || anyDuplicated(names(data))) {
    stop("Every column in `data` must have a unique, non-empty name.", call. = FALSE)
  }
  .bcgpsm_check_index(treatment, "treatment", ncol(data))
  .bcgpsm_check_index(covariate, "covariate", ncol(data), multiple = TRUE)
  .bcgpsm_check_index(outcome, "outcome", ncol(data))
  if (anyDuplicated(covariate)) {
    stop("`covariate` must not contain duplicate column indices.", call. = FALSE)
  }
  if (treatment %in% covariate || outcome %in% covariate || treatment == outcome) {
    stop("`treatment`, `covariate`, and `outcome` must refer to distinct columns.", call. = FALSE)
  }
  invisible(NULL)
}

# Retain the original treatment order and input row mapping for cross-fitting.
.bcgpsm_prepare_data <- function(data, treatment, treatment_ref, covariate) {
  if (!is.data.frame(data)) stop("`data` must be a data.frame.")
  if (!is.numeric(treatment) || length(treatment) != 1L)
    stop("`treatment` must be a single numeric column index.")
  if (!is.numeric(covariate) || length(covariate) < 1L)
    stop("`covariate` must be a numeric vector of column indices (length >= 1).")

  p <- ncol(data)
  if (any(c(treatment, covariate) < 1 | c(treatment, covariate) > p)) {
    stop("treatment/covariate indices out of range.")
  }

  trt_var  <- names(data)[treatment]
  cov_vars <- names(data)[covariate]

  cc_cols <- unique(c(trt_var, cov_vars))
  retained_rows <- which(stats::complete.cases(data[, cc_cols, drop = FALSE]))
  data <- data[retained_rows, , drop = FALSE]
  if (nrow(data) == 0L) stop("No complete cases after filtering on treatment + covariates.")

  trt_fac <- factor(data[[trt_var]])
  original_levels <- levels(trt_fac)
  if (is.null(treatment_ref)) {
    treatment_ref <- original_levels[length(original_levels)]
  }
  if (!treatment_ref %in% original_levels) {
    stop("`treatment_ref` must be a level in treatment column.")
  }
  trt_fac <- stats::relevel(trt_fac, ref = treatment_ref)
  data[[trt_var]] <- trt_fac

  if (nlevels(trt_fac) < 2L) stop("treatment column must have at least 2 levels.")

  list(data = data, retained_rows = retained_rows, original_levels = original_levels)
}

.bcgpsm_outcome_numeric <- function(y) {
  event <- NULL
  if (is.factor(y)) {
    positive <- c("1", "yes", "true", "case", "event", "one")
    negative <- c("0", "no", "false", "control", "non-event", "nonevent", "zero")
    labels <- tolower(trimws(levels(y)))
    if (length(labels) != 2L || sum(labels %in% positive) != 1L ||
        sum(labels %in% negative) != 1L) {
      stop("Factor outcomes require recognized binary labels (for example no/yes or zero/one); encode other outcomes explicitly as numeric 0/1.", call. = FALSE)
    }
    event <- levels(y)[labels %in% positive]
    y <- as.numeric(as.character(y) == event)
  }
  if (!is.numeric(y) || any(!is.finite(y))) {
    stop("The outcome must be finite numeric values or a recognized binary factor; encode a binary outcome as numeric 0/1.", call. = FALSE)
  }
  list(values = y, event_level = event)
}

.bcgpsm_bin_one_zero <- function(y) factor(ifelse(y == 1, "one", "zero"), levels = c("one", "zero"))

.bcgpsm_preserve_rng <- function() {
  present <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  state <- if (present) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  kind <- RNGkind()
  function() {
    do.call(RNGkind, as.list(kind))
    if (present) {
      assign(".Random.seed", state, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
    invisible(NULL)
  }
}

.bcgpsm_validate_seed <- function(seed, name, offset = 0L, allow_null = FALSE) {
  if (allow_null && is.null(seed)) return(invisible(NULL))
  if (!is.numeric(seed) || length(seed) != 1L || is.na(seed) ||
      !is.finite(seed) || seed != floor(seed) || seed < 0 ||
      seed > .Machine$integer.max - offset) {
    stop(sprintf("`%s` must be a nonnegative integer seed%s.", name,
                 if (offset > 0L) " allowing the fold-number offset" else ""),
         call. = FALSE)
  }
  invisible(NULL)
}

.bcgpsm_whole <- function(x) {
  is.numeric(x) && length(x) == 1L && !is.na(x) && is.finite(x) && x == floor(x)
}

# Validate labels against the original input, before excluding incomplete rows.
.bcgpsm_validate_folds <- function(folds, folds_supplied, fold_id, n_input,
                                   fold_seed, gps_seed, outcome_seed, bootstrap_seed) {
  if (!.bcgpsm_whole(folds) || folds < 2L) {
    stop("`folds` must be a single integer greater than or equal to 2.", call. = FALSE)
  }
  folds <- as.integer(folds)
  if (!is.null(fold_id)) {
    if (!is.numeric(fold_id) || length(fold_id) != n_input ||
        anyNA(fold_id) || any(!is.finite(fold_id)) ||
        any(fold_id != floor(fold_id)) || any(fold_id < 1L) ||
        any(fold_id > n_input)) {
      stop("`fold_id` must contain one positive integer fold label per original input row.", call. = FALSE)
    }
    supplied_nfolds <- max(fold_id)
    if (supplied_nfolds < 2L ||
        !identical(sort(unique(as.integer(fold_id))), seq_len(supplied_nfolds))) {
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
  folds
}

.bcgpsm_positive_integer <- function(x, name) {
  if (!.bcgpsm_whole(x) || x < 1L) {
    stop(sprintf("`%s` must be a single integer greater than or equal to 1.", name), call. = FALSE)
  }
  as.integer(x)
}
