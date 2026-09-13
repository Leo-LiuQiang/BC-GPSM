contrast_matrix <- function(levels, contrasts) {
  out <- matrix(0, nrow = length(contrasts), ncol = length(levels),
                dimnames = list(contrasts, levels))
  for (i in seq_along(contrasts)) {
    pair <- strsplit(contrasts[i], " vs ", fixed = TRUE)[[1L]]
    out[i, pair[1L]] <- 1
    out[i, pair[2L]] <- -1
  }
  out
}

contrast_results <- function(est, vcov, levels, contrasts, method) {
  C <- contrast_matrix(levels, contrasts)
  theta <- as.numeric(C %*% est[levels])
  se <- sqrt(pmax(0, diag(C %*% vcov[levels, levels, drop = FALSE] %*% t(C))))
  data.frame(
    contrast_label = contrasts, method = method, estimate = theta,
    ci_lower = theta - stats::qnorm(0.975) * se,
    ci_upper = theta + stats::qnorm(0.975) * se,
    estimator_class = "Comparator", stringsAsFactors = FALSE
  )
}

run_sgpsm <- function(data, treatment, outcome, covariates, contrasts) {
  if (!requireNamespace("multilevelMatching", quietly = TRUE)) {
    stop("Package 'multilevelMatching' is required for the sGPSM comparator.")
  }
  W <- as.vector(data[[treatment]])
  Y <- data[[outcome]]
  X <- data.matrix(data[, covariates, drop = FALSE])
  ids <- paste0("ID", seq_along(Y))
  names(Y) <- names(W) <- ids
  rownames(X) <- ids
  # multilevelMatching checks for a scalar "matrix" class and predates the
  # standard c("matrix", "array") class vector used by current R.
  attr(X, "class") <- "matrix"
  fit <- multilevelMatching::multiMatch(Y, W, X, trimming = FALSE, match_on = "multinom")
  res <- as.data.frame(fit$results)
  forward <- paste0(res$Trt2, "vs", res$Trt1)
  est <- setNames(res$Estimate, forward)
  se <- setNames(sqrt(res$VarianceAI2016), forward)
  reverse <- paste0(res$Trt1, "vs", res$Trt2)
  est <- c(est, setNames(-res$Estimate, reverse))
  se <- c(se, setNames(sqrt(res$VarianceAI2016), reverse))
  keys <- gsub(" vs ", "vs", contrasts, fixed = TRUE)
  theta <- unname(est[keys]); stderr <- unname(se[keys])
  if (anyNA(theta) || anyNA(stderr)) stop("Could not recover all sGPSM contrasts.")
  data.frame(
    contrast_label = contrasts, method = "sGPSM", estimate = theta,
    ci_lower = theta - 1.96 * stderr, ci_upper = theta + 1.96 * stderr,
    estimator_class = "Comparator", stringsAsFactors = FALSE
  )
}

run_iptw <- function(data, treatment, outcome, covariates, contrasts) {
  if (!requireNamespace("PSweight", quietly = TRUE)) {
    stop("Package 'PSweight' is required for the IPTW comparator.")
  }
  form <- stats::reformulate(covariates, response = treatment)
  fit <- PSweight::PSweight(ps.formula = form, yname = outcome, data = data, weight = "IPW")
  groups <- as.character(fit$group)
  mu <- setNames(as.numeric(fit$muhat[groups]), groups)
  V <- as.matrix(fit$covmu[groups, groups, drop = FALSE])
  dimnames(V) <- list(groups, groups)
  contrast_results(mu, V, groups, contrasts, "IPTW")
}

run_tmle <- function(data, treatment, outcome, covariates, contrasts,
                     folds = 5L, seed = 1L) {
  if (!requireNamespace("drtmle", quietly = TRUE) ||
      !requireNamespace("SuperLearner", quietly = TRUE)) {
    stop("Packages 'drtmle' and 'SuperLearner' are required for the TMLE comparator.")
  }
  warning_messages <- character()
  # drtmle resolves SuperLearner library names on the search path. Capture
  # learner warnings for the reproducibility record instead of flooding the
  # console or silently discarding convergence diagnostics.
  A_factor <- factor(data[[treatment]])
  levels_a <- levels(A_factor)
  A <- as.integer(A_factor)
  W <- data[, covariates, drop = FALSE]
  Y <- data[[outcome]]
  set.seed(seed)
  fit <- withCallingHandlers({
    suppressPackageStartupMessages(require("SuperLearner", character.only = TRUE))
    drtmle::drtmle(
      W = W, A = A, Y = Y, a_0 = seq_along(levels_a), family = gaussian(),
      stratify = FALSE, cvFolds = folds,
      SL_g = c("SL.glm", "SL.glm.interaction", "SL.gam"),
      SL_Q = c("SL.glm", "SL.glm.interaction", "SL.gam"),
      SL_gr = c("SL.glm", "SL.mean"), SL_Qr = c("SL.glm", "SL.mean")
    )
  }, warning = function(w) {
    warning_messages <<- c(warning_messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  mu <- setNames(as.numeric(fit$drtmle$est), levels_a)
  V <- as.matrix(fit$drtmle$cov)
  dimnames(V) <- list(levels_a, levels_a)
  out <- contrast_results(mu, V, levels_a, contrasts, "TMLE")
  attr(out, "warning_messages") <- unique(warning_messages)
  out
}

run_ancova <- function(data, treatment, outcome, covariates, contrasts,
                       method = "ANCOVA (HC3)") {
  if (!requireNamespace("sandwich", quietly = TRUE)) {
    stop("Package 'sandwich' is required for the robust ANCOVA comparator.")
  }
  form <- stats::reformulate(c(treatment, covariates), response = outcome)
  fit <- stats::lm(form, data = data)
  V <- sandwich::vcovHC(fit, type = "HC3")
  levs <- levels(data[[treatment]])
  design_means <- lapply(levs, function(lev) {
    newdata <- data
    newdata[[treatment]] <- factor(lev, levels = levs)
    colMeans(stats::model.matrix(stats::delete.response(stats::terms(fit)), newdata))
  })
  names(design_means) <- levs
  rows <- lapply(contrasts, function(contrast) {
    pair <- strsplit(contrast, " vs ", fixed = TRUE)[[1L]]
    L <- design_means[[pair[1L]]] - design_means[[pair[2L]]]
    est <- sum(L * stats::coef(fit))
    se <- sqrt(drop(t(L) %*% V %*% L))
    data.frame(
      contrast_label = contrast, method = method, estimate = est,
      ci_lower = est - 1.96 * se, ci_upper = est + 1.96 * se,
      estimator_class = "Comparator", stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}
