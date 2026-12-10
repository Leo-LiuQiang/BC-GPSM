#' Methods for BC.GPSM binary-outcome fits
#'
#' Methods for objects returned by [BC.GPSM.binary()]. These objects also
#' inherit from `bcgpsm`, so [nobs()], [matching_design()], and
#' [matching_diagnostics()] apply unchanged. The methods below report the
#' treatment-specific marginal risks and the risk difference (RD), risk ratio
#' (RR), and marginal odds ratio (OR) for either estimator.
#'
#' @param x,object A fitted `bcgpsm_binary` object.
#' @param scale Effect scale: `"RD"`, `"RR"`, `"OR"`, or `"risk"` (the
#'   treatment-specific marginal risks).
#' @param estimator `"bias_corrected"` or `"targeted"`; `NULL` (default) uses
#'   the primary estimator chosen at fitting time. For `plot()`, `NULL` shows
#'   every available estimator.
#' @param parm Optional contrast (or treatment, for `scale = "risk"`) names or
#'   integer positions to retain.
#' @param level Confidence level. Only the intervals stored at fitting time
#'   are available, so `level` must equal the fitted `level` (0.95 by default).
#' @param digits Number of significant digits used for printing.
#' @param row.names,optional Arguments passed by the `as.data.frame()` generic.
#' @param xlab Axis label; `NULL` chooses one from `scale`.
#' @param main Plot title.
#' @param ... Currently ignored.
#'
#' @return
#' `coef()` returns a named numeric vector on the requested scale; undefined
#' ratios are `NA`. `confint()` returns the stored interval limits and
#' errors when no intervals were requested; it never computes intervals
#' implicitly. RR and OR limits are exponentiated log-scale limits.
#' `as.data.frame()` returns one row per estimator, scale and parameter, with
#' estimates, standard errors (`se`, on the scale given by `se_scale`),
#' interval limits, boundary status, and, for multiplier intervals, the
#' fraction of draws for which a log ratio was undefined. `summary()` returns
#' an object of class `summary.bcgpsm_binary`, including event counts,
#' training-fold event counts, learner notes, and the fitted fluctuation
#' parameters. `plot()` returns a `ggplot2` forest plot; RR and OR use a
#' logarithmic axis with a reference line at 1. Print methods return their
#' input invisibly.
#'
#' @examples
#' set.seed(2)
#' n <- 120
#' dat <- data.frame(trt = factor(rep(c("A", "B"), each = 60)),
#'                   x1 = rnorm(n), x2 = rbinom(n, 1, 0.5))
#' dat$y <- rbinom(n, 1, plogis(-0.4 + 0.8 * (dat$trt == "B") + 0.6 * dat$x1))
#' fit <- BC.GPSM.binary(dat, treatment = 1, treatment_ref = "A",
#'                       covariate = 2:3, outcome = 4,
#'                       outcome_model = "logit", folds = 2)
#' summary(fit)
#' coef(fit, scale = "RR")
#' as.data.frame(fit)
#' plot(fit, scale = "OR")
#' @name bcgpsm-binary-methods
NULL

.bcgpsm_bin_attr <- function(x) {
  .validate_bcgpsm(x)
  b <- attr(x, "binary", exact = TRUE)
  if (!inherits(x, "bcgpsm_binary") || !is.list(b) || !is.data.frame(b$estimates)) {
    stop("`x` is not a valid `bcgpsm_binary` fitted object.", call. = FALSE)
  }
  b
}

.bcgpsm_bin_select <- function(b, scale, estimator) {
  scale <- match.arg(scale, c("RD", "RR", "OR", "risk"))
  if (is.null(estimator)) estimator <- b$primary
  estimator <- match.arg(estimator, c("bias_corrected", "targeted"))
  if (!estimator %in% b$estimators) {
    stop(sprintf("Estimator '%s' is not available for this fit (available: %s).",
                 estimator, paste(b$estimators, collapse = ", ")), call. = FALSE)
  }
  b$estimates[b$estimates$estimator == estimator & b$estimates$scale == scale, , drop = FALSE]
}

.bcgpsm_bin_parm <- function(rows, parm) {
  if (is.null(parm)) return(rows)
  if (is.character(parm)) {
    index <- match(parm, rows$parameter)
    if (anyNA(index)) {
      stop(sprintf("Unknown parameter(s): %s. Available: %s.",
                   paste(parm[is.na(index)], collapse = ", "),
                   paste(rows$parameter, collapse = ", ")), call. = FALSE)
    }
    return(rows[index, , drop = FALSE])
  }
  if (is.numeric(parm) && length(parm) > 0L && !anyNA(parm) && all(parm == floor(parm)) &&
      all(parm >= 1L & parm <= nrow(rows))) {
    return(rows[as.integer(parm), , drop = FALSE])
  }
  stop("`parm` must contain valid parameter names or integer positions.", call. = FALSE)
}

#' @rdname bcgpsm-binary-methods
#' @export
coef.bcgpsm_binary <- function(object, scale = c("RD", "RR", "OR", "risk"),
                               estimator = NULL, ...) {
  b <- .bcgpsm_bin_attr(object)
  rows <- .bcgpsm_bin_select(b, scale[1L], estimator)
  stats::setNames(rows$estimate, rows$parameter)
}

#' @rdname bcgpsm-binary-methods
#' @export
confint.bcgpsm_binary <- function(object, parm, level = 0.95,
                                  scale = c("RD", "RR", "OR", "risk"),
                                  estimator = NULL, ...) {
  b <- .bcgpsm_bin_attr(object)
  if (identical(b$inference$mode, "none")) {
    stop("No intervals were requested. Refit with `inference = 'multiplier'` or 'wald'; confint() does not compute intervals implicitly.",
         call. = FALSE)
  }
  fitted_level <- if (is.null(b$inference$confidence_level)) 0.95 else b$inference$confidence_level
  if (missing(level)) level <- fitted_level
  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
      abs(level - fitted_level) > sqrt(.Machine$double.eps)) {
    stop(sprintf("This fit stores the %s%% intervals computed during fitting; use `level = %s`, or refit with another `level`.",
                 format(100 * fitted_level), format(fitted_level)), call. = FALSE)
  }
  rows <- .bcgpsm_bin_select(b, scale[1L], estimator)
  rows <- .bcgpsm_bin_parm(rows, if (missing(parm)) NULL else parm)
  out <- cbind(rows$ci_lower, rows$ci_upper)
  colnames(out) <- .bcgpsm_level_labels(fitted_level)
  rownames(out) <- rows$parameter
  out
}

#' @rdname bcgpsm-binary-methods
#' @export
as.data.frame.bcgpsm_binary <- function(x, row.names = NULL, optional = FALSE, ...) {
  out <- .bcgpsm_bin_attr(x)$estimates
  if (!is.null(row.names)) row.names(out) <- row.names
  out
}

.bcgpsm_bin_wide <- function(b, estimator) {
  rows <- b$estimates[b$estimates$estimator == estimator & b$estimates$scale != "risk", , drop = FALSE]
  contrasts <- unique(rows$parameter)
  out <- data.frame(contrast = contrasts, stringsAsFactors = FALSE)
  for (s in c("RD", "RR", "OR")) {
    r <- rows[rows$scale == s, , drop = FALSE]
    out[[s]] <- r$estimate[match(contrasts, r$parameter)]
  }
  out
}

.bcgpsm_bin_events_text <- function(b) {
  d <- b$diagnostics
  paste(sprintf("%s %d/%d", names(d$events), d$events, d$arm_counts), collapse = ", ")
}

#' @rdname bcgpsm-binary-methods
#' @export
print.bcgpsm_binary <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  b <- .bcgpsm_bin_attr(x)
  md <- .bcgpsm_metadata(x)
  cat("BC.GPSM binary-outcome fitted object\n")
  if (!is.null(md$nobs)) {
    cat("Observations: ", md$nobs, sep = "")
    if (!is.null(md$n_input) && md$n_input != md$nobs) cat(" of ", md$n_input, " input rows", sep = "")
    cat("\n")
  }
  if (!is.null(md$treatment_levels)) {
    cat("Treatments:   ", paste(md$treatment_levels, collapse = ", "), "\n", sep = "")
  }
  # The contrast reference and the GPS log-ratio reference are separate settings.
  refs <- c(contrast = md$treatment_ref,
            `log-ratio` = if (is.list(md$settings)) md$settings$alr_reference)
  if (length(refs) > 0L) {
    cat("References:   ", paste(names(refs), refs, collapse = ", "), "\n", sep = "")
  }
  cat("Events/arm:   ", .bcgpsm_bin_events_text(b), "\n", sep = "")
  if (is.list(md$settings)) {
    cat("Models:       GPS ", md$settings$gps_model, ", outcome ", md$settings$outcome_model,
        "; ", md$settings$folds, " folds; match ratio ", md$settings$match_ratio, "\n", sep = "")
  }
  cat("Primary:      ", b$primary, "\n", sep = "")

  cat("\nMarginal risks:\n")
  risks <- data.frame(treatment = rownames(b$risks), b$risks, check.names = FALSE,
                      stringsAsFactors = FALSE)
  print(risks, digits = digits, row.names = FALSE)

  for (e in c(b$primary, setdiff(b$estimators, b$primary))) {
    cat("\nPairwise contrasts (", e, "):\n", sep = "")
    if (identical(b$inference$mode, "none")) {
      print(.bcgpsm_bin_wide(b, e), digits = digits, row.names = FALSE)
    } else {
      rows <- b$estimates[b$estimates$estimator == e & b$estimates$scale != "risk",
                          c("parameter", "scale", "estimate", "ci_lower", "ci_upper"), drop = FALSE]
      names(rows)[1L] <- "contrast"
      print(rows, digits = digits, row.names = FALSE)
    }
  }
  flags <- b$estimates[b$estimates$status != "ok", , drop = FALSE]
  if (nrow(flags) > 0L) {
    cat("\nBoundary flags: ",
        paste(sprintf("%s %s %s (%s)", flags$estimator, flags$scale, flags$parameter, flags$status),
              collapse = "; "), "\n", sep = "")
  }
  cat("\n", .bcgpsm_bin_inference_scope(b$inference$mode, b$inference$matching_scope), "\n", sep = "")
  invisible(x)
}

#' @rdname bcgpsm-binary-methods
#' @export
summary.bcgpsm_binary <- function(object, ...) {
  b <- .bcgpsm_bin_attr(object)
  md <- .bcgpsm_metadata(object)
  structure(
    list(call = md$call, estimates = b$estimates, risks = b$risks,
         primary = b$primary, nobs = md$nobs, n_input = md$n_input,
         treatment_levels = md$treatment_levels, treatment_ref = md$treatment_ref,
         variables = md$variables, settings = md$settings,
         targeting = b$targeting, diagnostics = b$diagnostics,
         inference = b$inference,
         scope = .bcgpsm_bin_inference_scope(b$inference$mode, b$inference$matching_scope)),
    class = "summary.bcgpsm_binary"
  )
}

#' @rdname bcgpsm-binary-methods
#' @export
print.summary.bcgpsm_binary <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  if (!inherits(x, "summary.bcgpsm_binary") || !is.data.frame(x$estimates)) {
    stop("`x` is not a valid `summary.bcgpsm_binary` object.", call. = FALSE)
  }
  cat("BC.GPSM binary-outcome summary\n")
  if (!is.null(x$call)) {
    cat("\nCall:\n")
    print(x$call)
  }
  d <- x$diagnostics
  cat("\nAnalysis sample:\n")
  cat("  Observations: ", x$nobs, "\n", sep = "")
  cat("  Events / arm size: ",
      paste(sprintf("%s %d/%d", names(d$events), d$events, d$arm_counts), collapse = ", "), "\n", sep = "")
  cat("  Crude risks: ", paste(sprintf("%s %.4f", names(d$crude_risk), d$crude_risk), collapse = ", "),
      "\n", sep = "")
  cat("  Fewest training-fold events / non-events in an arm: ",
      min(d$training_events), " / ", min(d$training_nonevents), "\n", sep = "")
  s <- x$settings
  if (is.list(s)) {
    cat("\nEstimator settings:\n")
    cat("  GPS / outcome models: ", s$gps_model, " / ", s$outcome_model, "\n", sep = "")
    if (!is.null(s$gps_formula)) cat("  GPS formula: ", s$gps_formula, "\n", sep = "")
    if (!is.null(s$outcome_formula)) cat("  Outcome formula: ", s$outcome_formula, "\n", sep = "")
    scope <- if (is.null(s$matching_scope)) "pooled" else s$matching_scope
    cat("  Folds: ", s$folds,
        if (!is.null(s$fold_assignment)) paste0(" (", s$fold_assignment, ")") else "",
        "; matching: ", s$match_on, ", ratio = ", s$match_ratio,
        if (scope == "fold") ", within evaluation folds" else ", pooled over folds", "\n", sep = "")
    if (!is.null(s$alr_reference)) cat("  Log-ratio reference: ", s$alr_reference, "\n", sep = "")
    cat("  Primary estimator: ", x$primary, "\n", sep = "")
    cat("  Inference: ", x$inference$mode,
        if (x$inference$mode %in% c("multiplier", "experimental_multiplier"))
          sprintf(" (%d %s draws)", x$inference$nboot, x$inference$boot_weight) else "",
        if (!is.null(x$inference$confidence_level)) sprintf(", level %s", format(x$inference$confidence_level)) else "",
        "\n", sep = "")
  }
  if (!is.null(x$targeting)) {
    cat("\nTargeted fluctuation (logit-scale intercept per arm):\n")
    print(data.frame(treatment = names(x$targeting$epsilon),
                     epsilon = unname(x$targeting$epsilon),
                     status = unname(x$targeting$status)),
          digits = digits, row.names = FALSE)
  }
  if (nrow(d$learner_notes) > 0L) {
    cat("\nOutcome-model notes:\n")
    print(d$learner_notes, row.names = FALSE)
  }
  cat("\nEstimates:\n")
  shown <- x$estimates[, c("estimator", "scale", "parameter", "estimate", "se",
                           "ci_lower", "ci_upper", "status")]
  if (identical(x$inference$mode, "none")) shown$ci_lower <- shown$ci_upper <- NULL
  print(shown, digits = digits, row.names = FALSE)
  cat("\nStandard errors are on the identity scale for risks and RD and on the log scale for RR and OR.\n")
  cat(x$scope, "\n", sep = "")
  invisible(x)
}

#' @rdname bcgpsm-binary-methods
#' @export
plot.bcgpsm_binary <- function(x, ..., scale = c("OR", "RR", "RD", "risk"),
                               estimator = NULL, xlab = NULL,
                               main = "BC.GPSM binary-outcome estimates") {
  b <- .bcgpsm_bin_attr(x)
  scale <- match.arg(scale)
  estimators <- if (is.null(estimator)) b$estimators else estimator
  rows <- do.call(rbind, lapply(estimators, function(e) .bcgpsm_bin_select(b, scale, e)))
  rows <- rows[is.finite(rows$estimate), , drop = FALSE]
  if (nrow(rows) == 0L) stop("No finite estimates are available on this scale.", call. = FALSE)
  labels <- unique(rows$parameter)
  offsets <- if (length(estimators) > 1L) seq(-0.15, 0.15, length.out = length(estimators)) else 0
  rows$ypos <- (length(labels) + 1L - match(rows$parameter, labels)) +
    offsets[match(rows$estimator, estimators)]
  ratio <- scale %in% c("RR", "OR")
  if (is.null(xlab)) {
    xlab <- switch(scale, OR = "Marginal odds ratio (log scale)", RR = "Risk ratio (log scale)",
                   RD = "Risk difference", risk = "Marginal risk")
  }
  p <- ggplot2::ggplot(rows, ggplot2::aes(y = .data$ypos, x = .data$estimate,
                                          colour = .data$estimator))
  if (scale != "risk") {
    p <- p + ggplot2::geom_vline(xintercept = if (ratio) 1 else 0, colour = "grey55",
                                 linewidth = 0.45, linetype = "dashed")
  }
  ci_rows <- rows[is.finite(rows$ci_lower) & is.finite(rows$ci_upper), , drop = FALSE]
  if (!identical(b$inference$mode, "none") && nrow(ci_rows) > 0L) {
    p <- p + ggplot2::geom_segment(
      data = ci_rows,
      ggplot2::aes(x = .data$ci_lower, xend = .data$ci_upper, yend = .data$ypos),
      linewidth = 0.7
    )
  }
  p <- p + ggplot2::geom_point(size = 2.2) +
    ggplot2::scale_y_continuous(breaks = rev(seq_along(labels)), labels = labels,
                                expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::scale_colour_manual(values = c(bias_corrected = "#0072B2", targeted = "#D55E00")) +
    ggplot2::labs(x = xlab, y = NULL, colour = "Estimator", title = main,
                  caption = .bcgpsm_bin_inference_scope(b$inference$mode, b$inference$matching_scope)) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank(),
                   plot.title.position = "plot", legend.position = "bottom")
  if (ratio) p <- p + ggplot2::scale_x_log10()
  p
}
