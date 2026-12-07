.bcgpsm_inference_scope <- function(mode = "experimental_multiplier", scope = "pooled") {
  if (identical(mode, "none")) return("Point estimates only; intervals were not requested.")
  if (identical(scope, "fold")) {
    return("Fold-centered multiplier intervals for the within-fold estimator; valid when the remaining matching bias is negligible. bias_aware_interval() widens them for a stated bias bound.")
  }
  "Experimental nominal pointwise intervals: general bootstrap validity for pooled matching remains unestablished."
}

# Objects fitted before 0.2.0 have no recorded matching scope: they are pooled.
.bcgpsm_scope <- function(x) {
  scope <- .bcgpsm_metadata(x)$settings$matching_scope
  if (is.null(scope)) "pooled" else scope
}

.bcgpsm_object_scope <- function(x) {
  if (is.null(x$ci_lower)) .bcgpsm_inference_scope("none") else
    .bcgpsm_inference_scope("multiplier", .bcgpsm_scope(x))
}

.bcgpsm_object_level <- function(x) {
  level <- .bcgpsm_metadata(x)$confidence_level
  if (is.null(level)) 0.95 else level
}

.bcgpsm_level_labels <- function(level) {
  alpha <- 1 - level
  paste(format(100 * c(alpha / 2, 1 - alpha / 2), trim = TRUE, scientific = FALSE, digits = 3), "%")
}

.new_bcgpsm <- function(estimate, ci_lower, ci_upper, metadata, design = NULL) {
  if (!is.list(metadata)) stop("Internal error: BC.GPSM result metadata must be a list.", call. = FALSE)
  out <- structure(list(estimate = estimate, ci_lower = ci_lower, ci_upper = ci_upper),
                   class = c("bcgpsm", "list"), metadata = metadata, design = design)
  .validate_bcgpsm(out)
  out
}

.validate_bcgpsm <- function(x) {
  required <- c("estimate", "ci_lower", "ci_upper")
  if (!inherits(x, "bcgpsm") || !is.list(x) || !identical(names(x), required)) {
    stop("`x` is not a valid `bcgpsm` fitted object.", call. = FALSE)
  }
  point_only <- is.null(x$ci_lower) && is.null(x$ci_upper)
  aligned <- is.numeric(x$estimate) && length(x$estimate) > 0L && !is.null(names(x$estimate)) &&
    (point_only || (length(unique(lengths(x))) == 1L &&
      identical(names(x$estimate), names(x$ci_lower)) &&
      identical(names(x$estimate), names(x$ci_upper))))
  finite <- aligned && (point_only || (is.numeric(x$ci_lower) && is.numeric(x$ci_upper))) &&
    all(is.finite(x$estimate)) && all(is.finite(x$ci_lower)) && all(is.finite(x$ci_upper))
  ordered <- finite && all(x$ci_lower <= x$ci_upper)
  if (!aligned || !finite || !ordered) {
    stop("The `bcgpsm` fitted object contains invalid or misaligned results.", call. = FALSE)
  }
  invisible(TRUE)
}

.bcgpsm_metadata <- function(x) {
  metadata <- attr(x, "metadata", exact = TRUE)
  if (!is.list(metadata)) list() else metadata
}

.bcgpsm_contrast_index <- function(object, parm) {
  contrast_names <- names(object$estimate)
  if (missing(parm) || is.null(parm)) return(seq_along(contrast_names))

  if (is.character(parm)) {
    index <- match(parm, contrast_names)
    if (anyNA(index)) {
      missing_names <- parm[is.na(index)]
      stop(
        "Unknown contrast", if (length(missing_names) > 1L) "s" else "",
        ": ", paste(missing_names, collapse = ", "),
        ". Available contrasts are: ", paste(contrast_names, collapse = ", "),
        ".",
        call. = FALSE
      )
    }
    return(index)
  }

  if (is.numeric(parm) && length(parm) > 0L && !anyNA(parm) &&
      all(is.finite(parm)) && all(parm == floor(parm)) &&
      all(parm >= 1L & parm <= length(contrast_names))) {
    return(as.integer(parm))
  }

  stop(
    "`parm` must contain valid contrast names or integer positions.",
    call. = FALSE
  )
}

#' Methods for BC.GPSM fitted objects
#'
#' Standard methods for the fitted object returned by [BC.GPSM()]. The object
#' remains a list with the backward-compatible components `estimate`,
#' `ci_lower`, and `ci_upper`, while its `bcgpsm` class supplies concise
#' printing, a structured summary, coefficient and confidence-interval
#' extraction, and a treatment-contrast forest plot.
#'
#' @param x,object A fitted `bcgpsm` object.
#' @param digits Number of significant digits used for printing.
#' @param ... Additional arguments. They are currently ignored by these
#'   methods.
#' @param parm Optional contrast names or integer positions to retain.
#' @param level Confidence level. Fitted objects store the intervals computed
#'   during fitting, so `level` must equal the fitted `level` (0.95 by
#'   default); refit with another `level` to change it.
#' @param row.names,optional Arguments passed by the `as.data.frame()` generic.
#' @param xlab Label for the treatment-effect axis.
#' @param main Plot title.
#' @param zero_line Logical; draw a reference line at zero.
#'
#' @return
#' `coef()` returns the named pairwise treatment-effect estimates.
#' `confint()` returns the stored interval limits, and errors for point-only
#' objects; it never computes intervals implicitly. Point-only data frames
#' contain only contrast and estimate columns, and plots contain only points.
#' `nobs()` returns the number of observations retained for analysis.
#' `as.data.frame()` returns one row per contrast.
#' `summary()` returns an object of class `summary.bcgpsm`.
#' `plot()` returns a `ggplot2` object.
#' The print methods return their input invisibly.
#' Intervals of the within-fold estimator are fold-centered multiplier
#' intervals; those of pooled matching, and of objects saved before 0.2.0,
#' are labeled experimental. See [BC.GPSM()] for their scope and
#' [bias_aware_interval()] for bias-aware widening. [matching_design()] and
#' [matching_diagnostics()] expose the fitted design and its diagnostics.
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
#'   data = dat, treatment = 1, treatment_ref = "A",
#'   covariate = 2:3, outcome = 4, outcome_model = 'lm', nboot = 199
#' )
#' fit
#' summary(fit)
#' coef(fit)
#' confint(fit)
#' plot(fit)
#'
#' @importFrom stats coef confint nobs
#' @name bcgpsm-methods
NULL

#' @rdname bcgpsm-methods
#' @export
print.bcgpsm <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  .validate_bcgpsm(x)
  metadata <- .bcgpsm_metadata(x)
  results <- as.data.frame(x)

  cat("BC.GPSM fitted object\n")
  if (!is.null(metadata$nobs)) {
    cat("Observations:", metadata$nobs)
    if (!is.null(metadata$n_input) && metadata$n_input != metadata$nobs) {
      cat(" of ", metadata$n_input, " input rows", sep = "")
    }
    cat("\n")
  }
  if (!is.null(metadata$treatment_levels)) {
    cat("Treatments:  ", paste(metadata$treatment_levels, collapse = ", "), "\n",
        sep = "")
  }
  scope <- .bcgpsm_scope(x)
  if (!is.null(metadata$treatment_ref)) {
    cat("Contrast reference: ", metadata$treatment_ref, "\n", sep = "")
  }
  alr <- metadata$settings$alr_reference
  if (!is.null(alr)) cat("Log-ratio reference: ", alr, "\n", sep = "")
  if (!is.null(metadata$settings$folds)) {
    cat("Matching: ", if (scope == "fold") "within each of " else "pooled over ",
        metadata$settings$folds, " cross-fitting folds\n", sep = "")
  }

  level_text <- paste0(format(100 * .bcgpsm_object_level(x), trim = TRUE), "%")
  header <- if (is.null(x$ci_lower)) " (point estimates only)" else if (scope == "fold")
    paste0(" (fold-centered multiplier ", level_text, " intervals)") else
      paste0(" (experimental pointwise ", level_text, " intervals)")
  cat("\nPairwise treatment contrasts", header, ":\n", sep = "")
  print(results, digits = digits, row.names = FALSE)
  cat("\n", .bcgpsm_object_scope(x), "\n", sep = "")
  invisible(x)
}

#' @rdname bcgpsm-methods
#' @export
summary.bcgpsm <- function(object, ...) {
  .validate_bcgpsm(object)
  metadata <- .bcgpsm_metadata(object)
  structure(
    list(
      call = metadata$call,
      coefficients = as.data.frame(object),
      nobs = metadata$nobs,
      n_input = metadata$n_input,
      arm_counts = metadata$arm_counts,
      treatment_levels = metadata$treatment_levels,
      treatment_ref = metadata$treatment_ref,
      variables = metadata$variables,
      settings = metadata$settings,
      confidence_level = metadata$confidence_level,
      inference = .bcgpsm_object_scope(object)
    ),
    class = "summary.bcgpsm"
  )
}

#' @rdname bcgpsm-methods
#' @export
print.summary.bcgpsm <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  if (!inherits(x, "summary.bcgpsm") || !is.data.frame(x$coefficients)) {
    stop("`x` is not a valid `summary.bcgpsm` object.", call. = FALSE)
  }

  cat("BC.GPSM model summary\n")
  if (!is.null(x$call)) {
    cat("\nCall:\n")
    print(x$call)
  }

  cat("\nAnalysis sample:\n")
  if (!is.null(x$nobs)) {
    cat("  Observations: ", x$nobs, sep = "")
    if (!is.null(x$n_input) && x$n_input != x$nobs) {
      cat(" of ", x$n_input, " input rows", sep = "")
    }
    cat("\n")
  }
  if (!is.null(x$arm_counts)) {
    arm_text <- paste(names(x$arm_counts), as.integer(x$arm_counts), sep = " = ")
    cat("  Treatment arms: ", paste(arm_text, collapse = ", "), "\n", sep = "")
  }
  if (!is.null(x$treatment_ref)) {
    cat("  Contrast reference: ", x$treatment_ref, "\n", sep = "")
  }

  if (is.list(x$settings)) {
    scope <- if (is.null(x$settings$matching_scope)) "pooled" else x$settings$matching_scope
    cat("\nEstimator settings:\n")
    cat("  GPS / outcome models: ", x$settings$gps_model, " / ",
        x$settings$outcome_model, "\n", sep = "")
    cat("  Cross-fitting folds: ", x$settings$folds,
        if (!is.null(x$settings$fold_assignment)) paste0(" (", x$settings$fold_assignment, ")") else "",
        "\n", sep = "")
    cat("  Matching: ", x$settings$match_on, ", ratio = ", x$settings$match_ratio,
        if (scope == "fold") ", within evaluation folds" else ", pooled over folds", "\n", sep = "")
    if (!is.null(x$settings$alr_reference)) {
      cat("  Log-ratio reference: ", x$settings$alr_reference, "\n", sep = "")
    }
    if (!is.null(x$confidence_level)) {
      cat("  ", if (scope == "fold") "Fold-centered" else "Experimental", " multiplier bootstrap: ",
          x$settings$nboot, " ", x$settings$boot_weight, " draws, level ",
          x$confidence_level, "\n", sep = "")
    } else cat("  Inference: none (point estimates only)\n")
  }

  cat("\nPairwise treatment contrasts:\n")
  print(x$coefficients, digits = digits, row.names = FALSE)
  cat("\n", x$inference, "\n", sep = "")
  invisible(x)
}

#' @rdname bcgpsm-methods
#' @export
coef.bcgpsm <- function(object, ...) {
  .validate_bcgpsm(object)
  object$estimate
}

#' @rdname bcgpsm-methods
#' @export
confint.bcgpsm <- function(object, parm, level = 0.95, ...) {
  .validate_bcgpsm(object)
  if (is.null(object$ci_lower)) {
    stop("No intervals were requested. Refit with `inference = 'multiplier'`; confint() does not compute them implicitly.", call. = FALSE)
  }
  fitted_level <- .bcgpsm_object_level(object)
  if (missing(level)) level <- fitted_level
  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
      !is.finite(level) || abs(level - fitted_level) > sqrt(.Machine$double.eps)) {
    stop(
      sprintf("This fit stores the %s%% intervals computed during fitting; use `level = %s`, or refit with another `level`.",
              format(100 * fitted_level), format(fitted_level)),
      call. = FALSE
    )
  }

  index <- .bcgpsm_contrast_index(object, if (missing(parm)) NULL else parm)
  out <- cbind(unname(object$ci_lower[index]), unname(object$ci_upper[index]))
  colnames(out) <- .bcgpsm_level_labels(fitted_level)
  rownames(out) <- names(object$estimate)[index]
  out
}

#' @rdname bcgpsm-methods
#' @export
nobs.bcgpsm <- function(object, ...) {
  .validate_bcgpsm(object)
  n <- .bcgpsm_metadata(object)$nobs
  if (is.null(n) || length(n) != 1L || !is.finite(n)) {
    stop("The `bcgpsm` object does not contain a valid observation count.",
         call. = FALSE)
  }
  as.integer(n)
}

#' @rdname bcgpsm-methods
#' @export
as.data.frame.bcgpsm <- function(x, row.names = NULL, optional = FALSE, ...) {
  .validate_bcgpsm(x)
  out <- data.frame(
    contrast = names(x$estimate),
    estimate = unname(x$estimate),
    stringsAsFactors = FALSE
  )
  if (!is.null(x$ci_lower)) {
    out$ci_lower <- unname(x$ci_lower)
    out$ci_upper <- unname(x$ci_upper)
  }
  if (!is.null(row.names)) row.names(out) <- row.names
  out
}

#' @rdname bcgpsm-methods
#' @export
plot.bcgpsm <- function(x, ..., xlab = "Estimated pairwise treatment effect",
                        main = "BC.GPSM treatment contrasts",
                        zero_line = TRUE) {
  .validate_bcgpsm(x)
  if (!is.logical(zero_line) || length(zero_line) != 1L || is.na(zero_line)) {
    stop("`zero_line` must be TRUE or FALSE.", call. = FALSE)
  }

  results <- as.data.frame(x)
  results$contrast <- factor(results$contrast, levels = rev(results$contrast))

  p <- ggplot2::ggplot(results, ggplot2::aes(y = .data$contrast))
  if (isTRUE(zero_line)) {
    p <- p + ggplot2::geom_vline(
      xintercept = 0, colour = "grey55", linewidth = 0.45,
      linetype = "dashed"
    )
  }
  if (!is.null(x$ci_lower)) p <- p +
    ggplot2::geom_segment(
      ggplot2::aes(
        x = .data$ci_lower, xend = .data$ci_upper,
        yend = .data$contrast
      ),
      linewidth = 0.7, colour = "#0072B2"
    )
  p + ggplot2::geom_point(
      ggplot2::aes(x = .data$estimate),
      size = 2.2, colour = "#0072B2"
    ) +
    ggplot2::labs(x = xlab, y = NULL, title = main,
                  caption = .bcgpsm_object_scope(x)) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      plot.title.position = "plot"
    )
}
