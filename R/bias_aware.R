#' Bias-aware intervals for the within-fold estimator
#'
#' Widen the fold-centered multiplier intervals of [BC.GPSM()] or
#' [BC.GPSM.binary()] by a stated bound on the bias that matching can leave.
#' The methodological manuscript bounds that bias, for treatment \eqn{u} in
#' fold \eqn{b}, by the product of a smoothness constant and the observable
#' average match distance \eqn{H_{u,b}}. `bias_distance()` computes the
#' fold-size-weighted distances; `bias_aware_interval()` adds the radius
#' \eqn{r_{t,s} = \Delta D_{t,s} / h_0^\gamma + 2c} to both ends of each interval; and
#' `bias_aware_grid()` evaluates a grid of \eqn{\Delta} and \eqn{c} expressed
#' as fractions of the outcome's standard deviation.
#'
#' @details
#' For each fold \eqn{b} and target treatment \eqn{u},
#' \eqn{H_{u,b} = n_b^{-1} \sum_{i \in I_b: T_i \ne u} M^{-1} \sum_{j}
#' \|\hat V_b(X_i) - \hat V_b(X_j)\|^\gamma}, the average distance between
#' each recipient and its matched donors on the unscaled log-ratio coordinates.
#' Observations already receiving \eqn{u} contribute zero. The arm distance is
#' \eqn{\sum_b (n_b / n) H_{u,b}}, and a contrast's distance \eqn{D_{t,s}} adds
#' the distances of its two arms.
#'
#' `residual_change` (\eqn{\Delta}) bounds how much the conditional mean of the
#' outcome-model residual can change between units whose log-ratio coordinates
#' are `h0` apart, and `approximation_error` (\eqn{c}) bounds the error that
#' can remain even with exact matches. Between units a distance \eqn{d} apart
#' the change is at most \eqn{\Delta (d / h_0)^\gamma}, so the smoothness
#' constant is \eqn{\Delta / h_0^\gamma}. Both bounds are on the outcome scale
#' (the risk scale for binary outcomes, where the intervals concern the risk
#' difference).
#' The interval is valid when both bounds hold; they are assumptions of a
#' sensitivity analysis, not quantities the data estimate. With both set to
#' zero the multiplier interval is returned unchanged. The manuscript's
#' sensitivity grid uses \eqn{\Delta / s_Y \in \{0, 0.05, 0.10\}} and
#' \eqn{c / s_Y \in \{0, 0.01, 0.025\}}, with \eqn{s_Y} the outcome's standard
#' deviation and \eqn{\gamma = h_0 = 1}; these are the defaults of
#' `bias_aware_grid()`.
#'
#' These functions require a fit with `matching_scope = "fold"` and
#' `match_on = "gps"`, whose distances are measured on the unscaled log-ratio
#' coordinates. Interval functions also require stored intervals
#' (`inference = "multiplier"`).
#'
#' @param object A fitted `bcgpsm` object from [BC.GPSM()] or
#'   [BC.GPSM.binary()].
#' @param gamma Exponent \eqn{\gamma \in (0, 1]} of the distance (default 1).
#' @param residual_change Nonnegative bound \eqn{\Delta} on the change of the
#'   conditional mean residual over a log-ratio distance of `h0`.
#' @param approximation_error Nonnegative bound \eqn{c} on the error that can
#'   remain with exact matches (default 0).
#' @param h0 Positive distance scale for `residual_change` (default 1).
#' @param residual_change_sd,approximation_error_sd Grid values of
#'   \eqn{\Delta} and \eqn{c} as multiples of `outcome_scale`.
#' @param outcome_scale Outcome scale \eqn{s_Y}; `NULL` (default) uses the
#'   standard deviation of the retained outcome.
#'
#' @return `bias_distance()` returns a list with the contrast distances
#'   (`contrast`), arm distances (`arm`), the fold-by-arm distances
#'   (`arm_fold`), the fold weights (`fold_weight`), and `gamma`.
#'   `bias_aware_interval()` returns a data frame with one row per contrast:
#'   the estimate, the multiplier limits (`standard_lower`, `standard_upper`),
#'   `bias_distance`, `radius`, and the widened limits (`lower`, `upper`).
#'   `bias_aware_grid()` stacks these rows for every grid point, adding the
#'   grid values and the actual `residual_change` and `approximation_error`.
#'
#' @references Zhang, M., Liu, Q. and Liu, Y. (2026). Bias-corrected
#'   generalized propensity score matching with multiple treatment groups.
#'   Unpublished manuscript.
#'
#' @examples
#' set.seed(1)
#' n <- 150
#' dat <- data.frame(
#'   trt = factor(rep(c("A", "B", "C"), each = 50)),
#'   x1 = rnorm(n),
#'   x2 = runif(n)
#' )
#' dat$y <- 1 + 0.4 * (dat$trt == "B") + 0.8 * (dat$trt == "C") +
#'   dat$x1 + rnorm(n, sd = 0.5)
#' fit <- BC.GPSM(dat, treatment = 1, treatment_ref = "A", covariate = 2:3,
#'                outcome = 4, outcome_model = "lm", nboot = 199)
#' bias_distance(fit)$contrast
#' bias_aware_interval(fit, residual_change = 0.1 * sd(dat$y))
#' head(bias_aware_grid(fit))
#' @name bias-aware
NULL

.bcgpsm_require_bias_aware <- function(object, need_interval = FALSE) {
  .validate_bcgpsm(object)
  design <- matching_design(object)
  settings <- .bcgpsm_metadata(object)$settings
  if (!identical(design$matching_scope, "fold")) {
    stop("Bias-aware intervals apply to the within-fold estimator; refit with `matching_scope = 'fold'`.",
         call. = FALSE)
  }
  if (!identical(settings$match_on, "gps")) {
    stop("Bias-aware intervals use log-ratio GPS distances; refit with `match_on = 'gps'`.",
         call. = FALSE)
  }
  if (need_interval && is.null(object$ci_lower)) {
    stop("This fit has no multiplier intervals; refit with `inference = 'multiplier'`.",
         call. = FALSE)
  }
  design
}

#' @rdname bias-aware
#' @export
bias_distance <- function(object, gamma = 1) {
  design <- .bcgpsm_require_bias_aware(object)
  if (!is.numeric(gamma) || length(gamma) != 1L || !is.finite(gamma) ||
      gamma <= 0 || gamma > 1) {
    stop("`gamma` must lie in (0, 1].", call. = FALSE)
  }
  lev <- levels(design$treatment)
  fold_levels <- sort(unique(design$fold_id))
  n <- length(design$fold_id)
  arm_fold <- matrix(0, nrow = length(fold_levels), ncol = length(lev),
                     dimnames = list(paste0("fold_", fold_levels), lev))
  fold_weight <- numeric(length(fold_levels))
  for (b in seq_along(fold_levels)) {
    fold_ids <- which(design$fold_id == fold_levels[b])
    fold_weight[b] <- length(fold_ids) / n
    for (u in seq_along(lev)) {
      recipients <- fold_ids[design$treatment[fold_ids] != lev[u]]
      if (!length(recipients)) next
      distance <- design$distances[[lev[u]]][recipients, , drop = FALSE]
      if (any(!is.finite(distance))) {
        stop("A counterfactual matching distance is not finite.", call. = FALSE)
      }
      arm_fold[b, u] <- sum(rowMeans(distance^gamma)) / length(fold_ids)
    }
  }
  arm <- colSums(arm_fold * fold_weight)
  contrast <- .bcgpsm_metadata(object)$contrast
  contrast_distance <- stats::setNames(as.numeric(abs(contrast) %*% arm[colnames(contrast)]),
                                       rownames(contrast))
  list(contrast = contrast_distance[names(object$estimate)], arm = arm,
       arm_fold = arm_fold,
       fold_weight = stats::setNames(fold_weight, rownames(arm_fold)), gamma = gamma)
}

#' @rdname bias-aware
#' @export
bias_aware_interval <- function(object, residual_change, approximation_error = 0,
                                h0 = 1, gamma = 1) {
  .bcgpsm_require_bias_aware(object, need_interval = TRUE)
  values <- c(residual_change, approximation_error, h0)
  if (length(residual_change) != 1L || length(approximation_error) != 1L ||
      length(h0) != 1L || any(!is.finite(values)) || residual_change < 0 ||
      approximation_error < 0 || h0 <= 0) {
    stop("`residual_change` and `approximation_error` must be single finite nonnegative numbers, and `h0` positive.",
         call. = FALSE)
  }
  distance <- bias_distance(object, gamma = gamma)$contrast
  radius <- residual_change * distance / h0^gamma + 2 * approximation_error
  data.frame(
    contrast = names(object$estimate),
    estimate = unname(object$estimate),
    standard_lower = unname(object$ci_lower),
    standard_upper = unname(object$ci_upper),
    bias_distance = unname(distance),
    radius = unname(radius),
    lower = unname(object$ci_lower - radius),
    upper = unname(object$ci_upper + radius),
    stringsAsFactors = FALSE
  )
}

#' @rdname bias-aware
#' @export
bias_aware_grid <- function(object, residual_change_sd = c(0, 0.05, 0.10),
                            approximation_error_sd = c(0, 0.01, 0.025),
                            outcome_scale = NULL, h0 = 1, gamma = 1) {
  design <- .bcgpsm_require_bias_aware(object, need_interval = TRUE)
  if (is.null(outcome_scale)) outcome_scale <- stats::sd(design$outcome)
  if (!is.numeric(outcome_scale) || length(outcome_scale) != 1L ||
      !is.finite(outcome_scale) || outcome_scale <= 0) {
    stop("`outcome_scale` must be one positive number.", call. = FALSE)
  }
  grid_values <- c(residual_change_sd, approximation_error_sd)
  if (!is.numeric(grid_values) || any(!is.finite(grid_values)) || any(grid_values < 0)) {
    stop("Grid values must be finite and nonnegative.", call. = FALSE)
  }
  grid <- expand.grid(residual_change_sd = sort(unique(residual_change_sd)),
                      approximation_error_sd = sort(unique(approximation_error_sd)),
                      KEEP.OUT.ATTRS = FALSE)
  rows <- lapply(seq_len(nrow(grid)), function(i) {
    out <- bias_aware_interval(object,
                               residual_change = grid$residual_change_sd[i] * outcome_scale,
                               approximation_error = grid$approximation_error_sd[i] * outcome_scale,
                               h0 = h0, gamma = gamma)
    cbind(residual_change_sd = grid$residual_change_sd[i],
          approximation_error_sd = grid$approximation_error_sd[i],
          residual_change = grid$residual_change_sd[i] * outcome_scale,
          approximation_error = grid$approximation_error_sd[i] * outcome_scale,
          out)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  attr(out, "outcome_scale") <- outcome_scale
  out
}
