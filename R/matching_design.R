#' Retrieve the design used by a BC.GPSM fit
#'
#' Returns the actual out-of-fold predictions and donor graph retained during
#' fitting. No model or match is recomputed. The original three result-list
#' components are preserved; the design is stored as an attribute.
#'
#' @param object A fitted `bcgpsm` object returned by [BC.GPSM()].
#'
#' @return A list with retained input `row_index`, `treatment`, `outcome`, and
#' `covariates`; evaluation `fold_id`; `probabilities_raw` and `probabilities`
#' (observations by treatments); `loggps_raw` and `loggps` (observations by
#' log-ratio coordinates, labelled in `coordinate_labels` against
#' `coordinate_reference`; `loggps` is capped only for pooled matching);
#' `outcome_predictions` (treatments by observations); `matching_scope`; and
#' the actual matching `coordinates` (unscaled for within-fold matching,
#' scaled or whitened for pooled matching).
#' `matches` and `distances` are lists by target treatment, each an observations
#' by donors matrix. Indices refer to retained rows; use `row_index` to map them
#' to the input. Target-arm observations store their own index and distance zero
#' in the first column, with remaining entries missing.
#' `reuse_counts` and `weights` are treatments by observations. Counts exclude
#' self use; target-arm weights are `1 + reuse_counts / match_ratio`, and other
#' weights are zero. Each treatment's weights sum to the retained sample size.
#' `psi` and `tau` retain the treatment and contrast contributions, respectively.
#' `clipping` identifies the estimator's probability-floor and coordinate-cap
#' operations. `probabilities_raw` are the inputs returned by
#' [pmatch_fit_ps_fold()]; learner-specific clamping may already have occurred.
#' `bootstrap` records the inference mode, multiplier scheme, actual draw count,
#' level, seed and starting RNG state (NULL if no intervals were requested).
#' Coordinate and geometry summaries record operational warning flags.
#'
#' @details
#' Saving the fitted object also saves its retained analysis variables and
#' observation-level design. Older objects without a stored design must be
#' refitted to use this accessor. Within-fold matching selects every donor from
#' the recipient's own fold and resolves equal distances by the lowest row
#' index. Pooled matching follows `RANN::nn2()` on the supplied row order, so
#' its exact ties need not be invariant to reordering. Inspect the stored graph
#' when ties matter.
#'
#' @export
matching_design <- function(object) {
  .validate_bcgpsm(object)
  design <- attr(object, "design", exact = TRUE)
  if (!is.list(design) || !identical(design$version, 1L)) {
    stop("This object has no retained matching design. Refit with the current package to use matching_design().",
         call. = FALSE)
  }
  n <- length(design$row_index)
  k <- nlevels(design$treatment)
  if (n != nobs(object) || length(design$fold_id) != n ||
      !identical(dim(design$probabilities), c(n, k)) ||
      !identical(dim(design$weights), c(k, n)) ||
      length(design$matches) != k) {
    stop("The retained matching design has inconsistent dimensions.", call. = FALSE)
  }
  design
}

#' Summarize diagnostics from the fitted matching design
#'
#' Computes overlap, balance, match-distance, and donor-reuse summaries using
#' [matching_design()]. It does not refit nuisances or rematch observations.
#'
#' @param object A fitted `bcgpsm` object with a retained design.
#'
#' @return A list of data frames: `balance_pairwise`, `balance_max`,
#' `probability_summary`, `overlap_coordinates`, `match_distance_summary`, and
#' `reuse_summary`, `target_balance`, `multiplier`, `coordinate_summary`, and
#' `geometry_summary`. Pairwise balance compares each pair of treatment-arm covariate means
#' before matching and the two donor-weighted means after matching. Both use
#' the same pre-match pooled within-arm standard deviation. Factor covariates
#' are expanded by `model.matrix()`. Zero pooled variation gives zero SMD when
#' the mean difference is zero, and infinite SMD otherwise.
#'
#' @details
#' `target_balance` compares each unweighted or donor-weighted treatment arm
#' with the same unweighted pooled-target mean. All arms and both stages use
#' the pooled-target sample standard deviation before matching. This differs
#' from the pairwise within-arm denominator. Normalized weights do not imply
#' representativeness of the target population.
#'
#' `multiplier$conditional_sd` is exactly
#' \eqn{\sqrt{\sum_i (g_i-\bar g)^2}/n} for a stored contrast's contributions
#' \eqn{g_i}. For the within-fold estimator \eqn{\bar g} is the mean of the
#' observation's own fold, which gives the multiplier standard error of that
#' estimator; for pooled matching it is the overall mean, and the value is
#' conditional variation of frozen contributions rather than a validated
#' sampling standard error. It is available without requesting intervals.
#'
#' A coordinate is flagged near-constant when its positive sample SD is at most
#' `sqrt(.Machine$double.eps) * max(1, max(abs(x)))`; nonzero scaling is unchanged.
#' Geometry flags use a duplicate donor-coordinate fraction of at least 25
#' percent, a largest donor weight share of at least 50 percent with at least
#' 10 donors, or ESS divided by donor count at most 10 percent. These operational
#' flags are not statistical decision rules. Coordinate duplication and zero
#' cross-arm distance summaries do not enumerate every equal-distance tie.
#' RANN's existing row-order-dependent tie selection is unchanged; a lack of
#' warnings does not establish permutation stability or sufficient overlap.
#'
#' Donor weights include each target-arm observation once, plus cross-arm reuse
#' divided by the donor count. Thus these summaries also apply when more than
#' one donor is requested. The effective sample size is the squared sum of
#' weights divided by their squared sum. Balance describes the donor design;
#' it does not incorporate outcome-model adjustment or establish causal validity.
#' Practical overlap diagnostics do not verify a uniform positivity assumption.
#'
#' @examples
#' set.seed(1)
#' dat <- data.frame(trt = factor(rep(c("A", "B", "C"), each = 25)),
#'                   x = rnorm(75), y = rnorm(75))
#' fit <- BC.GPSM(dat, treatment = 1, treatment_ref = "A", covariate = 2,
#'                outcome = 3, outcome_model = "lm", boot_weight = "exp",
#'                nboot = 20)
#' design <- matching_design(fit)
#' head(design$fold_id)
#' matching_diagnostics(fit)$reuse_summary
#' matching_diagnostics(fit)$balance_max
#' @export
matching_diagnostics <- function(object) {
  d <- matching_design(object)
  lev <- levels(d$treatment)
  n <- length(d$treatment)
  x <- stats::model.matrix(~ . - 1, data = d$covariates)
  pairs <- utils::combn(lev, 2L, simplify = FALSE)
  standardized <- function(delta, denominator) {
    out <- delta / denominator
    out[denominator == 0 & delta == 0] <- 0
    out
  }
  balance <- do.call(rbind, lapply(pairs, function(pair) {
    a <- which(d$treatment == pair[1L]); b <- which(d$treatment == pair[2L])
    denominator <- sqrt((apply(x[a, , drop = FALSE], 2L, stats::var) +
                           apply(x[b, , drop = FALSE], 2L, stats::var)) / 2)
    before <- standardized(colMeans(x[b, , drop = FALSE]) -
                             colMeans(x[a, , drop = FALSE]), denominator)
    weighted <- function(t) drop(x = crossprod(d$weights[t, ], x)) /
      sum(d$weights[t, ])
    after <- standardized(weighted(pair[2L]) - weighted(pair[1L]), denominator)
    rbind(data.frame(pair = paste(pair[2L], "vs", pair[1L]),
                     covariate = colnames(x), sample = "Before",
                     smd = before, abs_smd = abs(before)),
          data.frame(pair = paste(pair[2L], "vs", pair[1L]),
                     covariate = colnames(x), sample = "After",
                     smd = after, abs_smd = abs(after)))
  }))
  rownames(balance) <- NULL
  balance_max <- stats::aggregate(abs_smd ~ covariate + sample, balance,
                                   FUN = max, na.action = stats::na.pass)
  target_mean <- colMeans(x)
  target_sd <- apply(x, 2L, stats::sd)
  target_balance <- do.call(rbind, lapply(lev, function(t) {
    before <- colMeans(x[d$treatment == t, , drop = FALSE])
    after <- drop(crossprod(d$weights[t, ], x)) / sum(d$weights[t, ])
    do.call(rbind, lapply(c("Before", "After"), function(sample) {
      mean <- if (sample == "Before") before else after
      smd <- standardized(mean - target_mean, target_sd)
      data.frame(treatment = t, covariate = colnames(x), sample = sample,
                 mean = unname(mean), target_mean = unname(target_mean),
                 denominator = unname(target_sd), smd = unname(smd), abs_smd = unname(abs(smd)))
    }))
  }))
  attr(target_balance, "denominator") <- "Unweighted pooled-target sample standard deviation, fixed before matching."
  within_fold <- identical(d$matching_scope, "fold")
  conditional_sd <- if (within_fold) {
    sqrt(rowSums(.bcgpsm_fold_centred_phi(d$tau, d$fold_id)^2))
  } else .bcgpsm_multiplier_sd(d$tau)
  multiplier <- data.frame(contrast = rownames(d$tau),
                           conditional_sd = unname(conditional_sd),
                           distribution = if (within_fold) "exp or normal" else "exp or multinom",
                           scope = if (within_fold) "Conditional SD of the fold-centered contributions (the multiplier standard error of the within-fold estimator)." else
                             "Exact conditional variation of frozen contributions; not a validated sampling standard error.")
  probability <- do.call(rbind, lapply(seq_along(lev), function(k) {
    z <- d$probabilities[, k]
    data.frame(treatment = lev[k], minimum = min(z),
               q01 = unname(stats::quantile(z, 0.01)),
               q05 = unname(stats::quantile(z, 0.05)),
               median = stats::median(z),
               proportion_below_0_05 = mean(z < 0.05),
               proportion_at_clip = mean(d$probabilities_raw[, k] <= d$clipping$probability_floor),
               proportion_floor_applied = mean(d$clipping$probability_floor_applied[, k]))
  }))
  overlap <- do.call(rbind, lapply(seq_len(ncol(d$loggps)), function(k) {
    label <- if (!is.null(d$coordinate_labels)) d$coordinate_labels[k] else paste(lev[k + 1L], "vs", lev[1L])
    data.frame(coordinate = label,
               observed_arm = as.character(d$treatment), value = d$loggps[, k])
  }))
  distances <- do.call(rbind, lapply(lev, function(t) {
    z <- as.numeric(d$distances[[t]][d$treatment != t, , drop = FALSE])
    data.frame(target = t, minimum = min(z),
               q25 = unname(stats::quantile(z, 0.25)), median = stats::median(z),
               q75 = unname(stats::quantile(z, 0.75)),
               q95 = unname(stats::quantile(z, 0.95)),
               q99 = unname(stats::quantile(z, 0.99)), maximum = max(z))
  }))
  reuse <- do.call(rbind, lapply(lev, function(t) {
    w <- d$weights[t, d$treatment == t]
    top <- max(1L, ceiling(0.01 * length(w)))
    data.frame(target = t, donors = length(w), total_weight = sum(w),
               maximum_reuse_weight = max(w),
               q95_reuse_weight = unname(stats::quantile(w, 0.95)),
               q99_reuse_weight = unname(stats::quantile(w, 0.99)),
               effective_sample_size = sum(w)^2 / sum(w^2),
               top_one_percent_weight_share = sum(sort(w, decreasing = TRUE)[seq_len(top)]) / sum(w))
  }))
  list(balance_pairwise = balance, balance_max = balance_max,
       probability_summary = probability, overlap_coordinates = overlap,
       match_distance_summary = distances, reuse_summary = reuse,
       target_balance = target_balance, multiplier = multiplier,
       coordinate_summary = if (is.null(d$coordinate_summary)) .bcgpsm_coordinate_health(d$coordinates) else d$coordinate_summary,
       geometry_summary = if (is.null(d$geometry_summary)) .bcgpsm_geometry_summary(d$coordinates, d$treatment, d$distances, d$weights) else d$geometry_summary)
}
