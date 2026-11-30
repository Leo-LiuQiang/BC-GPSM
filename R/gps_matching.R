#' GPS- or Covariate-matching ATE estimator (numeric-column interface)
#'
#' For cross-fitted estimation, use [BC.GPSM()]. This lower-level function does
#' not construct out-of-fold predictions. Its stored-contribution bootstrap
#' supplies nominal pointwise intervals; see [BC.GPSM()] for inference scope.
#'
#' By default donors come from the whole sample, GPS coordinates are
#' standardized, and equal-distance donors follow `RANN::nn2()` and the
#' supplied row order (the pre-0.2.0 behavior). Supplying `fold_id` restricts
#' every observation's donors to its own fold, as in the within-fold estimator
#' of [BC.GPSM()]. `coordinates` supplies the matching coordinates directly,
#' `scale_coordinates = FALSE` matches on them unscaled, and `ties = "first"`
#' resolves equal distances by the lowest row index.
#'
#' @param data        Data frame
#' @param treatment   Column index of the treatment variable (factor)
#' @param outcome     Column index of the outcome variable
#' @param pred        pred K x n matrix of m_k(X) predictions aligned with rows of data
#' @param contrast    C(K, 2) x K contrast matrix from build_contrast()
#' @param nboot       Number of bootstrap replications (only used if do_boot=TRUE; can be NULL otherwise)
#' @param match_on    'gps' (default) or 'covariates'
#' @param covariate   Numeric vector of covariate column indices (required if match_on='covariates')
#' @param cov_distance 'euclidean' or 'mahalanobis' (only for match_on='covariates')
#' @param standardize Logical; standardize covariate features before matching
#' @param ridge       Small ridge for covariance in Mahalanobis whitening
#' @param match_ratio Integer >= 1; number of matches per unit per target group
#' @param return_tau  Logical; if TRUE, also return contrast contributions `tau`
#'   and treatment contributions `psi`.
#' @param do_boot Logical; FALSE by default. TRUE explicitly requests experimental
#'   nominal pointwise multiplier intervals and emits an inference warning.
#'   No nuisance model or donor graph is refitted; FALSE leaves ci_* as NA.
#' @param boot_weight Multiplier scheme: 'exp' (default) or 'multinom'.
#' @param bootstrap_seed Nonnegative integer seed (default 12345); NULL continues
#'   the caller's stream. Caller RNG state is restored on return or error.
#' @param return_design Logical; retain the actual matching coordinates, donor
#'   indices, distances, cross-arm reuse counts, and donor weights.
#' @param fold_id Optional integer fold labels, one per row of `data`. When
#'   supplied, donors are selected only from the recipient's own fold; every
#'   fold must contain at least `match_ratio` observations of every arm that
#'   has recipients in that fold. `NULL` (default) matches over the whole sample.
#' @param coordinates Optional numeric matrix of GPS matching coordinates with
#'   one row per row of `data`. `NULL` (default) reads the `loggps_*` columns.
#'   Used only when `match_on = "gps"`.
#' @param scale_coordinates Logical; standardize GPS coordinates before
#'   matching (default `TRUE`, the pre-0.2.0 behavior). The within-fold
#'   estimator of [BC.GPSM()] uses `FALSE`.
#' @param ties `"rann"` (default) keeps `RANN::nn2()` ordering among equal
#'   distances; `"first"` selects equal-distance donors by the lowest row index,
#'   which makes the selection independent of the search tree.
#'
#' @return A list with `estimate`, `ci_lower`, and `ci_upper`; optionally
#'   `tau` and `psi` when `return_tau = TRUE`, and `design` when
#'   `return_design = TRUE`. The design stores actual coordinates, donor indices,
#'   distances, cross-arm reuse counts, and donor weights. Each target-arm
#'   observation contributes itself once, plus cross-arm reuse divided by M.
#' @export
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
#' gps_dat <- gps_pre_process(
#'   dat,
#'   treatment = 1,
#'   treatment_ref = "A",
#'   covariate = 2:3,
#'   gps_model = "logit"
#' )
#' contrast <- build_contrast(levels(gps_dat$trt), ref = "A")
#' arm_means <- tapply(gps_dat$y, gps_dat$trt, mean)[levels(gps_dat$trt)]
#' pred <- matrix(rep(as.numeric(arm_means), each = nrow(gps_dat)),
#'   nrow = length(arm_means),
#'   byrow = TRUE
#' )
#'
#' gps_matching(
#'   data = gps_dat,
#'   treatment = 1,
#'   outcome = 4,
#'   pred = pred,
#'   contrast = contrast,
#'   do_boot = FALSE
#' )
gps_matching <- function(data,
                         treatment,
                         outcome,
                         pred,
                         contrast,
                         nboot = NULL,
                         match_on = c("gps","covariates"),
                         covariate = NULL,
                         cov_distance = c("mahalanobis","euclidean"),
                         standardize = FALSE,
                         ridge = 1e-8,
                         match_ratio = 1L,
                         return_tau = FALSE,
                         do_boot = FALSE,
                         boot_weight = c("exp","multinom"),
                         return_design = FALSE,
                         bootstrap_seed = 12345,
                         fold_id = NULL,
                         coordinates = NULL,
                         scale_coordinates = TRUE,
                         ties = c("rann", "first")) {

  restore_rng <- .bcgpsm_preserve_rng()
  on.exit(restore_rng(), add = TRUE)
  .bcgpsm_validate_seed(bootstrap_seed, "bootstrap_seed", allow_null = TRUE)

  if (!requireNamespace("RANN", quietly = TRUE)) {
    stop("Package 'RANN' is required for matching (RANN::nn2).")
  }

  match_on     <- match.arg(match_on)
  cov_distance <- match.arg(cov_distance)
  boot_weight  <- match.arg(boot_weight)
  ties         <- match.arg(ties)
  if (!is.logical(scale_coordinates) || length(scale_coordinates) != 1L || is.na(scale_coordinates)) {
    stop("`scale_coordinates` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(fold_id)) {
    if (!is.numeric(fold_id) || length(fold_id) != nrow(data) || anyNA(fold_id) ||
        any(!is.finite(fold_id)) || any(fold_id != floor(fold_id))) {
      stop("`fold_id` must contain one integer fold label per row of `data`.", call. = FALSE)
    }
    fold_id <- as.integer(fold_id)
  }

  if (!is.numeric(match_ratio) || length(match_ratio) != 1L || is.na(match_ratio) ||
      !is.finite(match_ratio) || match_ratio < 1 || match_ratio != floor(match_ratio)) {
    stop("`match_ratio` must be an integer greater than or equal to 1.", call. = FALSE)
  }
  match_ratio <- as.integer(match_ratio)

  if (isTRUE(do_boot)) {
    if (is.null(nboot) || length(nboot) != 1L || !is.finite(nboot) || nboot < 1 || nboot != floor(nboot)) {
      stop("When do_boot=TRUE, please provide a valid nboot (integer >= 1).")
    }
    nboot <- as.integer(nboot)
  } else {
    nboot <- 0L
  }

  n <- nrow(data)
  stopifnot(is.factor(data[[treatment]]))
  tlev <- levels(data[[treatment]])
  K <- length(tlev)

  ## pred sanity: K x n
  pred <- as.matrix(pred)
  if (nrow(pred) != K) stop("`pred` must have nrow = number of treatment levels K.")
  if (ncol(pred) != n) stop("`pred` must have ncol equal to nrow(data) within this fold.")

  ## outcome
  y <- .bcgpsm_outcome_numeric(data[[outcome]])$values

  ## --- Build matching feature matrix Z_all (n x d) ---
  if (match_on == "gps") {
    if (is.null(coordinates)) {
      loggps_cols <- integer(K - 1L)
      for (k in 2:K) {
        nm <- paste0("loggps_", tlev[k])
        idx <- match(nm, names(data))
        if (is.na(idx)) {
          stop(sprintf("Can't find %s (ensure gps_pre_process ran, and fold overwrote loggps_*).", nm))
        }
        loggps_cols[k - 1L] <- idx
      }
      Z_all <- as.matrix(data[, loggps_cols, drop = FALSE])
    } else {
      Z_all <- as.matrix(coordinates)
      if (!is.numeric(Z_all) || nrow(Z_all) != n || ncol(Z_all) < 1L) {
        stop("`coordinates` must be a numeric matrix with one row per row of `data`.", call. = FALSE)
      }
      if (is.null(colnames(Z_all))) colnames(Z_all) <- paste0("coordinate_", seq_len(ncol(Z_all)))
    }
    if (any(!is.finite(Z_all))) stop("Found non-finite loggps_* matching coordinates.", call. = FALSE)
    coordinate_health <- .bcgpsm_coordinate_health(Z_all)
    if (isTRUE(scale_coordinates)) {
      Z_all <- scale(Z_all)
      Z_all[is.na(Z_all)] <- 0
    }
    if (any(!is.finite(Z_all))) {
      stop("Found non-finite loggps_* in this fold. Did you overwrite fold-specific loggps_*?")
    }

  } else {
    if (is.null(covariate) || length(covariate) < 1L) {
      stop("When match_on='covariates', please provide `covariate` column indices.")
    }

    X <- stats::model.matrix(~ . - 1, data = data[, covariate, drop = FALSE])
    coordinate_health <- .bcgpsm_coordinate_health(X)

    keep <- which(apply(X, 2, function(v) stats::var(v) > 0))
    if (length(keep) == 0L) stop("All covariate columns have zero variance in this fold.")
    X <- X[, keep, drop = FALSE]

    if (isTRUE(standardize)) {
      X <- scale(X)
      X[is.na(X)] <- 0
    }

    if (cov_distance == "mahalanobis") {
      X <- .bcgpsm_mahalanobis_coordinates(X, ridge = ridge)
    }

    Z_all <- as.matrix(X)
  }

  if (any(coordinate_health$zero_variance | coordinate_health$near_constant)) {
    warning("Zero or near-constant matching coordinates detected. Zero-variance GPS coordinates contribute zero distance; nonzero scaling is unchanged. Inspect matching_diagnostics() and the retained donor graph.", call. = FALSE)
  }

  ## --- Indices by treatment ---
  T_fac <- data[[treatment]]
  idx_by_t <- lapply(tlev, function(tt) which(T_fac == tt))
  names(idx_by_t) <- tlev

  ## --- Build matches[[t]] for NOT-treated units only (treated units conceptually have J_t(i)={i}) ---
  matches <- vector("list", K)
  names(matches) <- tlev
  distances <- vector("list", K)
  names(distances) <- tlev

  # Matching blocks: the whole sample (pooled) or each fold (within-fold).
  blocks <- if (is.null(fold_id)) list(seq_len(n)) else split(seq_len(n), fold_id)

  for (k in seq_len(K)) {
    treated <- idx_by_t[[k]]

    if (length(treated) < match_ratio) {
      stop(sprintf("Not enough donors in arm '%s' for match_ratio=%d (only %d).",
                   tlev[k], match_ratio, length(treated)))
    }

    M <- min(match_ratio, length(treated))  # effective M in this arm

    # Initialize matches matrix (n x M) for consistency/debug; treated rows not used for omega counting
    mat <- matrix(NA_integer_, nrow = n, ncol = M)
    distance_mat <- matrix(NA_real_, nrow = n, ncol = M)

    for (b in seq_along(blocks)) {
      block <- blocks[[b]]
      donors <- block[T_fac[block] == tlev[k]]
      # We only need nearest neighbors for units with T != t
      not_t <- block[T_fac[block] != tlev[k]]
      if (length(not_t) == 0L) next
      if (length(donors) < M) {
        stop(sprintf(
          "Fold %s has %d observation%s in arm '%s', fewer than match_ratio = %d. Within-fold matching needs at least match_ratio donors of every arm in every fold; use fewer folds, fold_assignment = 'stratified', or more data.",
          names(blocks)[b], length(donors), if (length(donors) == 1L) "" else "s", tlev[k], M
        ), call. = FALSE)
      }
      Z_don <- Z_all[donors, , drop = FALSE]
      Z_q   <- Z_all[not_t, , drop = FALSE]

      if (ties == "first") {
        nearest <- .bcgpsm_nearest_first(Z_don, Z_q, M)
        nn <- nearest$index
        dd <- nearest$distance
      } else {
        nearest <- RANN::nn2(data = Z_don, query = Z_q, k = M,
                             treetype = "kd", searchtype = "priority")
        nn <- nearest$nn.idx
        dd <- nearest$nn.dists
        if (M == 1L) nn <- matrix(nn, nrow = length(not_t), ncol = 1L)
      }

      # Map donor-row indices back to global indices
      mat[not_t, ] <- matrix(donors[as.vector(nn)], nrow = length(not_t), ncol = M)
      distance_mat[not_t, ] <- matrix(dd, nrow = length(not_t), ncol = M)
    }

    # Enforce algorithmic convention J_t(i) = {i} for treated i
    # (store i in first column; remaining columns left NA to avoid accidental multi-count)
    mat[treated, 1L] <- treated
    distance_mat[treated, 1L] <- 0

    matches[[k]] <- mat
    distances[[k]] <- distance_mat
  }

  ## --- Compute psi_all (K x n) by the note formula (Step 4) ---
  psi_all <- matrix(NA_real_, nrow = K, ncol = n, dimnames = list(tlev, NULL))
  reuse_counts <- matrix(0L, nrow = K, ncol = n, dimnames = list(tlev, NULL))
  donor_weights <- matrix(0, nrow = K, ncol = n, dimnames = list(tlev, NULL))

  for (k in seq_len(K)) {
    treated <- idx_by_t[[k]]
    not_t   <- setdiff(seq_len(n), treated)
    M <- ncol(matches[[k]])  # effective M used in this arm

    # Count how often each i is used as a donor among NOT-treated units' matching sets
    match_count_not <- integer(n)
    if (length(not_t) > 0) {
      donor_mat <- matches[[k]][not_t, , drop = FALSE]
      donor_vec <- as.vector(donor_mat)
      donor_vec <- donor_vec[!is.na(donor_vec)]
      if (length(donor_vec) > 0) {
        match_count_not <- tabulate(donor_vec, nbins = n)
      }
    }

    # Cross-arm reuse contributes count/M. An observed target-arm outcome
    # contributes once, independently of M, giving total weight 1 + count/M.
    omega <- match_count_not / M

    coef_i <- 1 + omega
    reuse_counts[k, ] <- match_count_not
    donor_weights[k, treated] <- coef_i[treated]
    a_t <- as.numeric(pred[k, ])

    # psi_{t,i} = a_{t,i} + 1(T_i=t)*(1+omega_i)*(Y_i - a_{t,i})
    psi_all[k, ] <- a_t
    if (length(treated) > 0) {
      psi_all[k, treated] <- a_t[treated] + coef_i[treated] * (y[treated] - a_t[treated])
    }
  }

  ## --- Contrast estimates and per-unit contributions ---
  P <- nrow(contrast)
  tau_contrib <- matrix(NA_real_, nrow = P, ncol = n, dimnames = list(rownames(contrast), NULL))
  tau_hat <- numeric(P); names(tau_hat) <- rownames(contrast)

  for (p in seq_len(P)) {
    neg <- which(contrast[p, ] == -1)
    pos <- which(contrast[p, ] ==  1)
    if (length(neg) != 1L || length(pos) != 1L) stop("Each contrast row must have exactly one -1 and one +1.")
    tau_contrib[p, ] <- psi_all[pos, ] - psi_all[neg, ]
    tau_hat[p] <- mean(tau_contrib[p, ])
  }

  ## --- Optional bootstrap CI ---
  if (isTRUE(do_boot)) {
    warning(.bcgpsm_inference_scope(), call. = FALSE)
    if (!is.null(bootstrap_seed)) set.seed(bootstrap_seed)
    intervals <- .bcgpsm_multiplier_intervals(tau_contrib, nboot, boot_weight)
    ci_lower <- intervals$ci_lower
    ci_upper <- intervals$ci_upper
  } else {
    ci_lower <- rep(NA_real_, P)
    ci_upper <- rep(NA_real_, P)
  }

  geometry_summary <- .bcgpsm_geometry_summary(Z_all, T_fac, distances, donor_weights)
  if (any(geometry_summary$high_duplicate_coordinates | geometry_summary$high_concentration)) {
    warning(sprintf("High donor-coordinate duplication or weight concentration detected; equal-distance selection %s. Inspect the retained graph and matching_diagnostics().",
                    if (ties == "first") "takes the lowest row index" else "follows RANN row order"), call. = FALSE)
  }

  out <- list(
    estimate = stats::setNames(as.numeric(tau_hat), rownames(contrast)),
    ci_lower = stats::setNames(as.numeric(ci_lower), rownames(contrast)),
    ci_upper = stats::setNames(as.numeric(ci_upper), rownames(contrast))
  )

  if (isTRUE(return_tau)) {
    out$tau <- tau_contrib
    out$psi <- psi_all
  }
  if (isTRUE(return_design)) {
    out$design <- list(coordinates = Z_all, matches = matches,
                       distances = distances, reuse_counts = reuse_counts,
                       weights = donor_weights,
                       coordinate_summary = coordinate_health,
                       geometry_summary = geometry_summary)
  }

  out
}
