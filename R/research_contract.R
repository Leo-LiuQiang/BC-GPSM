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

.bcgpsm_multiplier_sd <- function(tau) {
  centered <- sweep(tau, 1L, rowMeans(tau), "-")
  sqrt(rowSums(centered^2)) / ncol(tau)
}

# Pooled (pre-0.2.0) multiplier intervals: weights centred by their sample mean,
# which centres the contributions over the whole sample. With level = 0.95 and
# boot_weight "exp" or "multinom" this reproduces earlier versions exactly.
.bcgpsm_multiplier_intervals <- function(tau, nboot, boot_weight, level = 0.95) {
  n <- ncol(tau)
  delta <- matrix(NA_real_, nrow = nboot, ncol = nrow(tau))
  tau_t <- t(tau)
  for (b in seq_len(nboot)) {
    w <- switch(boot_weight,
                exp = stats::rexp(n, rate = 1),
                normal = stats::rnorm(n),
                multinom = as.numeric(stats::rmultinom(1, size = n, prob = rep(1 / n, n))))
    delta[b, ] <- drop(crossprod(w - mean(w), tau_t)) / n
  }
  .bcgpsm_basic_interval(rowMeans(tau), delta, level)
}

# Tail probabilities from a rounded alpha, so that level = 0.95 gives exactly
# the probabilities 0.025 and 0.975 (1 - 0.95 is not exactly 0.05 in floating
# point).
.bcgpsm_tail_probabilities <- function(level) {
  alpha <- round(1 - level, 12)
  c(lower = alpha / 2, upper = 1 - alpha / 2)
}

# Fold-centred contributions scaled by 1/n (eq. 8 of the methodological
# manuscript): each fold's contributions are centred by that fold's mean.
.bcgpsm_fold_centred_phi <- function(tau, fold_id) {
  tau <- as.matrix(tau)
  centred <- tau
  for (b in unique(fold_id)) {
    ids <- which(fold_id == b)
    centred[, ids] <- tau[, ids, drop = FALSE] - rowMeans(tau[, ids, drop = FALSE])
  }
  centred / ncol(tau)
}

# Multiplier draws for the within-fold estimator: independent Exp(1) - 1 or
# N(0, 1) multipliers applied to fold-centred contributions. Draws are generated
# in blocks whose columns follow the draw-by-draw order of the reference code,
# so the same seed gives the same draws. Returns the nboot x P perturbations.
.bcgpsm_fold_multiplier_draws <- function(tau, fold_id, nboot, boot_weight) {
  phi_t <- t(.bcgpsm_fold_centred_phi(tau, fold_id))  # n x P
  n <- nrow(phi_t)
  delta <- matrix(NA_real_, nrow = nboot, ncol = ncol(phi_t), dimnames = list(NULL, colnames(phi_t)))
  block <- max(1L, min(nboot, floor(4e6 / max(1L, n))))
  start <- 1L
  while (start <= nboot) {
    m <- min(block, nboot - start + 1L)
    xi <- if (boot_weight == "exp") matrix(stats::rexp(n * m), nrow = n, ncol = m) - 1 else
      matrix(stats::rnorm(n * m), nrow = n, ncol = m)
    for (j in seq_len(m)) delta[start + j - 1L, ] <- colSums(phi_t * xi[, j])
    start <- start + m
  }
  delta
}

.bcgpsm_basic_interval <- function(estimate, delta, level) {
  probs <- .bcgpsm_tail_probabilities(level)
  list(ci_lower = estimate - apply(delta, 2L, stats::quantile, probs[["upper"]], names = FALSE),
       ci_upper = estimate - apply(delta, 2L, stats::quantile, probs[["lower"]], names = FALSE))
}

.bcgpsm_fold_multiplier_intervals <- function(tau, fold_id, nboot, boot_weight, level = 0.95) {
  delta <- .bcgpsm_fold_multiplier_draws(tau, fold_id, nboot, boot_weight)
  .bcgpsm_basic_interval(rowMeans(tau), delta, level)
}

.bcgpsm_validate_level <- function(level) {
  if (!is.numeric(level) || length(level) != 1L || is.na(level) || !is.finite(level) ||
      level <= 0 || level >= 1) {
    stop("`level` must be one number strictly between 0 and 1.", call. = FALSE)
  }
  invisible(TRUE)
}

.bcgpsm_coordinate_health <- function(x) {
  sd <- apply(x, 2L, stats::sd)
  magnitude <- apply(abs(x), 2L, max)
  data.frame(coordinate = colnames(x), sd = unname(sd),
             zero_variance = unname(sd == 0),
             near_constant = unname(sd > 0 & sd <= sqrt(.Machine$double.eps) * pmax(1, magnitude)))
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

.bcgpsm_geometry_summary <- function(coordinates, treatment, distances, weights) {
  do.call(rbind, lapply(levels(treatment), function(t) {
    z <- coordinates[treatment == t, , drop = FALSE]
    repeated <- duplicated(z) | duplicated(z, fromLast = TRUE)
    w <- weights[t, treatment == t]
    ess <- sum(w)^2 / sum(w^2)
    duplicate_fraction <- mean(repeated)
    share <- max(w) / sum(w)
    data.frame(target = t, duplicate_donor_coordinate_fraction = duplicate_fraction,
               zero_cross_arm_distance_fraction = mean(distances[[t]][treatment != t, , drop = FALSE] == 0),
               largest_donor_weight_share = share, effective_sample_size_fraction = ess / length(w),
               high_duplicate_coordinates = duplicate_fraction >= 0.25,
               high_concentration = (length(w) >= 10L && share >= 0.50) || ess / length(w) <= 0.10)
  }))
}
