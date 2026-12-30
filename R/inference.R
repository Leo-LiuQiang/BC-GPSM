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

# Save the exact start of the bootstrap stream for later replay.
.bcgpsm_bootstrap_rng <- function(seed) {
  if (!is.null(seed)) set.seed(seed)
  if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) stats::runif(1L)
  get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
}

# Centered multiplier weights use one block of n weights per draw, in the
# same order as .bcgpsm_multiplier_intervals().
.bcgpsm_bin_multiplier_weights <- function(n, nboot, boot_weight) {
  if (boot_weight == "exp") {
    W <- matrix(stats::rexp(n * nboot, rate = 1), nrow = nboot, ncol = n, byrow = TRUE)
  } else if (boot_weight == "normal") {
    W <- matrix(stats::rnorm(n * nboot), nrow = nboot, ncol = n, byrow = TRUE)
  } else {
    W <- matrix(NA_real_, nrow = nboot, ncol = n)
    for (b in seq_len(nboot)) {
      W[b, ] <- as.numeric(stats::rmultinom(1, size = n, prob = rep(1 / n, n)))
    }
  }
  W - rowMeans(W)
}

.bcgpsm_bin_risk_status <- function(mu) {
  ifelse(!is.finite(mu) | mu < 0 | mu > 1, "risk_outside_unit_interval",
         ifelse(mu == 0 | mu == 1, "boundary_risk", "ok"))
}

# Risks, RD, RR and OR with statuses, standard errors on the analysis scale
# (identity for risks and RD, log for RR and OR), and optional intervals.
# `delta` holds multiplier perturbations of the arm risks (nboot x K). With
# `fold_id`, contributions are centered within folds (within-fold estimator);
# without it, over the whole sample (pooled matching, as before 0.2.0).
.bcgpsm_bin_effects <- function(psi, risk, contrast, inference = "none", delta = NULL,
                                fold_id = NULL, level = 0.95) {
  n <- ncol(psi)
  lev <- rownames(psi)
  probs <- .bcgpsm_tail_probabilities(level)
  z <- stats::qnorm(probs[["upper"]])
  wald <- inference %in% c("wald", "experimental_wald")
  multiplier <- inference %in% c("multiplier", "experimental_multiplier")
  msd <- if (is.null(fold_id)) function(g) sqrt(sum((g - mean(g))^2)) / n else
    function(g) sqrt(sum((g - stats::ave(g, fold_id))^2)) / n
  basic <- function(theta, theta_draws) {
    d <- theta_draws - theta
    d <- d[is.finite(d)]
    if (!length(d) || !is.finite(theta)) return(c(NA_real_, NA_real_))
    c(theta - stats::quantile(d, probs[["upper"]], names = FALSE),
      theta - stats::quantile(d, probs[["lower"]], names = FALSE))
  }
  risk_draws <- if (is.null(delta)) NULL else sweep(delta, 2L, risk, "+")
  rows <- list()
  add_row <- function(scale, parameter, estimate, se, se_scale, interval, status, invalid) {
    rows[[length(rows) + 1L]] <<- data.frame(
      scale = scale, parameter = parameter, estimate = estimate, se = se,
      se_scale = se_scale, ci_lower = interval[1L], ci_upper = interval[2L],
      status = status, invalid_draw_fraction = invalid, stringsAsFactors = FALSE
    )
  }
  risk_status <- .bcgpsm_bin_risk_status(risk)
  for (k in seq_along(lev)) {
    se <- msd(psi[k, ])
    interval <- c(NA_real_, NA_real_)
    if (wald) interval <- risk[k] + c(-1, 1) * z * se
    if (multiplier) interval <- basic(risk[k], risk_draws[, k])
    add_row("risk", lev[k], unname(risk[k]), se, "identity", interval, risk_status[k],
            if (is.null(risk_draws)) NA_real_ else 0)
  }
  for (p in seq_len(nrow(contrast))) {
    a <- which(contrast[p, ] == 1)
    b <- which(contrast[p, ] == -1)
    name <- rownames(contrast)[p]
    mu_a <- unname(risk[a])
    mu_b <- unname(risk[b])
    st <- c(risk_status[a], risk_status[b])
    pair_status <- if (any(st == "risk_outside_unit_interval")) "risk_outside_unit_interval" else
      if (any(st == "boundary_risk")) "boundary_risk" else "ok"

    # Risk difference: defined for any finite risks; flagged if a risk is invalid.
    g <- psi[a, ] - psi[b, ]
    se <- msd(g)
    interval <- c(NA_real_, NA_real_)
    if (wald) interval <- (mu_a - mu_b) + c(-1, 1) * z * se
    if (multiplier) {
      interval <- basic(mu_a - mu_b, risk_draws[, a] - risk_draws[, b])
    }
    add_row("RD", name, mu_a - mu_b, se, "identity", interval,
            if (pair_status == "risk_outside_unit_interval") pair_status else "ok",
            if (is.null(risk_draws)) NA_real_ else 0)

    # Risk ratio and odds ratio from the marginal risks.
    for (scale in c("RR", "OR")) {
      value <- NA_real_
      se <- NA_real_
      interval <- c(NA_real_, NA_real_)
      invalid <- NA_real_
      status <- pair_status
      if (pair_status != "risk_outside_unit_interval") {
        if (scale == "RR") {
          if (mu_b > 0) value <- mu_a / mu_b
          ok <- mu_a > 0 && mu_b > 0
          if (!ok && mu_b > 0) status <- "boundary_risk"
          if (ok) status <- "ok"
          transform <- function(m) log(m)
          deriv <- function(m) 1 / m
        } else {
          if (mu_b > 0 && mu_b < 1 && mu_a < 1) {
            value <- (mu_a / (1 - mu_a)) / (mu_b / (1 - mu_b))
          }
          ok <- mu_a > 0 && mu_a < 1 && mu_b > 0 && mu_b < 1
          if (ok) status <- "ok" else status <- "boundary_risk"
          transform <- function(m) stats::qlogis(m)
          deriv <- function(m) 1 / (m * (1 - m))
        }
        if (ok) {
          theta <- transform(mu_a) - transform(mu_b)
          g <- psi[a, ] * deriv(mu_a) - psi[b, ] * deriv(mu_b)
          se <- msd(g)
          if (wald) interval <- exp(theta + c(-1, 1) * z * se)
          if (multiplier) {
            ra <- risk_draws[, a]
            rb <- risk_draws[, b]
            valid <- if (scale == "RR") ra > 0 & rb > 0 else ra > 0 & ra < 1 & rb > 0 & rb < 1
            draws_theta <- rep(NA_real_, length(ra))
            draws_theta[valid] <- transform(ra[valid]) - transform(rb[valid])
            invalid <- mean(!valid)
            interval <- exp(basic(theta, draws_theta))
          }
        }
      }
      add_row(scale, name, value, se, "log", interval, status, invalid)
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
