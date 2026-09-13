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

.bcgpsm_multiplier_intervals <- function(tau, nboot, boot_weight) {
  n <- ncol(tau)
  delta <- matrix(NA_real_, nrow = nboot, ncol = nrow(tau))
  tau_t <- t(tau)
  for (b in seq_len(nboot)) {
    w <- if (boot_weight == "exp") stats::rexp(n, rate = 1) else
      as.numeric(stats::rmultinom(1, size = n, prob = rep(1 / n, n)))
    delta[b, ] <- drop(crossprod(w - mean(w), tau_t)) / n
  }
  list(ci_lower = rowMeans(tau) - apply(delta, 2L, stats::quantile, 0.975, names = FALSE),
       ci_upper = rowMeans(tau) - apply(delta, 2L, stats::quantile, 0.025, names = FALSE))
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
