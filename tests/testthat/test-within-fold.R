test_that("within-fold matching reproduces a hand-computed fixed-prediction estimator", {
  # Unequal folds and overlapping scores without within-fold distance ties
  # (the reference example of the methodological manuscript's code).
  levels <- c("A", "B", "C")
  fold_id <- rep(1:2, c(6L, 7L))
  score <- rbind(
    c(0.0, 0.0), c(4.0, 1.0), c(1.1, 0.2), c(3.0, 1.3), c(0.3, 1.0), c(3.8, 0.3),
    c(0.1, 0.1), c(4.2, 1.1), c(1.2, 0.4), c(3.1, 1.2), c(0.4, 0.9), c(3.9, 0.5),
    c(2.1, 0.8)
  )
  trt <- factor(rep(levels, c(2, 2, 2)), levels = levels)[c(1:6, 1:6, 6)]
  y <- c(2, 7, 1, 8, 5, 4, 3, 10, 2, 11, 6, 1, 9)
  x <- seq_along(fold_id)
  pred <- rbind(A = 0.3 * x + fold_id, B = 1 + 0.2 * x - fold_id, C = 2 + 0.1 * x + 2 * fold_id)
  dat <- data.frame(trt = trt, y = y)
  fit <- gps_matching(dat, 1, 2, pred, build_contrast(levels, ref = "A"),
                      return_tau = TRUE, return_design = TRUE, fold_id = fold_id,
                      coordinates = score, scale_coordinates = FALSE, ties = "first")
  n <- length(y)
  imputed <- t(pred)
  weight <- matrix(0, n, 3L, dimnames = list(NULL, levels))
  for (a in seq_along(levels)) {
    observed <- trt == levels[a]
    imputed[observed, a] <- y[observed]
    used <- integer(n)
    for (i in which(!observed)) {
      candidates <- which(observed & fold_id == fold_id[i])
      distance <- sqrt(rowSums(sweep(score[candidates, , drop = FALSE], 2L, score[i, ], "-")^2))
      j <- candidates[which.min(distance)]
      used[j] <- used[j] + 1L
      imputed[i, a] <- y[j] - pred[a, j] + pred[a, i]
      expect_identical(fit$design$matches[[levels[a]]][i, 1L], j)
      expect_equal(fit$design$distances[[levels[a]]][i, 1L], min(distance), tolerance = 1e-12)
    }
    weight[observed, a] <- 1 + used[observed]
  }
  means <- colMeans(imputed)
  expect_equal(unname(fit$estimate),
               unname(c(means["B"] - means["A"], means["C"] - means["A"], means["C"] - means["B"])),
               tolerance = 1e-12)
  expect_equal(unname(t(fit$design$weights)), unname(weight))
  for (b in 1:2) {
    expect_equal(unname(rowSums(fit$design$weights[, fold_id == b, drop = FALSE])), rep(sum(fold_id == b), 3L))
  }

  # Fold-centered multiplier draws: Exp(1) - 1 weights, drawn draw by draw.
  centred <- fit$tau
  for (b in 1:2) {
    centred[, fold_id == b] <- fit$tau[, fold_id == b] - rowMeans(fit$tau[, fold_id == b, drop = FALSE])
  }
  set.seed(934)
  xi <- matrix(stats::rexp(n * 29L) - 1, n, 29L)
  manual <- t(centred %*% xi / n)
  set.seed(934)
  draws <- BC.GPSM:::.bcgpsm_fold_multiplier_draws(fit$tau, fold_id, 29L, "exp")
  expect_equal(unname(draws), unname(manual), tolerance = 1e-14)
})

test_that("equal distances go to the lowest row index, also beyond the candidate list", {
  n_donor <- 30L
  dat <- data.frame(trt = factor(c(rep("A", n_donor), "B", "B"), levels = c("A", "B")),
                    y = seq_len(n_donor + 2L))
  coordinates <- matrix(c(rep(1, n_donor), 0, 5), ncol = 1L)
  pred <- matrix(0, 2L, n_donor + 2L, dimnames = list(c("A", "B"), NULL))
  fit <- suppressWarnings(gps_matching(dat, 1, 2, pred, build_contrast(c("A", "B"), "A"),
                                       match_ratio = 2L, return_design = TRUE,
                                       coordinates = coordinates, scale_coordinates = FALSE,
                                       ties = "first"))
  # Thirty donors tie, more than the candidate list RANN returns (M + 10).
  expect_identical(unname(fit$design$matches$A[n_donor + 1L, ]), c(1L, 2L))
  expect_identical(unname(fit$design$matches$A[n_donor + 2L, ]), c(1L, 2L))
  expect_equal(unname(fit$design$distances$A[n_donor + 2L, ]), c(4, 4))
  nearest <- BC.GPSM:::.bcgpsm_nearest_first(matrix(c(3, 1, 1, 2, 1)), matrix(c(1, 2.5)), 2L)
  expect_identical(nearest$index, rbind(c(2L, 3L), c(1L, 4L)))
})

test_that("BC.GPSM defaults to two random folds, within-fold matching and a separate log-ratio reference", {
  dat <- make_three_arm_data(n_per_arm = 30, seed = 903)
  fit <- BC.GPSM(dat, 1, treatment_ref = "A", covariate = 2:3, outcome = 4,
                 outcome_model = "lm", nboot = 49)
  settings <- attr(fit, "metadata")$settings
  expect_identical(settings$folds, 2L)
  expect_identical(settings$matching_scope, "fold")
  expect_identical(settings$fold_assignment, "random")
  expect_identical(settings$alr_reference, "C")
  d <- matching_design(fit)
  set.seed(12345)
  expect_identical(d$fold_id, sample(rep(1:2, length.out = nrow(dat))))
  for (t in levels(d$treatment)) {
    ids <- which(d$treatment != t)
    expect_true(all(d$fold_id[d$matches[[t]][ids, 1L]] == d$fold_id[ids]))
  }
  expect_identical(d$coordinate_labels, c("A vs C", "B vs C"))
  other <- BC.GPSM(dat, 1, treatment_ref = "A", alr_reference = "B", covariate = 2:3,
                   outcome = 4, outcome_model = "lm", nboot = 49)
  expect_identical(matching_design(other)$coordinate_labels, c("A vs B", "C vs B"))
  expect_identical(names(other$estimate), names(fit$estimate))

  expect_error(BC.GPSM(dat, 1, covariate = 2:3, outcome = 4, outcome_model = "lm",
                       alr_reference = "Z"), "alr_reference")
  expect_error(BC.GPSM(dat, 1, covariate = 2:3, outcome = 4, outcome_model = "lm",
                       level = 1), "level")
  expect_error(BC.GPSM(dat, 1, covariate = 2:3, outcome = 4, outcome_model = "lm",
                       boot_weight = "multinom"), "independent multipliers")
  expect_error(BC.GPSM(dat, 1, covariate = 2:3, outcome = 4, outcome_model = "lm",
                       two_step_calibration = TRUE), "not part of the within-fold estimator")
  expect_warning(BC.GPSM(dat, 1, covariate = 2:3, outcome = 4, outcome_model = "lm",
                         inference = "experimental_multiplier", nboot = 19), "pre-0.2.0")

  narrow <- BC.GPSM(dat, 1, treatment_ref = "A", covariate = 2:3, outcome = 4,
                    outcome_model = "lm", nboot = 49, level = 0.9)
  expect_identical(colnames(confint(narrow)), c("5 %", "95 %"))
  expect_identical(colnames(confint(fit)), c("2.5 %", "97.5 %"))
  expect_true(all(narrow$ci_upper - narrow$ci_lower <= fit$ci_upper - fit$ci_lower))
  expect_error(confint(narrow, level = 0.95), "stores the 90% intervals")
})

test_that("pooled legacy settings reproduce version 0.1.0.9003 exactly", {
  # Reference values were computed with version 0.1.0.9003 (R 4.6.1,
  # aarch64-apple-darwin23) and are written as exact hexadecimal doubles; on
  # that platform the current results are bit-for-bit identical. The tolerance
  # only absorbs last-bit floating-point differences between platforms.
  exact <- 1e-8
  dat <- make_three_arm_data(n_per_arm = 30, seed = 901)
  fit <- suppressWarnings(BC.GPSM(dat, 1, treatment_ref = "A", covariate = 2:3, outcome = 4,
                                  outcome_model = "lm", matching_scope = "pooled", folds = 5,
                                  fold_assignment = "stratified",
                                  inference = "experimental_multiplier", nboot = 99))
  expect_equal(unname(fit$estimate), c(0x1.5cc7152284058p-2, 0x1.8326d33eb0befp-1, 0x1.a986915add786p-2),
               tolerance = exact)
  expect_equal(unname(fit$ci_lower), c(0x1.02a7d6acae7ap-7, 0x1.0a07b82ca35d2p-1, 0x1.4cad9c77d01e8p-4),
               tolerance = exact)
  expect_equal(unname(fit$ci_upper), c(0x1.387b95850f378p-1, 0x1.04564b94d4974p+0, 0x1.932a2983098c6p-1),
               tolerance = exact)
  datb <- make_binary_three_arm_data(n_per_arm = 40, seed = 902)
  binary <- suppressWarnings(BC.GPSM.binary(datb, 1, treatment_ref = "A", covariate = 2:3, outcome = 4,
                                            outcome_model = "logit", matching_scope = "pooled",
                                            folds = 5, fold_assignment = "stratified",
                                            inference = "none"))
  expect_equal(unname(binary$estimate), c(0x1.4c4c4c052ac86p-2, 0x1.bd7aa666d84ecp-3, -0x1.b63be346fa84p-4),
               tolerance = exact)
  expect_identical(attr(binary, "metadata")$settings$matching_scope, "pooled")
})

test_that("bias-aware intervals add the stated radius to the multiplier interval", {
  dat <- make_three_arm_data(n_per_arm = 30, seed = 904)
  fit <- BC.GPSM(dat, 1, treatment_ref = "A", covariate = 2:3, outcome = 4,
                 outcome_model = "lm", nboot = 99)
  zero <- bias_aware_interval(fit, residual_change = 0)
  expect_equal(zero$lower, unname(fit$ci_lower))
  expect_equal(zero$upper, unname(fit$ci_upper))
  d <- matching_design(fit)
  hand_arm <- function(gamma) {
    vapply(levels(d$treatment), function(u) {
      sum(vapply(unique(d$fold_id), function(b) {
        ids <- which(d$fold_id == b)
        recipients <- ids[d$treatment[ids] != u]
        (length(ids) / length(d$fold_id)) *
          sum(rowMeans(d$distances[[u]][recipients, , drop = FALSE]^gamma)) / length(ids)
      }, numeric(1)))
    }, numeric(1))
  }
  arm <- hand_arm(1)
  distance <- bias_distance(fit)
  expect_equal(distance$arm, arm)
  expect_equal(unname(distance$contrast),
               unname(c(arm["B"] + arm["A"], arm["C"] + arm["A"], arm["C"] + arm["B"])))
  wide <- bias_aware_interval(fit, residual_change = 0.2, approximation_error = 0.01, h0 = 2)
  expect_equal(wide$radius, unname(0.2 * distance$contrast / 2 + 0.02))
  expect_equal(wide$lower, unname(fit$ci_lower) - wide$radius)
  expect_equal(wide$upper, unname(fit$ci_upper) + wide$radius)
  # The smoothness bound residual_change * (distance / h0)^gamma has constant
  # residual_change / h0^gamma, so the radius depends on residual_change and
  # h0 only through that ratio.
  half <- bias_distance(fit, gamma = 0.5)
  expect_equal(half$arm, hand_arm(0.5))
  curved <- bias_aware_interval(fit, residual_change = 0.2, approximation_error = 0.01,
                                h0 = 2, gamma = 0.5)
  expect_equal(curved$radius, unname(0.2 * half$contrast / sqrt(2) + 0.02))
  expect_equal(curved$radius,
               bias_aware_interval(fit, residual_change = 0.2 / sqrt(2),
                                   approximation_error = 0.01, gamma = 0.5)$radius)
  curved_grid <- bias_aware_grid(fit, h0 = 2, gamma = 0.5)
  expect_equal(curved_grid$radius,
               unname(curved_grid$residual_change * half$contrast[curved_grid$contrast] /
                        sqrt(2) + 2 * curved_grid$approximation_error))
  grid <- bias_aware_grid(fit)
  expect_identical(nrow(grid), 27L)
  expect_equal(attr(grid, "outcome_scale"), stats::sd(d$outcome))
  pooled <- BC.GPSM(dat, 1, treatment_ref = "A", covariate = 2:3, outcome = 4,
                    outcome_model = "lm", matching_scope = "pooled", inference = "none")
  expect_error(bias_distance(pooled), "within-fold estimator")
  points <- BC.GPSM(dat, 1, treatment_ref = "A", covariate = 2:3, outcome = 4,
                    outcome_model = "lm", inference = "none")
  expect_error(bias_aware_interval(points, 0.1), "no multiplier intervals")
})
