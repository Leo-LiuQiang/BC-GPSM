geometry_fixture <- function() {
  set.seed(487)
  n <- 30L
  x1 <- stats::rnorm(n)
  x2 <- 2 * x1 + stats::rnorm(n, sd = 0.5)
  data.frame(trt = factor(rep(c("A", "B", "C"), length.out = n)),
             x1 = x1, x2 = x2, y = seq_len(n))
}

# Independent distance oracle: evaluate the quadratic form without whitening.
quadratic_distances <- function(x, ridge) {
  S <- stats::cov(x)
  diag(S) <- diag(S) + ridge * mean(diag(S))
  inverse <- solve(S)
  vapply(seq_len(nrow(x)), function(i) {
    vapply(seq_len(nrow(x)), function(j) {
      difference <- x[i, ] - x[j, ]
      drop(difference %*% inverse %*% difference)
    }, numeric(1))
  }, numeric(nrow(x)))
}

quadratic_donors <- function(dat, match_ratio = 1L, standardize = FALSE) {
  x <- as.matrix(dat[c("x1", "x2")])
  if (standardize) x <- scale(x)
  distances <- quadratic_distances(x, ridge = 1e-8)
  lapply(levels(dat$trt), function(level) {
    donors <- which(dat$trt == level)
    lapply(seq_len(nrow(dat)), function(i) {
      if (i %in% donors) return(i)
      donors[order(distances[i, donors])[seq_len(match_ratio)]]
    })
  })
}

test_that("Mahalanobis coordinates reproduce direct quadratic distances", {
  dat <- geometry_fixture()
  x <- as.matrix(dat[c("x1", "x2")])
  for (standardize in c(FALSE, TRUE)) {
    input <- if (standardize) scale(x) else x
    transformed <- .bcgpsm_mahalanobis_coordinates(input, ridge = 1e-8)
    expect_equal(
      unname(as.matrix(stats::dist(transformed))^2),
      unname(quadratic_distances(input, ridge = 1e-8)),
      tolerance = 1e-10
    )
  }
  single <- x[, 1L, drop = FALSE]
  expect_equal(
    unname(as.matrix(stats::dist(.bcgpsm_mahalanobis_coordinates(single)))^2),
    unname(quadratic_distances(single, ridge = 1e-8)),
    tolerance = 1e-10
  )
})

test_that("Mahalanobis matching agrees with direct nearest-donor estimates", {
  dat <- geometry_fixture()
  contrast <- build_contrast(levels(dat$trt), ref = "A")
  for (standardize in c(FALSE, TRUE)) {
    for (ratio in c(1L, 2L, 4L)) {
      matches <- quadratic_donors(dat, ratio, standardize)
      means <- vapply(matches, function(arm) {
        mean(vapply(arm, function(ids) mean(dat$y[ids]), numeric(1)))
      }, numeric(1))
      fit <- gps_matching(
        dat, treatment = 1, outcome = 4, pred = matrix(0, 3L, nrow(dat)),
        contrast = contrast, match_on = "covariates", covariate = 2:3,
        cov_distance = "mahalanobis", standardize = standardize,
        match_ratio = ratio, do_boot = FALSE
      )
      expect_equal(unname(fit$estimate), drop(unname(contrast) %*% means),
                   tolerance = 1e-12)
    }
  }
})

test_that("whitened nearest donors equal the quadratic-form ordering without ties", {
  dat <- geometry_fixture()
  x <- as.matrix(dat[c("x1", "x2")])
  transformed <- .bcgpsm_mahalanobis_coordinates(x)
  expected <- quadratic_donors(dat, match_ratio = 4L)
  for (k in seq_along(levels(dat$trt))) {
    donors <- which(dat$trt == levels(dat$trt)[k])
    recipients <- setdiff(seq_len(nrow(dat)), donors)
    nearest <- RANN::nn2(
      transformed[donors, , drop = FALSE],
      transformed[recipients, , drop = FALSE], k = 4L,
      treetype = "kd", searchtype = "priority"
    )$nn.idx
    actual <- matrix(donors[as.vector(nearest)], nrow = length(recipients))
    oracle <- t(vapply(expected[[k]][recipients], identity, integer(4L)))
    expect_identical(unname(actual), unname(oracle))
  }
})

test_that("the balance helper uses the same direct Mahalanobis donor design", {
  dat <- geometry_fixture()
  matches <- quadratic_donors(dat)
  names(matches) <- levels(dat$trt)
  balance <- balance_check_plot(
    dat, treatment = 1, treatment_ref = "A", covariate = 2:3,
    match_on = "covariates", cov_distance = "mahalanobis",
    return_data = TRUE
  )$balance
  for (pair in utils::combn(levels(dat$trt), 2L, simplify = FALSE)) {
    first <- which(dat$trt == pair[1L])
    second <- which(dat$trt == pair[2L])
    first_donors <- unlist(matches[[pair[1L]]][second])
    second_donors <- unlist(matches[[pair[2L]]][first])
    for (covariate in c("x1", "x2")) {
      x <- dat[[covariate]][c(first, first_donors)]
      y <- dat[[covariate]][c(second_donors, second)]
      expected <- abs(mean(x) - mean(y)) / sqrt((stats::var(x) + stats::var(y)) / 2)
      selected <- balance$contrast == paste(pair, collapse = " vs ") &
        balance$covariate == covariate & balance$sample == "After matching"
      expect_equal(balance$abs_smd[selected], expected, tolerance = 1e-12)
    }
  }
})

test_that("binary treatments support preprocessing, diagnostics, and fitted output", {
  dat <- droplevels(make_three_arm_data(n_per_arm = 30, seed = 132)[1:60, ])
  processed <- gps_pre_process(dat, treatment = 1, treatment_ref = "A", covariate = 2:3)
  expect_s3_class(gps_histogram(processed), "ggplot")
  balance <- balance_check_plot(
    dat, treatment = 1, treatment_ref = "A", covariate = 2:3,
    match_on = "gps", fit_gps = TRUE, return_data = TRUE
  )
  expect_true(all(is.finite(balance$balance$abs_smd)))

  histogram <- tempfile(fileext = ".pdf")
  on.exit(unlink(histogram), add = TRUE)
  args <- list(
    data = dat, treatment = 1L, treatment_ref = "A", covariate = 2:3,
    outcome = 4L, gps_model = "logit", outcome_model = "lm", folds = 2L,
    nboot = 29L, boot_weight = "exp", fold_seed = 201L, gps_seed = 202L,
    outcome_seed = 203L
  )
  fit <- do.call(dr_gpsm, args)
  displayed <- expect_warning_value(do.call(dr_gpsm, c(args, list(hist = TRUE, hist_path = histogram))), "legacy full-sample GPS display")
  expect_s3_class(displayed, "bcgpsm")
  expect_identical(names(coef(displayed)), "BvA")
  expect_equal(coef(displayed), coef(fit), tolerance = 1e-12)
  expect_equal(displayed$ci_lower, fit$ci_lower, tolerance = 1e-12)
  expect_length(fit$ci_lower, 1L)
  expect_equal(nobs(displayed), nrow(dat))
  expect_true(file.exists(histogram) && file.info(histogram)$size > 0)
})
