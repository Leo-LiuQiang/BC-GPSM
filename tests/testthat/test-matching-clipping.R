test_that("separated scores retain safeguard events and a finite matching design", {
  set.seed(1891)
  dat <- data.frame(
    trt = factor(rep(c("A", "B", "C"), each = 30)),
    x = rep(c(-100, 0, 100), each = 30) + stats::rnorm(90, sd = 0.02),
    z = stats::rnorm(90)
  )
  dat$y <- dat$x + as.integer(dat$trt) + stats::rnorm(90)
  fit <- expect_warning_value(dr_gpsm(
    dat, treatment = 1L, treatment_ref = "A", covariate = 2:3,
    outcome = 4L, outcome_model = "lm", folds = 3L, nboot = 29L,
    boot_weight = "exp", fold_seed = 1892L, gps_seed = 1893L,
    outcome_seed = 1894L
  ), "High donor-coordinate duplication")
  d <- matching_design(fit)
  # Deliberately separated treatment groups exercise both safeguards. This
  # checks numerical observability and completion, not scientific accuracy.
  expect_gt(sum(d$clipping$probability_floor_applied), 0)
  expect_gt(sum(d$clipping$coordinate_cap_applied), 0)
  expect_true(all(is.finite(d$probabilities) & d$probabilities > 0))
  expect_equal(unname(rowSums(d$probabilities)), rep(1, nrow(dat)), tolerance = 1e-12)
  expect_true(any(abs(d$loggps_raw) > 10))
  expect_true(all(abs(d$loggps) <= 10))
  expect_true(all(is.finite(d$coordinates)))
  expect_true(all(is.finite(c(fit$estimate, fit$ci_lower, fit$ci_upper))))
  # Distinct uncapped coordinates collapse at the cap; diagnostics must retain
  # the uncapped values rather than suggest that clipping is invertible.
  ids <- which(d$loggps_raw[, 1L] > 10)
  expect_gt(length(unique(d$loggps_raw[ids, 1L])), 1L)
  expect_equal(unique(d$loggps[ids, 1L]), 10)
  diagnostics <- matching_diagnostics(fit)
  expect_gt(sum(diagnostics$probability_summary$proportion_floor_applied), 0)
  expect_true(all(is.finite(diagnostics$match_distance_summary$maximum)))
})
