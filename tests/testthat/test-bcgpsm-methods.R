make_bcgpsm_fit <- function(seed = 601, ...) {
  dat <- make_three_arm_data(n_per_arm = 20, seed = seed)
  args <- utils::modifyList(
    list(
      data = dat,
      treatment = 1,
      treatment_ref = "A",
      covariate = 2:3,
      outcome = 4,
      gps_model = "logit",
      outcome_model = "lm",
      folds = 2,
      fold_seed = 602,
      gps_seed = 603,
      outcome_seed = 604,
      nboot = 20,
      boot_weight = "exp",
      inference = "experimental_multiplier"
    ),
    list(...),
    keep.null = TRUE
  )
  expect_warning_value(do.call(dr_gpsm, args), "Experimental nominal pointwise")
}

test_that("dr_gpsm returns a backward-compatible classed list", {
  fit <- make_bcgpsm_fit()

  expect_s3_class(fit, "bcgpsm")
  expect_true(is.list(fit))
  expect_identical(names(fit), c("estimate", "ci_lower", "ci_upper"))
  expect_named(fit$estimate, c("BvA", "CvA", "CvB"))
  expect_identical(coef(fit), fit$estimate)

  result <- as.data.frame(fit)
  expect_identical(
    names(result),
    c("contrast", "estimate", "ci_lower", "ci_upper")
  )
  expect_identical(result$contrast, names(fit$estimate))
  expect_equal(result$estimate, unname(fit$estimate))
  expect_equal(result$ci_lower, unname(fit$ci_lower))
  expect_equal(result$ci_upper, unname(fit$ci_upper))
})

test_that("bcgpsm metadata describes the effective analysis without retaining data", {
  fit <- make_bcgpsm_fit()
  metadata <- attr(fit, "metadata", exact = TRUE)

  expect_type(metadata, "list")
  expect_identical(metadata$call[[1L]], quote(dr_gpsm))
  expect_identical(metadata$call$data, quote(data))
  expect_identical(metadata$n_input, 60L)
  expect_identical(metadata$nobs, 60L)
  expect_identical(as.integer(metadata$arm_counts), rep(20L, 3L))
  expect_identical(metadata$treatment_levels, c("A", "B", "C"))
  expect_identical(metadata$treatment_ref, "A")
  expect_identical(metadata$variables$treatment, "trt")
  expect_identical(metadata$variables$covariates, c("x1", "x2"))
  expect_identical(metadata$variables$outcome, "y")
  expect_identical(metadata$settings$gps_model, "logit")
  expect_identical(metadata$settings$outcome_model, "lm")
  expect_identical(metadata$settings$folds, 2L)
  expect_identical(metadata$settings$nboot, 20L)
  expect_identical(metadata$settings$boot_weight, "exp")
  expect_identical(metadata$confidence_level, 0.95)
  expect_identical(nobs(fit), 60L)
})

test_that("nobs reports complete cases retained for analysis", {
  dat <- make_three_arm_data(n_per_arm = 20, seed = 605)
  dat$x1[c(2, 21, 45)] <- NA_real_

  fit <- dr_gpsm(
    data = dat,
    treatment = 1,
    treatment_ref = "A",
    covariate = 2:3,
    outcome = 4,
    gps_model = "logit",
    outcome_model = "lm",
    folds = 2,
    nboot = 5
  )
  model_summary <- summary(fit)

  expect_identical(nobs(fit), 57L)
  expect_identical(model_summary$n_input, 60L)
  expect_identical(model_summary$nobs, 57L)
  expect_equal(sum(model_summary$arm_counts), 57L)
})

test_that("summary and print methods expose useful analysis information", {
  fit <- make_bcgpsm_fit()
  model_summary <- summary(fit)

  expect_s3_class(model_summary, "summary.bcgpsm")
  expect_identical(
    names(model_summary$coefficients),
    c("contrast", "estimate", "ci_lower", "ci_upper")
  )
  expect_identical(model_summary$treatment_ref, "A")
  expect_identical(model_summary$settings$match_on, "gps")
  expect_identical(model_summary$settings$match_ratio, 1L)

  expect_output(print(fit), "BC[.]GPSM fitted object")
  expect_output(print(fit), "Pairwise treatment contrasts")
  expect_output(print(model_summary), "BC[.]GPSM model summary")
  expect_output(print(model_summary), "GPS / outcome models: logit / lm")
})

test_that("confint supports named and positional contrast selection", {
  fit <- make_bcgpsm_fit()
  all_intervals <- confint(fit)

  expect_equal(dim(all_intervals), c(3L, 2L))
  expect_identical(rownames(all_intervals), names(fit$estimate))
  expect_equal(unname(all_intervals[, 1L]), unname(fit$ci_lower))
  expect_equal(unname(all_intervals[, 2L]), unname(fit$ci_upper))
  expect_identical(rownames(confint(fit, "CvA")), "CvA")
  expect_identical(rownames(confint(fit, c(3, 1))), c("CvB", "BvA"))

  expect_error(confint(fit, "unknown"), "Unknown contrast")
  expect_error(confint(fit, 0), "valid contrast names or integer positions")
  expect_error(confint(fit, level = 0.90), "only the 95% interval")
})

test_that("plot.bcgpsm returns a labeled forest plot", {
  fit <- make_bcgpsm_fit()
  p <- plot(fit)

  expect_s3_class(p, "ggplot")
  expect_identical(p$labels$x, "Estimated pairwise treatment effect")
  expect_identical(p$labels$title, "BC.GPSM treatment contrasts")
  expect_equal(nrow(p$data), length(fit$estimate))
  expect_equal(length(p$layers), 3L)

  p_no_zero <- plot(fit, zero_line = FALSE, main = "Sensitivity analysis")
  expect_identical(p_no_zero$labels$title, "Sensitivity analysis")
  expect_equal(length(p_no_zero$layers), 2L)
  expect_error(plot(fit, zero_line = NA), "TRUE or FALSE")
})

test_that("methods reject corrupted fitted objects", {
  fit <- make_bcgpsm_fit()
  fit$ci_upper[[1L]] <- -Inf

  expect_error(print(fit), "invalid or misaligned")
  expect_error(summary(fit), "invalid or misaligned")
  expect_error(as.data.frame(fit), "invalid or misaligned")
  expect_error(plot(fit), "invalid or misaligned")
})
