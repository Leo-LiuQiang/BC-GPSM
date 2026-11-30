research_fit <- function(data = make_three_arm_data(seed = 5101), ...) {
  args <- utils::modifyList(list(data = data, treatment = 1, treatment_ref = "A",
                                covariate = 2:3, outcome = 4, outcome_model = "lm"),
                           list(...), keep.null = TRUE)
  do.call(dr_gpsm, args)
}

test_that("the research interface requires an outcome choice and defaults to the within-fold estimator", {
  dat <- make_three_arm_data(seed = 5102)
  expect_error(dr_gpsm(dat, 1, covariate = 2:3, outcome = 4), "Choose.*outcome_model.*explicitly")
  expect_identical(formals(BC.GPSM)$folds, 2)
  expect_identical(formals(BC.GPSM)$nboot, 999)
  fit <- research_fit(dat, nboot = 99)
  expect_named(fit, c("estimate", "ci_lower", "ci_upper"))
  expect_length(fit$ci_lower, 3L)
  expect_true(all(fit$ci_lower <= fit$ci_upper))
  settings <- attr(fit, "metadata")$settings
  expect_identical(settings$folds, 2L)
  expect_identical(settings$matching_scope, "fold")
  expect_identical(settings$fold_assignment, "random")
  expect_identical(settings$alr_reference, "C")
  expect_identical(settings$boot_weight, "exp")
  expect_identical(attr(fit, "metadata")$confidence_level, 0.95)
  expect_identical(matching_design(fit)$bootstrap$nboot, 99L)
  expect_identical(matching_design(fit)$bootstrap$centering, "fold")
  expect_output(print(fit), "fold-centered multiplier 95% intervals")
  expect_match(plot(fit)$labels$caption, "Fold-centered multiplier intervals")
  # Point estimates only remain available on request.
  points <- research_fit(dat, inference = "none")
  expect_null(points$ci_lower)
  expect_null(points$ci_upper)
  expect_identical(coef(points), coef(fit))
  expect_named(as.data.frame(points), c("contrast", "estimate"))
  expect_identical(matching_design(points)$bootstrap$nboot, 0L)
  expect_null(matching_design(points)$bootstrap$rng_state)
  expect_error(confint(points), "No intervals.*does not compute them implicitly")
  expect_output(print(points), "point estimates only")
  expect_output(print(summary(points)), "Inference: none")
  expect_length(plot(points)$layers, 2L)
  expect_length(plot(points, zero_line = FALSE)$layers, 1L)
  expect_match(plot(points)$labels$caption, "Point estimates only")
  expect_silent(ggplot2::ggplot_build(plot(points)))
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file))
  saveRDS(fit, file)
  expect_identical(readRDS(file), fit)
  expect_identical(matching_design(readRDS(file)), matching_design(fit))
})

test_that("intercept and unadjusted specify distinct, verifiable augmentations", {
  dat <- make_three_arm_data(seed = 5103)
  unadjusted <- research_fit(dat, outcome_model = "unadjusted", match_ratio = 3)
  du <- matching_design(unadjusted)
  expect_true(all(du$outcome_predictions == 0))
  means <- drop(du$weights %*% du$outcome) / nrow(dat)
  expect_equal(unname(coef(unadjusted)), unname(drop(attr(unadjusted, "metadata")$contrast %*% means)))
  intercept <- research_fit(dat, outcome_model = "intercept")
  di <- matching_design(intercept)
  for (f in unique(di$fold_id)) for (t in levels(di$treatment)) {
    expected <- mean(di$outcome[di$fold_id != f & di$treatment == t])
    expect_equal(unname(di$outcome_predictions[t, di$fold_id == f]), rep(expected, sum(di$fold_id == f)))
  }
  alias <- expect_warning_value(research_fit(dat, outcome_model = "none"), "deprecated.*intercept.*unadjusted")
  expect_identical(coef(alias), coef(intercept))
  expect_identical(matching_design(alias), matching_design(intercept))
})

test_that("explicit folds preserve original-row identities and require only fitting constraints", {
  dat <- make_three_arm_data(seed = 5104)
  fold <- rep(1:3, length.out = nrow(dat))
  dat$x1[2] <- NA
  fit <- research_fit(dat, fold_id = fold)
  expect_identical(matching_design(fit)$fold_id, as.integer(fold[-2]))
  expect_identical(matching_design(fit)$row_index, setdiff(seq_len(nrow(dat)), 2L))
  expect_identical(attr(fit, "metadata")$settings$folds, 3L)
  expect_error(research_fit(dat, fold_id = fold, folds = 5), "must agree")
  expect_error(research_fit(dat, fold_id = fold[-1]), "per original input row")
  expect_error(research_fit(dat, fold_id = rep(3, nrow(dat))), "consecutive")
  expect_error(research_fit(dat, fold_id = replace(fold, 1, NA)), "positive integer")
  expect_error(research_fit(dat, fold_id = as.integer(dat$trt)), "every treatment arm.*training")
  # A one-row evaluation fold need not contain every treatment, if all
  # treatments remain available in every training sample.
  # Within-fold matching also needs donors of every arm in every fold; pooled
  # matching (the pre-0.2.0 estimator) needs only the fitting constraints.
  sparse <- rep(2L, nrow(dat)); sparse[c(1, 21, 41)] <- 1L; sparse[3] <- 3L
  expect_error(research_fit(dat, fold_id = sparse, outcome_model = "intercept"),
               "Within-fold matching needs at least match_ratio donors")
  expect_s3_class(expect_warning_value(research_fit(dat, fold_id = sparse, outcome_model = "intercept",
                                                    matching_scope = "pooled", inference = "none"),
                                       "High donor-coordinate duplication"), "bcgpsm")
  empty <- fold; empty[] <- 1L; empty[c(2, 3)] <- c(2L, 3L)
  expect_error(research_fit(dat, fold_id = empty), "Every supplied fold must retain")
})

test_that("RNG restoration and independent multiplier seeds cover success and errors", {
  dat <- make_three_arm_data(seed = 5105)
  set.seed(817)
  before <- .Random.seed
  fit <- research_fit(dat)
  expect_identical(.Random.seed, before)
  expect_error(research_fit(dat, fold_seed = NA), "fold_seed")
  expect_identical(.Random.seed, before)
  expect_error(research_fit(dat, gps_seed = .Machine$integer.max), "fold-number offset")
  a <- research_fit(dat, nboot = 31, bootstrap_seed = 901)
  expect_identical(.Random.seed, before)
  b <- research_fit(dat, nboot = 31, bootstrap_seed = 902)
  expect_identical(coef(a), coef(b))
  expect_identical(matching_design(a)$matches, matching_design(b)$matches)
  expect_identical(matching_design(a)$outcome_predictions, matching_design(b)$outcome_predictions)
  expect_false(identical(confint(a), confint(b)))
  expect_identical(coef(fit), coef(a))
  expect_warning(print(a), NA)
  expect_length(a$ci_lower, length(a$estimate))
  expect_true(all(a$ci_lower <= a$ci_upper))
  research_fit(dat, nboot = 7, bootstrap_seed = NULL)
  expect_identical(.Random.seed, before)
  expect_warning_value(research_fit(dat, matching_scope = "pooled", inference = "experimental_multiplier",
                                    nboot = 7, bootstrap_seed = NULL), "Experimental nominal pointwise")
  expect_identical(.Random.seed, before)
  rm(".Random.seed", envir = .GlobalEnv)
  research_fit(dat)
  expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
  assign(".Random.seed", before, envir = .GlobalEnv)
})

test_that("binary labels use one canonical event coding before every computation", {
  dat <- make_binary_three_arm_data(n_per_arm = 30, seed = 5106)
  for (model in c("lm", "intercept", "unadjusted")) {
    numeric_fit <- research_fit(dat, outcome_model = model)
    for (positive_first in c(FALSE, TRUE)) for (labels in list(c("no", "yes"), c("zero", "one"))) {
      df <- dat
      df$y <- factor(ifelse(dat$y == 1, labels[2], labels[1]),
                     levels = if (positive_first) rev(labels) else labels)
      factor_fit <- research_fit(df, outcome_model = model)
      expect_identical(coef(factor_fit), coef(numeric_fit))
      expect_equal(matching_design(factor_fit)$outcome, dat$y)
      expect_identical(matching_design(factor_fit)$outcome_predictions,
                       matching_design(numeric_fit)$outcome_predictions)
      expect_identical(attr(factor_fit, "metadata")$outcome_event_level, labels[2])
    }
  }
})

test_that("a hand-checkable tied M=3 graph retains own outcomes and reallocates exactly", {
  dat <- data.frame(trt = factor(rep(c("A", "B"), each = 3)),
                    y = c(2, 8, 5, 4, 10, 7), loggps_B = c(0, 0, 2, 0, 1, 2))
  predictions <- rbind(A = c(1, 3, 2, 4, 0, 2), B = c(0, 2, 4, 1, 5, 3))
  fit <- expect_warning_value(gps_matching(dat, 1, 2, predictions, build_contrast(c("A", "B"), "A"),
                                     match_ratio = 3, return_tau = TRUE, return_design = TRUE),
                        "High donor-coordinate duplication")
  imputed <- rbind(A = c(2, 8, 5, 7, 3, 5), B = c(4, 6, 8, 4, 10, 7))
  expect_equal(rowMeans(fit$psi), c(A = 5, B = 6.5))
  expect_equal(rowMeans(imputed), rowMeans(fit$psi))
  expect_equal(unname(fit$estimate), 1.5)
  expect_equal(unname(fit$tau), matrix(c(-3, -11, -4, 3, 15, 9), 1L))
  expect_equal(BC.GPSM:::.bcgpsm_multiplier_sd(fit$tau), c(BvA = sqrt(447.5) / 6))
  for (t in levels(dat$trt)) {
    own <- which(dat$trt == t)
    expect_identical(fit$design$matches[[t]][own, 1], own)
    expect_true(all(is.na(fit$design$matches[[t]][own, -1, drop = FALSE])))
    expect_equal(rowSums(fit$design$weights), c(A = 6, B = 6))
    for (i in seq_len(nrow(dat))) {
      donors <- stats::na.omit(fit$design$matches[[t]][i, ])
      value <- if (i %in% own) dat$y[i] else predictions[t, i] + mean(dat$y[donors] - predictions[t, donors])
      expect_equal(unname(value), unname(imputed[t, i]))
    }
  }
})

test_that("target balance and conditional multiplier SD match independent formulas", {
  fit <- research_fit(match_ratio = 3)
  d <- matching_design(fit); diagnostics <- matching_diagnostics(fit)
  x <- model.matrix(~ . - 1, d$covariates)
  for (t in levels(d$treatment)) {
    rows <- diagnostics$target_balance[diagnostics$target_balance$treatment == t &
                                        diagnostics$target_balance$sample == "After", ]
    expected <- (colSums(x * d$weights[t, ]) / sum(d$weights[t, ]) - colMeans(x)) / apply(x, 2, sd)
    expect_equal(rows$smd, unname(expected))
    expect_equal(rows$denominator, unname(apply(x, 2, sd)))
  }
  # Within-fold estimator: contributions centered within folds.
  centred <- d$tau
  for (b in unique(d$fold_id)) {
    ids <- d$fold_id == b
    centred[, ids] <- d$tau[, ids] - rowMeans(d$tau[, ids, drop = FALSE])
  }
  expect_equal(diagnostics$multiplier$conditional_sd, unname(sqrt(rowSums(centred^2)) / ncol(d$tau)))
  # Pooled matching: contributions centered over the whole sample.
  pooled <- research_fit(match_ratio = 3, matching_scope = "pooled", inference = "none")
  dp <- matching_design(pooled)
  expect_equal(matching_diagnostics(pooled)$multiplier$conditional_sd,
               unname(apply(dp$tau, 1, sd) * sqrt(ncol(dp$tau) - 1) / ncol(dp$tau)))
  # Enumerate every multinomial resample for n=3 rather than invoking the
  # implementation's variance helper or a noisy Monte Carlo approximation.
  g <- c(-2, 1, 7)
  samples <- expand.grid(rep(list(1:3), 3))
  delta <- apply(samples, 1, function(index) mean(g[index]) - mean(g))
  expected <- mean(delta^2)
  expect_equal(BC.GPSM:::.bcgpsm_multiplier_sd(matrix(g, 1))^2, expected)
})

test_that("zero and near-constant coordinates are explicit without a new tie rule", {
  dat <- data.frame(trt = factor(rep(c("A", "B"), each = 10)), y = seq_len(20),
                    loggps_B = rep(0, 20))
  fit <- expect_warning_value(expect_warning_value(gps_matching(dat, 1, 2, matrix(0, 2, 20),
                     build_contrast(c("A", "B"), "A"), return_design = TRUE),
                     "Zero or near-constant"), "High donor-coordinate duplication")
  expect_true(fit$design$coordinate_summary$zero_variance)
  expect_true(all(fit$design$coordinates == 0))
  expect_true(all(fit$design$geometry_summary$high_duplicate_coordinates))
  dat$loggps_B <- 2 + rep(seq_len(10), 2) * 1e-10
  fit <- expect_warning_value(gps_matching(dat, 1, 2, matrix(0, 2, 20),
                      build_contrast(c("A", "B"), "A"), return_design = TRUE),
                      "Zero or near-constant")
  expect_true(fit$design$coordinate_summary$near_constant)
  expect_identical(fit$design$coordinates, scale(as.matrix(dat["loggps_B"])))
})

test_that("binary random-forest tuning uses training folds and canonical event labels", {
  skip_if_not_installed("randomForest")
  skip_if_not_installed("caret")
  skip_if_not_installed("pROC")
  dat <- make_binary_three_arm_data(n_per_arm = 30, seed = 5110)
  control <- caret::trainControl(method = "cv", number = 2,
                                  classProbs = TRUE, summaryFunction = caret::twoClassSummary,
                                  allowParallel = FALSE)
  args <- list(outcome_model = "rf", folds = 3, outcome_tune = TRUE,
               outcome_tune_control = control, outcome_tune_grids = list(rf = data.frame(mtry = 1:2)))
  fit <- do.call(research_fit, c(list(data = dat), args))
  d <- matching_design(fit)
  changed <- dat
  changed$y[d$fold_id == 1] <- 1 - changed$y[d$fold_id == 1]
  other <- do.call(research_fit, c(list(data = changed, fold_id = d$fold_id), args))
  expect_identical(matching_design(other)$outcome_predictions[, d$fold_id == 1],
                   d$outcome_predictions[, d$fold_id == 1])
  coded <- dat
  coded$y <- factor(ifelse(dat$y == 1, "one", "zero"), levels = c("zero", "one"))
  binary <- do.call(research_fit, c(list(data = coded), args))
  expect_identical(coef(binary), coef(fit))
  expect_identical(matching_design(binary)$outcome_predictions, d$outcome_predictions)
})
