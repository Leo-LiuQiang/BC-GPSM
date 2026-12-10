# Fits must not start parallel work that the caller did not ask for.

# Evaluates `expr` with gbm::gbm() traced. Returns the value of `expr` and the
# `n.cores` argument of every gbm::gbm() call made while it ran.
with_gbm_n_cores <- function(expr) {
  seen <- new.env(parent = emptyenv())
  seen$n_cores <- list()
  gbm_ns <- asNamespace("gbm")
  suppressMessages(trace(
    "gbm", where = gbm_ns, print = FALSE,
    tracer = bquote(assign(
      "n_cores", c(get("n_cores", envir = .(seen)), list(n.cores)),
      envir = .(seen)
    ))
  ))
  on.exit(suppressMessages(untrace("gbm", where = gbm_ns)), add = TRUE)
  value <- expr
  list(value = value, n_cores = seen$n_cores)
}

small_gbm <- function(...) {
  utils::modifyList(
    list(n.trees = 20L, interaction.depth = 1L, shrinkage = 0.1,
         bag.fraction = 0.8, cv.folds = 2L, n.minobsinnode = 2L,
         verbose = FALSE),
    list(...)
  )
}

test_that("GBM outcome fits pass n.cores = 1 to gbm by default", {
  skip_if_not_installed("gbm")
  dat <- make_three_arm_data(n_per_arm = 60, seed = 611)
  # Serial cross-validation prints gbm's "CV: k" lines; keep them out of the log.
  utils::capture.output(run <- with_gbm_n_cores(BC.GPSM(
    dat, treatment = 1, treatment_ref = "A", covariate = 2:3, outcome = 4,
    gps_model = "logit", outcome_model = "gbm", folds = 2, inference = "none",
    outcome_params = list(gbm = small_gbm())
  )))
  expect_true(all(is.finite(run$value$estimate)))
  # One gbm() call per arm and fold.
  expect_identical(run$n_cores, rep(list(1L), 6L))
})

test_that("outcome_params can still set gbm's n.cores", {
  skip_if_not_installed("gbm")
  dat <- make_three_arm_data(n_per_arm = 30, seed = 612)
  # Without cross-validation gbm starts no cluster, whatever n.cores is.
  run <- with_gbm_n_cores(BC.GPSM(
    dat, treatment = 1, treatment_ref = "A", covariate = 2:3, outcome = 4,
    gps_model = "logit", outcome_model = "gbm", folds = 2, inference = "none",
    outcome_params = list(gbm = small_gbm(cv.folds = 0L, n.cores = 2L))
  ))
  expect_true(all(is.finite(run$value$estimate)))
  expect_identical(run$n_cores, rep(list(2L), 6L))
})

test_that("BC.GPSM.binary() GBM outcome fits pass n.cores = 1 to gbm", {
  skip_if_not_installed("gbm")
  dat <- make_binary_three_arm_data(n_per_arm = 40, seed = 613)
  run <- with_gbm_n_cores(suppressWarnings(BC.GPSM.binary(
    dat, treatment = 1, treatment_ref = "A", covariate = 2:3, outcome = 4,
    outcome_model = "gbm", folds = 2, inference = "none",
    outcome_params = list(gbm = small_gbm(cv.folds = 0L))
  )))
  expect_true(all(is.finite(run$value$estimate)))
  expect_gt(length(run$n_cores), 0L)
  expect_true(all(vapply(run$n_cores, identical, logical(1), 1L)))
})
