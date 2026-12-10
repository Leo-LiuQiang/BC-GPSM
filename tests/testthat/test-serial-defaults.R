# Fits must not start parallel work that the caller did not ask for, and must
# leave the caller's foreach backend registered.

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

# Registers a foreach backend that reports two workers and fails if a foreach
# loop is sent to it.
register_failing_backend <- function() {
  foreach::setDoPar(
    fun = function(obj, expr, envir, data) {
      stop("A foreach loop was sent to the caller's backend.", call. = FALSE)
    },
    data = NULL,
    info = function(data, item) {
      switch(item, name = "userBackend", version = "0.0.0", workers = 2L, NULL)
    }
  )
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

test_that("BC.GPSM() leaves the caller's foreach backend registered", {
  skip_if_not_installed("foreach")
  register_failing_backend()
  on.exit(foreach::registerDoSEQ(), add = TRUE)
  dat <- make_three_arm_data(n_per_arm = 24, seed = 621)
  fit <- BC.GPSM(
    dat, treatment = 1, treatment_ref = "A", covariate = 2:3, outcome = 4,
    gps_model = "logit", outcome_model = "lm", folds = 2, inference = "none"
  )
  expect_true(all(is.finite(fit$estimate)))
  expect_identical(foreach::getDoParName(), "userBackend")
  expect_identical(foreach::getDoParWorkers(), 2L)
})

test_that("BC.GPSM.binary() leaves the caller's foreach backend registered", {
  skip_if_not_installed("foreach")
  register_failing_backend()
  on.exit(foreach::registerDoSEQ(), add = TRUE)
  dat <- make_binary_three_arm_data(n_per_arm = 40, seed = 622)
  fit <- BC.GPSM.binary(
    dat, treatment = 1, treatment_ref = "A", covariate = 2:3, outcome = 4,
    outcome_model = "logit", folds = 2, inference = "none"
  )
  expect_true(all(is.finite(fit$estimate)))
  expect_identical(foreach::getDoParName(), "userBackend")
  expect_identical(foreach::getDoParWorkers(), 2L)
})

test_that("default outcome tuning stays serial under a parallel backend", {
  skip_if_not_installed("foreach")
  skip_if_not_installed("caret")
  skip_if_not_installed("randomForest")
  # The backend reports two workers, so caret would send its resampling loop
  # there, and fail, if the default trainControl() allowed parallel work.
  register_failing_backend()
  on.exit(foreach::registerDoSEQ(), add = TRUE)
  dat <- make_three_arm_data(n_per_arm = 50, seed = 623)
  fit <- BC.GPSM(
    dat, treatment = 1, treatment_ref = "A", covariate = 2:3, outcome = 4,
    gps_model = "logit", outcome_model = "rf", folds = 2, inference = "none",
    outcome_tune = TRUE, outcome_tune_grids = list(rf = data.frame(mtry = 1:2))
  )
  expect_true(all(is.finite(fit$estimate)))
  expect_identical(foreach::getDoParName(), "userBackend")
})
