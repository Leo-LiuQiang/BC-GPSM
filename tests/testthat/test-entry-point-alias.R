test_that("the preferred and legacy exports are the same function", {
  expect_identical(BC.GPSM, dr_gpsm)
  expect_identical(formals(BC.GPSM), formals(dr_gpsm))
  expect_true(all(c("BC.GPSM", "dr_gpsm") %in% getNamespaceExports("BC.GPSM")))
})

test_that("both entry points preserve complete fits and caller RNG state", {
  dat <- make_three_arm_data(n_per_arm = 20, seed = 6221)
  base <- list(data = dat, treatment = 1, treatment_ref = "A",
               covariate = 2:3, outcome = 4, outcome_model = "lm")
  variants <- list(
    list(),
    list(fold_id = rep(1:3, length.out = nrow(dat)), match_ratio = 3L),
    list(inference = "experimental_multiplier", nboot = 31, matching_scope = "pooled",
         bootstrap_seed = 6222, match_ratio = 3L),
    list(nboot = 31, bootstrap_seed = 6222, match_ratio = 3L, level = 0.9)
  )
  for (extra in variants) {
    args <- c(base, extra)
    set.seed(6223)
    before <- .Random.seed
    if (identical(extra$inference, "experimental_multiplier")) {
      preferred <- expect_warning_value(do.call("BC.GPSM", args), "Experimental nominal pointwise")
      legacy <- expect_warning_value(do.call("dr_gpsm", args), "Experimental nominal pointwise")
    } else {
      preferred <- do.call("BC.GPSM", args)
      legacy <- do.call("dr_gpsm", args)
    }
    expect_identical(.Random.seed, before)
    expect_identical(attr(preferred, "metadata")$call[[1L]], quote(BC.GPSM))
    expect_identical(attr(legacy, "metadata")$call[[1L]], quote(dr_gpsm))
    attr(legacy, "metadata")$call[[1L]] <- quote(BC.GPSM)
    expect_identical(preferred, legacy)
    expect_identical(matching_design(preferred), matching_design(legacy))
    expect_identical(as.data.frame(preferred), as.data.frame(legacy))
  }
})

test_that("explicit, qualified and function-object calls keep useful labels", {
  dat <- make_three_arm_data(n_per_arm = 20, seed = 6224)
  preferred <- BC.GPSM(dat, 1, covariate = 2:3, outcome = 4, outcome_model = "lm")
  qualified <- BC.GPSM::BC.GPSM(dat, 1, covariate = 2:3, outcome = 4, outcome_model = "lm")
  legacy <- BC.GPSM::dr_gpsm(dat, 1, covariate = 2:3, outcome = 4, outcome_model = "lm")
  expect_identical(attr(preferred, "metadata")$call[[1L]], quote(BC.GPSM))
  expect_identical(preferred, qualified)
  expect_identical(attr(legacy, "metadata")$call[[1L]], quote(dr_gpsm))
  expect_output(print(summary(preferred)), "BC[.]GPSM\\(")
  expect_output(print(summary(legacy)), "dr_gpsm\\(")

  args <- list(data = dat, treatment = 1, covariate = 2:3, outcome = 4, outcome_model = "lm")
  by_object <- do.call(BC.GPSM, args)
  old_by_object <- do.call(dr_gpsm, args)
  expect_identical(by_object, old_by_object)
  expect_identical(attr(by_object, "metadata")$call[[1L]], quote(dr_gpsm))
  expect_identical(attr(by_object, "metadata")$call$data, quote(data))

  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path))
  saveRDS(preferred, path)
  expect_identical(readRDS(path), preferred)
  expect_identical(coef(readRDS(path)), coef(preferred))
})

test_that("preferred entry errors preserve the existing contract and RNG", {
  dat <- make_three_arm_data(seed = 6225)
  set.seed(6226)
  before <- .Random.seed
  expect_error(BC.GPSM(dat, 1, covariate = 2:3, outcome = 4), "Choose.*outcome_model.*explicitly")
  expect_identical(.Random.seed, before)
  expect_error(dr_gpsm(dat, 1, covariate = 2:3, outcome = 4), "Choose.*outcome_model.*explicitly")
  expect_identical(.Random.seed, before)
})
