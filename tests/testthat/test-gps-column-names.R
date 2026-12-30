test_that("generated log-GPS names and explicit logit defaults preserve estimates and matching designs", {
  for (binary in c(FALSE, TRUE)) {
    dat <- if (binary) make_binary_three_arm_data(50, 41) else make_three_arm_data(50, 41)
    estimator <- if (binary) BC.GPSM.binary else BC.GPSM
    model <- if (binary) "logit" else "lm"
    fit <- function(x, scope, options = NULL) {
      estimator(x, treatment = 1, treatment_ref = "A", covariate = 2:3,
                outcome = 4, outcome_model = model, inference = "none",
                matching_scope = scope, gps_params = options)
    }

    renamed <- dat
    names(renamed)[4] <- "loggps_B"
    for (scope in c("fold", "pooled")) {
      original <- fit(dat, scope)
      renamed_fit <- fit(renamed, scope)
      expect_identical(coef(renamed_fit), coef(original))
      expect_identical(matching_design(renamed_fit), matching_design(original))

      explicit <- fit(dat, scope, list(logit = list(trace = FALSE)))
      expect_identical(coef(explicit), coef(original))
      expect_identical(matching_design(explicit), matching_design(original))
    }
  }
})

test_that("pooled covariate matching never overwrites a covariate named like a coordinate", {
  dat <- make_binary_three_arm_data(50, 41)
  renamed <- dat
  names(renamed)[2L] <- "loggps_B"
  for (estimator in list(BC.GPSM, BC.GPSM.binary)) {
    fit <- function(x) {
      estimator(x, 1, "A", 2:3, 4, outcome_model = "intercept",
                matching_scope = "pooled", match_on = "covariates", inference = "none")
    }
    a <- fit(dat)
    b <- fit(renamed)
    expect_identical(matching_design(b)$matches, matching_design(a)$matches)
    expect_identical(coef(b), coef(a))
  }
})

test_that("pooled designs preserve the input row labels and retained sample", {
  dat <- make_binary_three_arm_data(50, 41)
  dat$x1[5L] <- NA_real_
  rownames(dat) <- paste0("id", seq_len(nrow(dat)))
  for (estimator in list(BC.GPSM, BC.GPSM.binary)) {
    design <- function(x) {
      matching_design(estimator(x, 1, "A", 2:3, 4, outcome_model = "intercept",
                                matching_scope = "pooled", inference = "none"))
    }
    named <- design(dat)
    automatic <- design(tibble::as_tibble(dat))
    expect_identical(rownames(named$coordinates), rownames(dat)[-5L])
    expect_null(rownames(automatic$coordinates))
    expect_identical(class(automatic$covariates), "data.frame")
    expect_identical(automatic$row_index, named$row_index)
    expect_identical(automatic$matches, named$matches)
  }
})

test_that("a numeric reference cannot silently select a different treatment label", {
  dat <- make_binary_three_arm_data(30, 41)
  levels(dat$trt) <- c("1", "3", "2")
  for (estimator in list(BC.GPSM, BC.GPSM.binary)) {
    expect_error(estimator(dat, 1, 3, 2:3, 4, outcome_model = "intercept"),
                 "not the first level after preprocessing")
  }
})
