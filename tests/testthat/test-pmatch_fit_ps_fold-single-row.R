test_that("one-row binary logit probabilities preserve the requested reference", {
  dat <- make_three_arm_data(n_per_arm = 20, seed = 271)
  dat <- droplevels(dat[dat$trt %in% c("A", "B"), ])

  for (order in list(c("A", "B"), c("B", "A"))) {
    train <- dat[-1L, , drop = FALSE]
    single <- pmatch_fit_ps_fold(
      train, dat[1L, , drop = FALSE], "trt", c("x1", "x2"),
      model = "logit", tr_levels = order, seed = 272
    )
    batch <- pmatch_fit_ps_fold(
      train, dat[1:2, , drop = FALSE], "trt", c("x1", "x2"),
      model = "logit", tr_levels = order, seed = 272
    )

    train$trt <- factor(train$trt, levels = order)
    set.seed(272)
    oracle <- nnet::multinom(trt ~ x1 + x2, data = train, trace = FALSE)
    probability <- as.numeric(stats::predict(oracle, dat[1L, , drop = FALSE], type = "probs"))
    expect_identical(dim(single$e_hat_eval), c(1L, 2L))
    expect_identical(single$levels, order)
    expect_identical(colnames(single$e_hat_eval), order)
    expect_equal(as.numeric(single$e_hat_eval), c(1 - probability, probability), tolerance = 1e-12)
    expect_equal(as.numeric(single$e_hat_eval), as.numeric(batch$e_hat_eval[1L, ]), tolerance = 1e-12)
    expect_equal(unname(rowSums(single$e_hat_eval)), 1, tolerance = 1e-12)
    expect_true(all(is.finite(single$e_hat_eval)))
  }
})

test_that("one-row multiclass logit probabilities retain all named classes", {
  dat <- make_three_arm_data(n_per_arm = 20, seed = 281)

  for (order in list(c("A", "B", "C"), c("C", "A", "B"), c("B", "C", "A"))) {
    train <- dat[-1L, , drop = FALSE]
    single <- pmatch_fit_ps_fold(
      train, dat[1L, , drop = FALSE], "trt", c("x1", "x2"),
      model = "logit", tr_levels = order, seed = 282
    )
    batch <- pmatch_fit_ps_fold(
      train, dat[1:2, , drop = FALSE], "trt", c("x1", "x2"),
      model = "logit", tr_levels = order, seed = 282
    )

    train$trt <- factor(train$trt, levels = order)
    set.seed(282)
    oracle <- nnet::multinom(trt ~ x1 + x2, data = train, trace = FALSE)
    probability <- stats::predict(oracle, dat[1L, , drop = FALSE], type = "probs")
    expect_identical(dim(single$e_hat_eval), c(1L, 3L))
    expect_identical(single$levels, order)
    expect_identical(colnames(single$e_hat_eval), order)
    expect_equal(as.numeric(single$e_hat_eval), unname(probability[order]), tolerance = 1e-12)
    expect_equal(as.numeric(single$e_hat_eval), as.numeric(batch$e_hat_eval[1L, ]), tolerance = 1e-12)
    expect_equal(unname(rowSums(single$e_hat_eval)), 1, tolerance = 1e-12)
    expect_true(all(is.finite(single$e_hat_eval)))
  }
})
