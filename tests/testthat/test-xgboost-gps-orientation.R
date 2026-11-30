test_that("XGBoost class probabilities are put in observation rows for both xgboost layouts", {
  p <- matrix(c(0.7, 0.2, 0.1,
                0.1, 0.8, 0.1,
                0.3, 0.3, 0.4,
                0.5, 0.1, 0.4), nrow = 4, byrow = TRUE)

  # xgboost < 3: one vector, observation by observation.
  expect_equal(.drgpsm_xgboost_prob_rows(as.vector(t(p)), n = 4, K = 3), p)
  # xgboost >= 3: an n x K matrix that must be left as it is.
  expect_equal(.drgpsm_xgboost_prob_rows(p, n = 4, K = 3), p)
  # A single evaluation row in either layout.
  expect_equal(.drgpsm_xgboost_prob_rows(p[1, ], n = 1, K = 3), p[1, , drop = FALSE])
  expect_equal(.drgpsm_xgboost_prob_rows(p[1, , drop = FALSE], n = 1, K = 3), p[1, , drop = FALSE])

  expect_error(.drgpsm_xgboost_prob_rows(p[1:3, ], n = 4, K = 3), "expected a 4 x 3 probability matrix")
  expect_error(.drgpsm_xgboost_prob_rows(1:10 / 10, n = 4, K = 3), "expected 12 predicted probabilities")
})

test_that("XGBoost GPS tracks the true generalized propensity score", {
  skip_if_not_installed("xgboost")
  set.seed(20261117)
  n <- 900
  dat <- data.frame(x1 = stats::rnorm(n), x2 = stats::rnorm(n))
  lp <- cbind(0, 1.5 * dat$x1, -1.5 * dat$x1 + 1.0 * dat$x2)
  e_true <- exp(lp) / rowSums(exp(lp))
  dat$trt <- factor(c("A", "B", "C")[apply(e_true, 1, function(p) sample.int(3, 1, prob = p))],
                    levels = c("A", "B", "C"))
  train_id <- seq_len(600)

  out <- pmatch_fit_ps_fold(
    train_df = dat[train_id, ],
    eval_df = dat[-train_id, ],
    t_name = "trt",
    x_names = c("x1", "x2"),
    model = "xgboost",
    tr_levels = levels(dat$trt),
    gps_params = list(xgboost = list(nrounds = 100L, nthread = 1L, verbose = 0))
  )
  e_hat <- out$e_hat_eval
  expect_equal(dim(e_hat), c(n - length(train_id), 3L))
  for (k in 1:3) {
    rho <- stats::cor(e_hat[, k], e_true[-train_id, k], method = "spearman")
    expect_gt(rho, 0.8, label = sprintf("Spearman correlation for arm %d", k))
  }
})
