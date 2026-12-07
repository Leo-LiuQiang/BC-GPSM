make_binary_outcome_data <- function(n = 360, seed = 7, k = 3) {
  set.seed(seed)
  arms <- LETTERS[seq_len(k)]
  x1 <- rnorm(n)
  x2 <- runif(n)
  x3 <- rbinom(n, 1, 0.4)
  lp <- cbind(0, 0.5 * x1 - 0.3 * x3, -0.4 * x1 + 0.6 * x2)[, seq_len(k), drop = FALSE]
  prob <- exp(lp) / rowSums(exp(lp))
  trt <- factor(arms[apply(prob, 1L, function(p) sample.int(k, 1L, prob = p))], levels = arms)
  eta <- -0.6 + c(0, 0.5, 0.9)[as.integer(trt)] + 0.7 * x1 - 0.5 * x2 + 0.3 * x3
  data.frame(trt = trt, x1 = x1, x2 = x2, x3 = x3, y = rbinom(n, 1, plogis(eta)))
}

fit_binary_quietly <- function(...) suppressWarnings(BC.GPSM.binary(...))

collect_warnings <- function(expr) {
  messages <- character()
  value <- withCallingHandlers(expr, warning = function(w) {
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = messages)
}

test_that("risk differences equal the BC.GPSM ATE for matching configurations", {
  skip_if_not_installed("mgcv")
  dat <- make_binary_outcome_data()
  for (om in c("gam", "intercept", "unadjusted")) {
    cont <- suppressWarnings(BC.GPSM(dat, 1, "A", 2:4, 5, outcome_model = om,
                                     folds = 3, match_ratio = 2))
    bin <- fit_binary_quietly(dat, 1, "A", 2:4, 5, outcome_model = om,
                              folds = 3, match_ratio = 2)
    expect_equal(bin$estimate, cont$estimate, tolerance = 1e-12)
    expect_equal(matching_design(bin)$outcome_predictions,
                 matching_design(cont)$outcome_predictions, tolerance = 1e-12)
    expect_equal(coef(bin, scale = "RD"), coef(cont), tolerance = 1e-12)
  }
})

test_that("multiplier intervals for the bias-corrected RD reproduce BC.GPSM", {
  skip_if_not_installed("mgcv")
  dat <- make_binary_outcome_data()
  cont <- BC.GPSM(dat, 1, "A", 2:4, 5, outcome_model = "gam", nboot = 150)
  bin <- fit_binary_quietly(dat, 1, "A", 2:4, 5, outcome_model = "gam", nboot = 150)
  expect_equal(bin$ci_lower, cont$ci_lower, tolerance = 1e-10)
  expect_equal(bin$ci_upper, cont$ci_upper, tolerance = 1e-10)
  # The pooled (pre-0.2.0) intervals agree in the same way.
  cont <- suppressWarnings(BC.GPSM(dat, 1, "A", 2:4, 5, outcome_model = "gam", matching_scope = "pooled",
                                   inference = "experimental_multiplier", nboot = 150))
  bin <- fit_binary_quietly(dat, 1, "A", 2:4, 5, outcome_model = "gam", matching_scope = "pooled",
                            inference = "experimental_multiplier", nboot = 150)
  expect_equal(bin$ci_lower, cont$ci_lower, tolerance = 1e-10)
  expect_equal(bin$ci_upper, cont$ci_upper, tolerance = 1e-10)
})

test_that("risks, RD, RR and OR are coherent functions of the arm contributions", {
  dat <- make_binary_outcome_data()
  fit <- BC.GPSM.binary(dat, treatment = 1, treatment_ref = "A", covariate = 2:4,
                        outcome = 5, outcome_model = "logit", folds = 4)
  expect_s3_class(fit, c("bcgpsm_binary", "bcgpsm"))
  d <- matching_design(fit)
  for (e in c("bias_corrected", "targeted")) {
    risk <- coef(fit, scale = "risk", estimator = e)
    expect_named(risk, c("A", "B", "C"))
    psi <- if (e == "bias_corrected") d$psi_bias_corrected else d$psi_targeted
    expect_equal(unname(risk), unname(rowMeans(psi)), tolerance = 1e-9)
    odds <- risk / (1 - risk)
    expect_equal(coef(fit, scale = "RD", estimator = e),
                 c(BvA = risk[["B"]] - risk[["A"]], CvA = risk[["C"]] - risk[["A"]],
                   CvB = risk[["C"]] - risk[["B"]]), tolerance = 1e-9)
    expect_equal(coef(fit, scale = "RR", estimator = e),
                 c(BvA = risk[["B"]] / risk[["A"]], CvA = risk[["C"]] / risk[["A"]],
                   CvB = risk[["C"]] / risk[["B"]]))
    expect_equal(coef(fit, scale = "OR", estimator = e),
                 c(BvA = odds[["B"]] / odds[["A"]], CvA = odds[["C"]] / odds[["A"]],
                   CvB = odds[["C"]] / odds[["B"]]))
  }
  expect_identical(fit$estimate, coef(fit, scale = "RD", estimator = "bias_corrected"))
  expect_length(fit$ci_lower, 3L)
  expect_equal(d$psi, d$psi_bias_corrected)
  expect_true(all(as.data.frame(fit)$status == "ok"))
})

test_that("the targeted update solves the matching-weighted score and stays bounded", {
  dat <- make_binary_outcome_data(seed = 11)
  fit <- BC.GPSM.binary(dat, 1, "A", 2:4, 5, outcome_model = "logit",
                        estimator = "targeted", match_ratio = 3)
  d <- matching_design(fit)
  for (k in levels(d$treatment)) {
    idx <- which(d$treatment == k)
    score <- sum(d$weights[k, idx] * (d$outcome[idx] - d$outcome_predictions_targeted[k, idx]))
    expect_lt(abs(score), 1e-8)
  }
  risk <- coef(fit, scale = "risk")
  expect_true(all(risk > 0 & risk < 1))
  expect_equal(unname(risk), unname(rowMeans(d$outcome_predictions_targeted)))
  expect_identical(fit$estimate, coef(fit, scale = "RD", estimator = "targeted"))
  expect_true(all(is.finite(attr(fit, "binary")$targeting$epsilon)))
})

test_that("binary treatment, factor labels and logical outcomes are supported", {
  dat <- make_binary_outcome_data(k = 2, seed = 3)
  fit_num <- BC.GPSM.binary(dat, 1, "A", 2:4, 5, outcome_model = "logit", folds = 3)
  expect_named(fit_num$estimate, "BvA")
  dat_fac <- dat
  dat_fac$y <- factor(ifelse(dat$y == 1, "yes", "no"), levels = c("yes", "no"))
  fit_fac <- BC.GPSM.binary(dat_fac, 1, "A", 2:4, 5, outcome_model = "logit", folds = 3)
  expect_equal(coef(fit_fac, scale = "OR"), coef(fit_num, scale = "OR"))
  dat_lgl <- dat
  dat_lgl$y <- dat$y == 1
  fit_lgl <- BC.GPSM.binary(dat_lgl, 1, "A", 2:4, 5, outcome_model = "logit", folds = 3)
  expect_equal(coef(fit_lgl, scale = "risk"), coef(fit_num, scale = "risk"))
})

test_that("a main-effects gps_formula reproduces the default GPS fit for two and three arms", {
  for (k in 2:3) {
    dat <- make_binary_outcome_data(k = k, seed = 13)
    default <- BC.GPSM.binary(dat, 1, "A", 2:4, 5, outcome_model = "logit", folds = 3)
    formula_fit <- BC.GPSM.binary(dat, 1, "A", 2:4, 5, outcome_model = "logit", folds = 3,
                                  gps_formula = ~ x1 + x2 + x3)
    expect_equal(matching_design(formula_fit)$probabilities,
                 matching_design(default)$probabilities, tolerance = 1e-6, info = k)
    rich <- BC.GPSM.binary(dat, 1, "A", 2:4, 5, outcome_model = "logit", folds = 3,
                           gps_formula = ~ x1 + x2 + x3 + x1:x3)
    expect_true(all(is.finite(coef(rich, scale = "OR"))), info = k)
  }
})

test_that("formulas change the fitted models and are validated", {
  dat <- make_binary_outcome_data()
  base <- BC.GPSM.binary(dat, 1, "A", 2:4, 5, outcome_model = "logit")
  rich <- BC.GPSM.binary(dat, 1, "A", 2:4, 5, outcome_model = "logit",
                         outcome_formula = ~ x1 + x2 + x3 + x1:x2,
                         gps_formula = ~ x1 + x2 + x3 + I(x1^2))
  expect_false(isTRUE(all.equal(coef(base), coef(rich))))
  expect_equal(attr(rich, "metadata")$settings$outcome_formula, "~x1 + x2 + x3 + x1:x2")
  expect_error(BC.GPSM.binary(dat, 1, "A", 2:4, 5, outcome_model = "logit",
                              outcome_formula = ~ x1 + y), "only the covariate columns")
  expect_error(BC.GPSM.binary(dat, 1, "A", 2:4, 5, outcome_model = "intercept",
                              outcome_formula = ~ x1), "only with `outcome_model = 'logit'`")
  expect_error(BC.GPSM.binary(dat, 1, "A", 2:4, 5, outcome_model = "logit",
                              gps_formula = y ~ x1), "one-sided formula")
})

test_that("invalid inputs give informative errors", {
  dat <- make_binary_outcome_data()
  expect_error(BC.GPSM.binary(dat, 1, "A", 2:4, 5), "Choose `outcome_model` explicitly")
  expect_error(BC.GPSM.binary(dat, 1, "A", 2:4, 5, outcome_model = "lm"), "probability models")
  cont <- dat
  cont$y <- rnorm(nrow(dat))
  expect_error(BC.GPSM.binary(cont, 1, "A", 2:4, 5, outcome_model = "logit"), "binary outcome")
  flat <- dat
  flat$y <- 0
  expect_error(BC.GPSM.binary(flat, 1, "A", 2:4, 5, outcome_model = "logit"), "no variation")
  expect_error(BC.GPSM.binary(dat, 1, "A", 2:4, 5, outcome_model = "unadjusted",
                              estimator = "targeted"), "requires an outcome model")
  expect_error(BC.GPSM.binary(dat, 1, "A", 2:4, 5, outcome_model = "logit",
                              probability_bound = 0.7), "probability_bound")
})

test_that("unadjusted matching reports only the bias-corrected estimator", {
  dat <- make_binary_outcome_data()
  fit <- BC.GPSM.binary(dat, 1, "A", 2:4, 5, outcome_model = "unadjusted")
  expect_identical(attr(fit, "binary")$estimators, "bias_corrected")
  expect_error(coef(fit, estimator = "targeted"), "not available")
  expect_true(all(matching_design(fit)$outcome_predictions == 0))
})

test_that("Wald and multiplier intervals are ordered and on the right scales", {
  dat <- make_binary_outcome_data()
  for (mode in c("wald", "multiplier")) {
    res <- collect_warnings(BC.GPSM.binary(dat, 1, "A", 2:4, 5, outcome_model = "logit",
                                           inference = mode, nboot = 200))
    expect_false(any(grepl("^Experimental", res$warnings)))
    fit <- res$value
    est <- as.data.frame(fit)
    expect_true(all(est$ci_lower <= est$ci_upper))
    ratio <- est$scale %in% c("RR", "OR")
    expect_true(all(est$ci_lower[ratio] > 0))
    expect_true(all(est$ci_lower <= est$estimate & est$estimate <= est$ci_upper))
    expect_equal(unname(confint(fit)[, 1]), unname(fit$ci_lower))
    ci_or <- confint(fit, scale = "OR", estimator = "targeted")
    expect_identical(rownames(ci_or), c("BvA", "CvA", "CvB"))
    expect_identical(dim(confint(fit, "CvB", scale = "RR")), c(1L, 2L))
  }
  # Within-fold (default): contributions centered within folds.
  wald <- BC.GPSM.binary(dat, 1, "A", 2:4, 5, outcome_model = "logit", inference = "wald")
  w <- as.data.frame(wald)
  row <- w[w$estimator == "bias_corrected" & w$scale == "OR" & w$parameter == "CvA", ]
  expect_equal(c(row$ci_lower, row$ci_upper),
               exp(log(row$estimate) + c(-1, 1) * stats::qnorm(0.975) * row$se))
  d <- matching_design(wald)
  r <- coef(wald, scale = "risk")
  g <- d$psi_bias_corrected["C", ] / (r[["C"]] * (1 - r[["C"]])) -
    d$psi_bias_corrected["A", ] / (r[["A"]] * (1 - r[["A"]]))
  expect_equal(row$se, sqrt(sum((g - stats::ave(g, d$fold_id))^2)) / length(g))
  # Pooled (pre-0.2.0): experimental warning and globally centered contributions.
  res <- collect_warnings(BC.GPSM.binary(dat, 1, "A", 2:4, 5, outcome_model = "logit",
                                         inference = "experimental_wald", matching_scope = "pooled"))
  expect_true(any(grepl("^Experimental", res$warnings)))
  w <- as.data.frame(res$value)
  row <- w[w$estimator == "bias_corrected" & w$scale == "OR" & w$parameter == "CvA", ]
  d <- matching_design(res$value)
  r <- coef(res$value, scale = "risk")
  g <- d$psi_bias_corrected["C", ] / (r[["C"]] * (1 - r[["C"]])) -
    d$psi_bias_corrected["A", ] / (r[["A"]] * (1 - r[["A"]]))
  expect_equal(row$se, sqrt(sum((g - mean(g))^2)) / length(g))
})

test_that("effect-measure helper flags boundary and out-of-range risks", {
  psi <- matrix(c(rep(0.2, 4), rep(0, 4), rep(1.1, 4)), nrow = 3, byrow = TRUE,
                dimnames = list(c("A", "B", "C"), NULL))
  contrast <- build_contrast(c("A", "B", "C"), ref = "A")
  out <- .bcgpsm_bin_effects(psi, rowMeans(psi), contrast)
  get <- function(scale, parm) out[out$scale == scale & out$parameter == parm, ]
  expect_identical(get("risk", "B")$status, "boundary_risk")
  expect_identical(get("risk", "C")$status, "risk_outside_unit_interval")
  expect_identical(get("RD", "BvA")$status, "ok")
  expect_equal(get("RD", "BvA")$estimate, -0.2)
  expect_equal(get("RR", "BvA")$estimate, 0)
  expect_identical(get("RR", "BvA")$status, "boundary_risk")
  expect_true(is.na(get("RR", "BvA")$se))
  expect_identical(get("OR", "BvA")$status, "boundary_risk")
  expect_equal(get("OR", "BvA")$estimate, 0)
  expect_true(all(is.na(get("OR", "CvA")$estimate), is.na(get("RR", "CvA")$estimate)))
  expect_identical(get("OR", "CvA")$status, "risk_outside_unit_interval")
  expect_identical(get("RD", "CvA")$status, "risk_outside_unit_interval")
})

test_that("degenerate training arms fall back to the arm event rate with a note", {
  dat <- make_binary_outcome_data(n = 300, seed = 5)
  dat$y[dat$trt == "C"] <- 0L
  dat$y[which(dat$trt == "C")[1L]] <- 1L
  fold_id <- rep(1:3, length.out = nrow(dat))
  res <- collect_warnings(
    BC.GPSM.binary(dat, 1, "A", 2:4, 5, outcome_model = "logit", fold_id = fold_id)
  )
  expect_true(any(grepl("Outcome-model issues", res$warnings)))
  fit <- res$value
  notes <- attr(fit, "binary")$diagnostics$learner_notes
  expect_true(any(grepl("single-class training arm", notes$note)))
  expect_true(all(notes$treatment == "C"))
  expect_true(all(is.finite(coef(fit, scale = "risk", estimator = "targeted"))))
})

test_that("methods print, summarize, plot and keep bcgpsm accessors working", {
  dat <- make_binary_outcome_data()
  fit <- BC.GPSM.binary(dat, 1, "A", 2:4, 5, outcome_model = "logit", inference = "wald")
  expect_output(print(fit), "BC.GPSM binary-outcome fitted object")
  expect_output(print(fit), "Marginal risks")
  # Contrasts are against A; the GPS log-ratio coordinates use the last level, C.
  expect_output(print(fit), "References: +contrast A, log-ratio C")
  expect_false(any(grepl("GPS reference", capture.output(print(fit)))))
  s <- summary(fit)
  expect_s3_class(s, "summary.bcgpsm_binary")
  expect_output(print(s), "Targeted fluctuation")
  expect_identical(nobs(fit), nrow(dat))
  for (sc in c("OR", "RR", "RD", "risk")) expect_s3_class(plot(fit, scale = sc), "ggplot")
  diag <- matching_diagnostics(fit)
  expect_true(all(c("balance_max", "reuse_summary") %in% names(diag)))
  point_only <- BC.GPSM.binary(dat, 1, "A", 2:4, 5, outcome_model = "logit", inference = "none")
  expect_error(confint(point_only), "No intervals were requested")
  expect_output(print(point_only), "Point estimates only")
  expect_s3_class(plot(point_only), "ggplot")
})

test_that("caller RNG state is restored and fits are reproducible", {
  dat <- make_binary_outcome_data()
  set.seed(99)
  before <- .Random.seed
  fit1 <- BC.GPSM.binary(dat, 1, "A", 2:4, 5, outcome_model = "logit")
  expect_identical(.Random.seed, before)
  fit2 <- BC.GPSM.binary(dat, 1, "A", 2:4, 5, outcome_model = "logit")
  expect_identical(as.data.frame(fit1), as.data.frame(fit2))
})

test_that("optional probability learners return valid risks", {
  dat <- make_binary_outcome_data(n = 300, seed = 21)
  learners <- list(
    gam = list(pkg = "mgcv", params = NULL),
    ranger = list(pkg = "ranger", params = list(ranger = list(num.trees = 100))),
    xgboost = list(pkg = "xgboost", params = list(xgboost = list(nrounds = 30))),
    rf = list(pkg = "randomForest", params = list(rf = list(ntree = 100))),
    gbm = list(pkg = "gbm", params = list(gbm = list(n.trees = 100, cv.folds = 0)))
  )
  for (nm in names(learners)) {
    if (!requireNamespace(learners[[nm]]$pkg, quietly = TRUE)) next
    fit <- fit_binary_quietly(dat, 1, "A", 2:4, 5, outcome_model = nm, folds = 3,
                              outcome_params = learners[[nm]]$params)
    pred <- matching_design(fit)$outcome_predictions
    expect_true(all(pred >= 0 & pred <= 1), info = nm)
    expect_true(all(is.finite(coef(fit, scale = "OR", estimator = "targeted"))), info = nm)
  }
})
