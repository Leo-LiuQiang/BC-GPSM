design_fixture <- function() {
  set.seed(1701)
  n <- 60L
  dat <- data.frame(
    trt = factor(rep(c("A", "B", "C"), length.out = n)),
    x1 = stats::rnorm(n), x2 = stats::runif(n, -2, 2)
  )
  dat$y <- 0.7 * dat$x1 - 0.3 * dat$x2 +
    as.integer(dat$trt) + stats::rnorm(n, sd = 0.4)
  dat
}

fit_design_fixture <- function(dat = design_fixture(), match_ratio = 1L,
                               outcome_model = "lm", covariate = 2:3,
                               matching_scope = "fold") {
  args <- list(
    dat, treatment = 1L, treatment_ref = "A", covariate = covariate,
    outcome = match("y", names(dat)), gps_model = "logit",
    outcome_model = outcome_model, folds = 3L, fold_seed = 1702L,
    gps_seed = 1703L, outcome_seed = 1704L, match_ratio = match_ratio,
    nboot = 29L, boot_weight = "exp", matching_scope = matching_scope
  )
  if (matching_scope == "pooled") {
    return(expect_warning_value(do.call(dr_gpsm, c(args, inference = "experimental_multiplier")),
                                "Experimental nominal pointwise"))
  }
  do.call(dr_gpsm, args)
}

# Recipient-level bias-corrected imputation is independent of the donor-count
# implementation: average donor residuals at each recipient, then average rows.
recipient_imputations <- function(data, predictions, matches) {
  t(vapply(seq_along(matches), function(k) {
    vapply(seq_len(nrow(data)), function(i) {
      donors <- matches[[k]][i, ]
      donors <- donors[!is.na(donors)]
      predictions[k, i] + mean(data$y[donors] - predictions[k, donors])
    }, numeric(1))
  }, numeric(nrow(data))))
}

test_that("donor contributions equal recipient imputation with fold-varying predictions", {
  dat <- design_fixture()
  dat$loggps_B <- dat$x1 + 0.2 * dat$x2
  dat$loggps_C <- 0.3 * dat$x1 - dat$x2
  fold <- rep(1:4, length.out = nrow(dat))
  predictions <- rbind(
    1 + dat$x1 + 0.7 * fold,
    2 - dat$x2 + 0.4 * fold,
    3 + dat$x1 * (1 + 0.2 * fold)
  )
  contrast <- build_contrast(levels(dat$trt), ref = "A")
  for (ratio in c(1L, 3L)) {
    fit <- gps_matching(
      dat, treatment = 1L, outcome = 4L, pred = predictions,
      contrast = contrast, match_ratio = ratio, return_tau = TRUE,
      return_design = TRUE, do_boot = FALSE
    )
    imputed <- recipient_imputations(dat, predictions, fit$design$matches)
    expect_equal(unname(rowMeans(fit$psi)), unname(rowMeans(imputed)),
                 tolerance = 1e-12)
    expect_equal(unname(fit$estimate),
                 drop(unname(contrast) %*% rowMeans(imputed)), tolerance = 1e-12)
    expect_equal(fit$tau, contrast %*% fit$psi, tolerance = 1e-12)

    for (k in seq_along(levels(dat$trt))) {
      target <- which(dat$trt == levels(dat$trt)[k])
      other <- setdiff(seq_len(nrow(dat)), target)
      graph <- fit$design$matches[[k]]
      expected_counts <- tabulate(as.vector(graph[other, , drop = FALSE]),
                                  nbins = nrow(dat))
      expect_equal(fit$design$reuse_counts[k, ], expected_counts)
      expect_equal(sum(fit$design$weights[k, ]), nrow(dat), tolerance = 1e-12)
      expect_equal(fit$design$weights[k, target] - expected_counts[target] / ratio,
                   rep(1, length(target)), tolerance = 1e-12)
      expect_equal(fit$design$weights[k, other], rep(0, length(other)))
      expect_identical(graph[target, 1L], target)
      expect_equal(fit$design$distances[[k]][target, 1L], rep(0, length(target)))
      if (ratio > 1L) {
        expect_true(all(is.na(graph[target, -1L, drop = FALSE])))
        expect_true(all(is.na(fit$design$distances[[k]][target, -1L, drop = FALSE])))
      }
    }
  }
})

test_that("stored donor distances equal the actual globally scaled GPS geometry", {
  fit <- fit_design_fixture(match_ratio = 3L, matching_scope = "pooled")
  d <- matching_design(fit)
  centered <- sweep(d$loggps, 2L, colMeans(d$loggps), "-")
  coordinates <- sweep(centered, 2L, apply(d$loggps, 2L, stats::sd), "/")
  expect_equal(unname(d$coordinates), unname(coordinates),
               tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(unname(rowMeans(d$psi)),
               unname(rowMeans(recipient_imputations(
                 data.frame(y = d$outcome), d$outcome_predictions, d$matches))),
               tolerance = 1e-12)
  for (k in seq_along(d$matches)) {
    target <- which(d$treatment == levels(d$treatment)[k])
    recipients <- which(d$treatment != levels(d$treatment)[k])
    expected <- matrix(NA_real_, length(recipients), 3L)
    expected_donors <- matrix(NA_integer_, length(recipients), 3L)
    for (ii in seq_along(recipients)) {
      i <- recipients[ii]
      distances <- sqrt(rowSums(sweep(coordinates[target, , drop = FALSE],
                                      2L, coordinates[i, ], "-")^2))
      order <- order(distances)[1:3]
      expected[ii, ] <- distances[order]
      expected_donors[ii, ] <- target[order]
    }
    expect_equal(unname(d$distances[[k]][recipients, , drop = FALSE]),
                 expected, tolerance = 1e-12)
    expect_identical(unname(d$matches[[k]][recipients, , drop = FALSE]),
                     expected_donors)
  }
})

test_that("within-fold donors are the nearest same-fold donors on unscaled coordinates", {
  fit <- fit_design_fixture(match_ratio = 3L)
  d <- matching_design(fit)
  expect_identical(d$matching_scope, "fold")
  expect_identical(d$coordinate_reference, "C")
  expect_equal(unname(d$coordinates), unname(d$loggps), tolerance = 0, ignore_attr = TRUE)
  expect_equal(unname(d$loggps), unname(d$loggps_raw), tolerance = 0, ignore_attr = TRUE)
  expect_equal(unname(d$loggps[, 1L]),
               unname(log(d$probabilities[, "A"] / d$probabilities[, "C"])), tolerance = 1e-12)
  for (k in seq_along(d$matches)) {
    level <- levels(d$treatment)[k]
    for (i in which(d$treatment != level)) {
      pool <- which(d$treatment == level & d$fold_id == d$fold_id[i])
      dist <- sqrt(rowSums(sweep(d$coordinates[pool, , drop = FALSE], 2L, d$coordinates[i, ], "-")^2))
      o <- order(dist, pool)[1:3]
      expect_identical(unname(d$matches[[k]][i, ]), pool[o])
      expect_equal(unname(d$distances[[k]][i, ]), dist[o], tolerance = 1e-12)
    }
    for (b in unique(d$fold_id)) {
      expect_equal(sum(d$weights[k, d$fold_id == b]), sum(d$fold_id == b))
    }
  }
})

test_that("retained row indices map complete cases and donors to original rows", {
  dat <- design_fixture()
  rownames(dat) <- paste0("patient_", seq_len(nrow(dat)) * 7L)
  dat$x1[c(2L, 21L)] <- NA_real_
  dat$x2[45L] <- NA_real_
  dat$trt[8L] <- NA
  dat$unused <- 1
  dat$unused[7L] <- NA_real_
  expected <- setdiff(seq_len(nrow(dat)), c(2L, 8L, 21L, 45L))
  fit <- fit_design_fixture(dat, match_ratio = 3L)
  d <- matching_design(fit)
  expect_identical(d$row_index, expected)
  expect_identical(d$covariates, dat[expected, c("x1", "x2"), drop = FALSE])
  expect_identical(d$outcome, dat$y[expected])
  expect_identical(as.character(d$treatment), as.character(dat$trt[expected]))
  expect_identical(nobs(fit), length(expected))
  expect_identical(sort(unique(d$fold_id)), 1:3)
  expect_true(all(table(d$treatment, d$fold_id) > 0))
  for (k in seq_along(d$matches)) {
    ids <- as.vector(d$matches[[k]])
    original <- d$row_index[ids[!is.na(ids)]]
    expect_true(all(as.character(dat$trt[original]) == levels(d$treatment)[k]))
  }
})

test_that("evaluation-fold outcomes do not enter that fold's nuisance predictions", {
  dat <- design_fixture()
  for (outcome in c("intercept", "lm")) {
    d <- matching_design(fit_design_fixture(dat, outcome_model = outcome))
    changed <- dat
    evaluated <- d$fold_id == 1L
    changed$y[evaluated] <- changed$y[evaluated] + 100
    other <- matching_design(fit_design_fixture(changed, outcome_model = outcome))
    expect_identical(d$fold_id, other$fold_id)
    expect_identical(d$outcome_predictions[, evaluated, drop = FALSE],
                     other$outcome_predictions[, evaluated, drop = FALSE])
    expect_false(isTRUE(all.equal(d$outcome_predictions[, !evaluated, drop = FALSE],
                                 other$outcome_predictions[, !evaluated, drop = FALSE])))
    expect_identical(d$probabilities, other$probabilities)
    expect_identical(d$matches, other$matches)
  }
})

test_that("balance diagnostics agree with recipient-average donor covariates", {
  dat <- design_fixture()
  dat$site <- factor(rep(c("East", "West"), each = 5L, length.out = nrow(dat)))
  fit <- fit_design_fixture(dat, match_ratio = 3L, covariate = c(2:3, 5L))
  d <- matching_design(fit)
  diagnostics <- matching_diagnostics(fit)
  x <- stats::model.matrix(~ . - 1, data = dat[, c("x1", "x2", "site")])
  donor_means <- t(vapply(d$matches, function(graph) {
    imputed <- t(vapply(seq_len(nrow(dat)), function(i) {
      ids <- graph[i, ]; ids <- ids[!is.na(ids)]
      colMeans(x[ids, , drop = FALSE])
    }, numeric(ncol(x))))
    colMeans(imputed)
  }, numeric(ncol(x))))
  for (pair in utils::combn(levels(dat$trt), 2L, simplify = FALSE)) {
    first <- dat$trt == pair[1L]; second <- dat$trt == pair[2L]
    denominator <- sqrt((apply(x[first, , drop = FALSE], 2L, stats::var) +
                           apply(x[second, , drop = FALSE], 2L, stats::var)) / 2)
    before <- (colMeans(x[second, , drop = FALSE]) -
                 colMeans(x[first, , drop = FALSE])) / denominator
    after <- (donor_means[pair[2L], ] - donor_means[pair[1L], ]) / denominator
    for (sample in c("Before", "After")) {
      rows <- diagnostics$balance_pairwise
      rows <- rows[rows$pair == paste(pair[2L], "vs", pair[1L]) &
                     rows$sample == sample, , drop = FALSE]
      expected <- if (sample == "Before") before else after
      expect_equal(rows$smd[match(colnames(x), rows$covariate)],
                   unname(expected), tolerance = 1e-12)
      expect_equal(rows$abs_smd, abs(rows$smd), tolerance = 1e-12)
    }
  }
  for (k in seq_along(d$matches)) {
    w <- d$weights[k, ]
    selected <- diagnostics$reuse_summary$target == levels(d$treatment)[k]
    expect_equal(diagnostics$reuse_summary$effective_sample_size[selected],
                 sum(w)^2 / sum(w^2), tolerance = 1e-12)
    expect_equal(diagnostics$reuse_summary$total_weight[selected], nrow(dat))
  }
})

test_that("tie-free lower-level matching preserves permutation and contrast identities", {
  dat <- design_fixture()
  dat$loggps_B <- dat$x1 + 0.2 * dat$x2
  dat$loggps_C <- 0.3 * dat$x1 - dat$x2
  pred <- rbind(1 + dat$x1, 2 - dat$x2, 3 + dat$x1 * dat$x2)
  contrast <- build_contrast(levels(dat$trt), ref = "A")
  args <- list(data = dat, treatment = 1L, outcome = 4L, pred = pred,
               contrast = contrast, match_ratio = 3L,
               return_tau = TRUE, return_design = TRUE, do_boot = FALSE)
  fit <- do.call(gps_matching, args)
  permutation <- c(seq(2L, nrow(dat), by = 2L), seq(1L, nrow(dat), by = 2L))
  args$data <- dat[permutation, , drop = FALSE]
  args$pred <- pred[, permutation, drop = FALSE]
  shuffled <- do.call(gps_matching, args)
  expect_equal(shuffled$estimate, fit$estimate, tolerance = 1e-12)
  expect_equal(shuffled$tau[, order(permutation), drop = FALSE], fit$tau,
               tolerance = 1e-12)
  for (k in seq_along(fit$design$matches)) {
    graph <- shuffled$design$matches[[k]]
    mapped <- matrix(permutation[as.vector(graph)], nrow = nrow(graph))
    expect_identical(mapped[order(permutation), , drop = FALSE],
                     fit$design$matches[[k]])
  }
  args$data <- dat; args$pred <- pred; args$contrast <- -contrast
  reversed <- do.call(gps_matching, args)
  expect_equal(reversed$estimate, -fit$estimate, tolerance = 1e-12)
  expect_equal(reversed$tau, -fit$tau, tolerance = 1e-12)
  expect_equal(unname(fit$estimate["CvA"]),
               unname(fit$estimate["BvA"] + fit$estimate["CvB"]), tolerance = 1e-12)
  expect_equal(fit$tau["CvA", ], fit$tau["BvA", ] + fit$tau["CvB", ],
               tolerance = 1e-12)
})

test_that("design retention preserves legacy fields and legacy objects fail clearly", {
  fit <- fit_design_fixture()
  expect_identical(names(fit), c("estimate", "ci_lower", "ci_upper"))
  expect_length(fit, 3L)
  legacy <- fit
  attr(legacy, "design") <- NULL
  metadata <- attr(legacy, "metadata")
  metadata$inference <- NULL
  attr(legacy, "metadata") <- metadata
  expect_identical(coef(legacy), coef(fit))
  expect_identical(confint(legacy), confint(fit))
  expect_identical(as.data.frame(legacy), as.data.frame(fit))
  expect_identical(nobs(legacy), nobs(fit))
  expect_output(print(legacy), "Pairwise treatment contrasts")
  expect_s3_class(summary(legacy), "summary.bcgpsm")
  expect_s3_class(plot(legacy), "ggplot")
  expect_error(matching_design(legacy), "no retained matching design.*Refit")
  expect_error(matching_diagnostics(legacy), "no retained matching design.*Refit")

  set.seed(1781)
  before <- .Random.seed
  d <- matching_design(fit)
  diagnostics <- matching_diagnostics(fit)
  expect_identical(.Random.seed, before)
  expect_identical(d, attr(fit, "design", exact = TRUE))
  expect_true(is.list(diagnostics))
  corrupted <- fit
  d$row_index <- d$row_index[-1L]
  attr(corrupted, "design") <- d
  expect_error(matching_design(corrupted), "inconsistent dimensions")
})

test_that("stored multiplier state replays intervals from centered contributions", {
  fit <- fit_design_fixture(matching_scope = "pooled")
  d <- matching_design(fit)
  original_rng <- .Random.seed
  on.exit(assign(".Random.seed", original_rng, envir = .GlobalEnv), add = TRUE)
  assign(".Random.seed", d$bootstrap$rng_state, envir = .GlobalEnv)
  n <- ncol(d$tau)
  draws <- matrix(stats::rexp(n * d$bootstrap$nboot), nrow = n)
  # Center the contributions rather than the weights: the two expressions
  # must give the same frozen-contribution bootstrap distribution.
  centered <- sweep(d$tau, 1L, rowMeans(d$tau), "-")
  deltas <- centered %*% draws / n
  lower_quantile <- apply(deltas, 1L, stats::quantile, probs = 0.025, names = FALSE)
  upper_quantile <- apply(deltas, 1L, stats::quantile, probs = 0.975, names = FALSE)
  expect_identical(d$bootstrap$boot_weight, "exp")
  expect_equal(unname(fit$ci_lower), unname(fit$estimate - upper_quantile),
               tolerance = 1e-12)
  expect_equal(unname(fit$ci_upper), unname(fit$estimate - lower_quantile),
               tolerance = 1e-12)
})

test_that("stored multiplier state replays the fold-centered intervals", {
  fit <- fit_design_fixture()
  d <- matching_design(fit)
  expect_identical(d$bootstrap$centering, "fold")
  original_rng <- .Random.seed
  on.exit(assign(".Random.seed", original_rng, envir = .GlobalEnv), add = TRUE)
  assign(".Random.seed", d$bootstrap$rng_state, envir = .GlobalEnv)
  n <- ncol(d$tau)
  draws <- matrix(stats::rexp(n * d$bootstrap$nboot), nrow = n) - 1
  centered <- d$tau
  for (b in unique(d$fold_id)) {
    ids <- d$fold_id == b
    centered[, ids] <- d$tau[, ids] - rowMeans(d$tau[, ids, drop = FALSE])
  }
  deltas <- centered %*% draws / n
  lower_quantile <- apply(deltas, 1L, stats::quantile, probs = 0.025, names = FALSE)
  upper_quantile <- apply(deltas, 1L, stats::quantile, probs = 0.975, names = FALSE)
  expect_equal(unname(fit$ci_lower), unname(fit$estimate - upper_quantile), tolerance = 1e-12)
  expect_equal(unname(fit$ci_upper), unname(fit$estimate - lower_quantile), tolerance = 1e-12)
})
