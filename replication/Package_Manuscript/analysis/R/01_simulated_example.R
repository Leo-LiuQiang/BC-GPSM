source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "_common.R"))
source(file.path(dirname(script_path()), "_publication.R"))
ensure_dirs()
load_local_drgpsm()
started <- proc.time()[["elapsed"]]

seed <- arg_integer("seed", 20260721L)
n <- arg_integer("n", 1500L)
nboot <- arg_integer("nboot", 4000L)
folds <- arg_integer("folds", 5L)
set.seed(seed)

p <- 6L
X <- matrix(stats::rnorm(n * p), n, p)
colnames(X) <- paste0("x", seq_len(p))
delta <- 0.5
eta <- cbind(
  0,
  delta * (X[, 1L] - 0.5 * X[, 2L]),
  delta * (0.5 * X[, 3L] - X[, 4L])
)
prob <- exp(eta) / rowSums(exp(eta))
treatment <- apply(prob, 1L, function(pr) sample(1:3, 1L, prob = pr))
mu <- X[, 1L] + 0.8 * X[, 2L] - 0.5 * X[, 3L]
tau <- c("T1" = 0, "T2" = 1.5, "T3" = 3)
outcome <- mu + unname(tau[paste0("T", treatment)]) + stats::rnorm(n)
dat <- data.frame(outcome = outcome,
                  treatment = factor(paste0("T", treatment), levels = names(tau)),
                  X, check.names = FALSE)

specs <- data.frame(
  gps_model = c("logit", "logit", "gam", "gbm"),
  outcome_model = c("none", "lm", "gam", "rf"),
  stringsAsFactors = FALSE
)
fits <- vector("list", nrow(specs))
rows <- vector("list", nrow(specs))
for (i in seq_len(nrow(specs))) {
  message("Simulation illustration specification ", i, "/", nrow(specs))
  set.seed(seed + i)
  fits[[i]] <- dr_gpsm(
    data = dat, treatment = 2, treatment_ref = "T1", covariate = 3:8,
    outcome = 1, gps_model = specs$gps_model[i],
    outcome_model = specs$outcome_model[i], folds = folds,
    fold_seed = seed + 100L + i, gps_seed = seed + 200L + i,
    outcome_seed = seed + 300L + i, match_ratio = 1L,
    nboot = nboot, boot_weight = "exp",
    gps_params = list(gbm = list(n.cores = 1L)),
    outcome_params = list(rf = list(ntree = 2000L, mtry = 3L),
                          gam = list(df_max = 6L), gbm = list(n.cores = 1L))
  )
  rows[[i]] <- transform(
    result_table(fits[[i]]),
    gps_model = specs$gps_model[i], outcome_model = specs$outcome_model[i]
  )
}
results <- do.call(rbind, rows)
truth <- c("T2vT1" = 1.5, "T3vT1" = 3, "T3vT2" = 1.5)
contrast_labels <- c("T2vT1" = "T2 vs T1", "T3vT1" = "T3 vs T1", "T3vT2" = "T3 vs T2")
results$truth <- unname(truth[results$contrast])
results$bias <- results$estimate - results$truth
results$covered <- results$ci_lower <= results$truth & results$ci_upper >= results$truth
results$method <- model_label(results$gps_model, results$outcome_model)
results$contrast_label <- unname(contrast_labels[results$contrast])

utils::write.csv(results, final_output("tables", "simulated_example.csv"), row.names = FALSE)
saveRDS(list(data = dat, fits = fits, results = results),
        final_output("tables", "simulated_example.rds"))

plot_data <- results
plot_data$method <- factor(plot_data$method, levels = rev(unique(plot_data$method)))
plot_data$contrast_label <- factor(plot_data$contrast_label,
                                   levels = unname(contrast_labels))
p_est <- ggplot2::ggplot(plot_data, ggplot2::aes(x = estimate, y = method)) +
  ggplot2::geom_vline(ggplot2::aes(xintercept = truth), colour = okabe_ito[["vermillion"]],
                       linetype = "dashed", linewidth = 0.55) +
  ggplot2::geom_errorbar(ggplot2::aes(xmin = ci_lower, xmax = ci_upper),
                         orientation = "y", width = 0, colour = okabe_ito[["blue"]],
                         linewidth = 0.65) +
  ggplot2::geom_point(size = 2.1, colour = okabe_ito[["blue"]]) +
  ggplot2::facet_wrap(~contrast_label, nrow = 1, scales = "free_x") +
  ggplot2::labs(
    x = "Estimated average treatment effect (95% confidence interval)", y = NULL,
    caption = "Dashed vertical lines show the data-generating truth."
  ) + theme_manuscript() +
  ggplot2::theme(panel.grid.major.y = ggplot2::element_line(colour = "grey92", linewidth = 0.25),
                 plot.caption = ggplot2::element_text(hjust = 0, size = 7.5))
save_publication_plot(p_est, "simulated_example_estimates", width = 7.2, height = 3.1)

latex <- data.frame(
  Contrast = results$contrast_label, Specification = results$method,
  Estimate = results$estimate, `95% CI` = sprintf("[%.3f, %.3f]", results$ci_lower, results$ci_upper),
  Truth = results$truth, Bias = results$bias,
  Covers = ifelse(results$covered, "Yes", "No"), check.names = FALSE
)
write_latex_table(latex, final_output("tables", "simulated_example.tex"),
                  "Three-treatment simulation illustration.", "tab:simulated-example")

print(results)
write_provenance(
  "simulated_example", proc.time()[["elapsed"]] - started,
  list(seed = seed, n = n, folds = folds, nboot = nboot, boot_weight = "exp",
       specifications = paste(paste(specs$gps_model, specs$outcome_model, sep = "+"), collapse = ","))
)
