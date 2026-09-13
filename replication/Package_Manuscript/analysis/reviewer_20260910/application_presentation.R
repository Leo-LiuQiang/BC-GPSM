# Derived, point-only reviewer displays; no fitting or interval construction.
rr_application_presentation <- function(diagnostics_root, output_root, input_root = NULL) {
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  library(ggplot2)
  summary <- read.csv(file.path(diagnostics_root, "permutation_summary.csv"), check.names = FALSE)
  design <- read.csv(file.path(diagnostics_root, "permutation_design_all.csv"), check.names = FALSE)
  points <- rr_bind(lapply(list.files(diagnostics_root, "_permutation_points[.]csv$", full.names = TRUE), read.csv))
  selected <- points[(points$dataset == "actg175" & points$contrast == "ZDV+ddIvZDV") |
                       (points$dataset == "project_star" & points$contrast == "SmallvRegular"), ]
  selected$panel <- ifelse(selected$dataset == "actg175", "ACTG: ZDV + ddI versus ZDV (CD4 change)",
                           "STAR: Small versus Regular (descriptive SD units)")
  selected$model <- factor(selected$model, levels = c("gbm", "gam", "logit"), labels = c("GBM", "GAM", "Multinomial logit"))
  selected$y <- as.integer(selected$model) + ((selected$permutation %% 11) - 5) * .022
  baseline <- selected[selected$permutation == 0L, ]; baseline$y <- as.integer(baseline$model)
  p <- ggplot(selected[selected$permutation > 0L, ], aes(estimate, y, colour = model)) +
    geom_point(size = 1.35, alpha = .5) +
    geom_point(data = baseline, aes(estimate, y), inherit.aes = FALSE, shape = 18, size = 3.6, colour = "black") +
    facet_wrap(~panel, ncol = 1, scales = "free_x") +
    scale_y_continuous(breaks = 1:3, labels = levels(selected$model), limits = c(.6, 3.4)) +
    scale_colour_manual(values = c("GBM" = "#B34B36", "GAM" = "#397D74", "Multinomial logit" = "#315C99")) +
    labs(x = "Point estimate under 100 fixed-design row permutations", y = NULL,
      caption = "Black diamond: original row order. Probabilities, outcome predictions, folds and final coordinates remain fixed.\nThe point spread measures order sensitivity; it is not an interval for population uncertainty.") +
    theme_bw(base_size = 10) + theme(legend.position = "none", panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(), strip.background = element_rect(fill = "#F0F3F6"), plot.caption = element_text(hjust = 0))
  ggsave(file.path(output_root, "permutation_sensitivity.pdf"), p, width = 8.2, height = 5.7)
  ggsave(file.path(output_root, "permutation_sensitivity.png"), p, width = 8.2, height = 5.7, dpi = 180)
  flags <- read.csv(file.path(diagnostics_root, "descriptive_design_flags.csv"))
  rows <- rr_bind(lapply(seq_len(nrow(flags)), function(i) {
    z <- flags[i, ]
    data.frame(dataset = z$dataset, model = z$model,
      metric = c("Largest absolute SMD versus target", "Minimum ESS / observed arm size", "Largest donor weight / target size"),
      value = c(z$max_target_abs_smd, z$min_ESS_fraction, z$max_weight_share),
      threshold = c(.25, .25, .05))
  }))
  rows$metric <- factor(rows$metric, levels = c("Largest absolute SMD versus target", "Minimum ESS / observed arm size", "Largest donor weight / target size"))
  rows$dataset <- factor(rows$dataset, levels = c("actg175", "project_star"), labels = c("ACTG", "STAR (descriptive)"))
  rows$model <- factor(rows$model, levels = c("gbm", "gam", "logit"), labels = c("GBM", "GAM", "Multinomial logit"))
  p2 <- ggplot(rows, aes(value, model, colour = model)) + geom_point(size = 2.6) +
    geom_vline(aes(xintercept = threshold), colour = "grey55", linetype = 2) +
    facet_grid(dataset ~ metric, scales = "free_x") +
    scale_colour_manual(values = c("GBM" = "#B34B36", "GAM" = "#397D74", "Multinomial logit" = "#315C99")) +
    labs(x = NULL, y = NULL, caption = "SMDs compare each weighted arm with the unweighted pooled target using its fixed sample SD.\nDashed values are the original illustrative .25 / .25 / .05 screening thresholds, not validity criteria.") +
    theme_bw(base_size = 9) + theme(legend.position = "none", panel.grid.minor = element_blank(),
       panel.grid.major.y = element_blank(), strip.background = element_rect(fill = "#F0F3F6"), plot.caption = element_text(hjust = 0))
  ggsave(file.path(output_root, "target_and_concentration.pdf"), p2, width = 10.8, height = 4.7)
  ggsave(file.path(output_root, "target_and_concentration.png"), p2, width = 10.8, height = 4.7, dpi = 180)
  changed <- rr_bind(lapply(split(design[design$permutation > 0L, ],
                           interaction(design$dataset[design$permutation > 0L], design$model[design$permutation > 0L], drop = TRUE)), function(z)
    data.frame(dataset = z$dataset[1L], model = z$model[1L],
       min_changed_fraction = min(z$donor_assignment_changed), max_changed_fraction = max(z$donor_assignment_changed))))
  rr_csv(changed, file.path(output_root, "donor_assignment_changes.csv"))
  geo <- read.csv(file.path(diagnostics_root, "fixed_probability_reference_points.csv"))
  geo_summary <- rr_bind(lapply(split(geo, interaction(geo$dataset, geo$model, geo$contrast, drop = TRUE)), function(z)
     data.frame(dataset = z$dataset[1L], model = z$model[1L], contrast = z$contrast[1L], baseline = z$baseline[1L],
       minimum = min(z$estimate), maximum = max(z$estimate), max_abs_delta = max(abs(z$delta)))))
  rr_csv(geo_summary, file.path(output_root, "fixed_probability_reference_summary.csv"))
  if (!is.null(input_root)) {
    fit <- readRDS(file.path(input_root, "actg175", "fits", "gbm_lm.rds"))$fit
    d <- BC.GPSM::matching_design(fit); b <- BC.GPSM::matching_diagnostics(fit)$balance_pairwise
    a <- b[b$sample == "After", ]; a <- a[order(-a$abs_smd, a$pair, a$covariate), ]
    rr_csv(head(a, 1L), file.path(output_root, "actg_gbm_worst_design_imbalance.csv"))
    ids <- data.frame(retained_id = seq_along(d$treatment), analytic_row_name = rownames(d$covariates),
      original_input_row = d$row_index)
    rr_csv(ids, file.path(output_root, "actg_retained_id_map.csv"))
  }
  jsonlite::write_json(list(status = "Completed fixed-design diagnostics; operational timing phase reported separately",
    number_permutations = max(points$permutation), contrast_summaries = summary, assignment_changes = changed,
    fixed_probability_reference_summaries = geo_summary, descriptive_flags = flags,
    interpretation = c("Order perturbations attach predictions and folds to stable retained IDs; no nuisance refits.",
      "Ranges/SDs here describe order or geometry sensitivity, not population uncertainty.",
      "Workflow thresholds were declared for this reviewer study after the earlier applications; they are illustrative and not universal validity criteria.",
      "Pairwise or target balance does not establish validity of the outcome-adjusted estimator.",
      "STAR is a diagnostic stress case; no substantive effect or significance conclusion is supported by this exercise.")),
    file.path(output_root, "APPLICATION_DIAGNOSTIC_SUMMARY.json"), pretty = TRUE, auto_unbox = TRUE, digits = 16)
  rr_source_manifest(list.files(diagnostics_root, "[.]csv$", full.names = TRUE), file.path(output_root, "input_manifest.csv"))
  invisible(output_root)
}
