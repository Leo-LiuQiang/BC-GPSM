# Derive manuscript application displays from completed, retained fits; no fitting.
# Required arguments: input_dir=.../applications output_dir=.../presentation
# Optional CLI argument: library_dir=... for the pinned installed package.
# The input directory and producing source identity are recorded in the manifest.
stage_c_application_presentation <- function(input_root, output_root) {
input_dir <- normalizePath(input_root, mustWork = TRUE)
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
output_dir <- normalizePath(output_root, mustWork = TRUE)
if (identical(input_dir, output_dir)) stop("Presentation output must differ from fitted-result input.")
stopifnot(requireNamespace("BC.GPSM", quietly = TRUE),
          requireNamespace("ggplot2", quietly = TRUE))
for (subdir in c("figures", "tables")) dir.create(file.path(output_dir, subdir), showWarnings = FALSE)
input_files <- list.files(input_dir, recursive = TRUE, full.names = TRUE)
input_files <- input_files[!dir.exists(input_files)]
input_hashes <- tools::md5sum(input_files)
datasets <- c(actg175 = "ACTG 175", project_star = "Project STAR (descriptive)")
gps_names <- c(logit = "Logit", gam = "GAM", gbm = "GBM")
outcome_names <- c(none = "Intercept only", lm = "Linear", rf = "RF", gam = "GAM", gbm = "GBM")
contrast_names <- c("ZDV+ddIvZDV" = "ZDV+ddI vs ZDV", "ZDV+zalvZDV" = "ZDV+zal vs ZDV",
  "ddIvZDV" = "ddI vs ZDV", "ZDV+zalvZDV+ddI" = "ZDV+zal vs ZDV+ddI",
  "ddIvZDV+ddI" = "ddI vs ZDV+ddI", "ddIvZDV+zal" = "ddI vs ZDV+zal",
  "SmallvRegular" = "Small vs regular", "Regular + aidevRegular" = "Aide vs regular",
  "Regular + aidevSmall" = "Aide vs small")
covariate_names <- c(age = "Age", wtkg = "Weight", race = "Non-White race", gender = "Male",
  hemo = "Hemophilia", homo = "Homosexual activity", drugs = "IV drug history",
  karnof = "Karnofsky score", symptom = "Symptomatic", oprior = "Prior non-ZDV therapy",
  z30 = "Recent ZDV", preanti = "Prior therapy (days)", str2 = "Prior therapy experience",
  strat = "Prior therapy duration stratum", cd40 = "Baseline CD4", cd80 = "Baseline CD8",
  genderfemale = "Female", gendermale = "Male", ethnicity3cauc = "White",
  ethnicity3afam = "Black", ethnicity3other = "Other race/ethnicity", birth = "Birth year",
  lunchkfree = "Free lunch", schoolkrural = "Rural school", schoolksuburban = "Suburban school",
  schoolkurban = "Urban school")
theme_article <- function(size = 9) {
  ggplot2::theme_classic(base_size = size) + ggplot2::theme(
    legend.position = "bottom", legend.title = ggplot2::element_text(face = "bold"),
    strip.background = ggplot2::element_rect(fill = "grey94", colour = NA),
    strip.text = ggplot2::element_text(face = "bold", size = size),
    plot.title = ggplot2::element_text(face = "bold", size = size + 1),
    axis.text = ggplot2::element_text(colour = "black"),
    panel.spacing = grid::unit(9, "pt"),
    plot.margin = ggplot2::margin(5, 5, 5, 5))
}
save_plot <- function(plot, stem, width, height) {
  path <- file.path(output_dir, "figures", stem)
  ggplot2::ggsave(paste0(path, ".pdf"), plot, width = width, height = height,
    units = "in", device = grDevices::cairo_pdf, bg = "white")
  ggplot2::ggsave(paste0(path, ".png"), plot, width = width, height = height,
    units = "in", dpi = 180, bg = "white")
}
write_table <- function(body, caption, label, stem, alignment) {
  lines <- c("\\begin{table}[p]", "\\centering", "\\scriptsize", "\\setlength{\\tabcolsep}{3pt}",
    paste0("\\begin{tabular}{", alignment, "}"), "\\toprule",
    paste(paste(names(body), collapse = " & "), "\\\\"), "\\midrule",
    apply(body, 1L, function(row) paste(paste(row, collapse = " & "), "\\\\")),
    "\\bottomrule", "\\end{tabular}", paste0("\\caption{\\label{", label, "}", caption, "}"),
    "\\end{table}")
  writeLines(lines, file.path(output_dir, "tables", paste0(stem, ".tex")))
  utils::write.csv(body, file.path(output_dir, "tables", paste0(stem, ".csv")), row.names = FALSE)
}
read_fit <- function(dataset, stem) {
  z <- readRDS(file.path(input_dir, dataset, "fits", paste0(stem, ".rds")))
  fit <- if (inherits(z, "bcgpsm")) z else z$fit
  stopifnot(inherits(fit, "bcgpsm"))
  list(record = z, fit = fit, design = BC.GPSM::matching_design(fit),
       diagnostics = BC.GPSM::matching_diagnostics(fit))
}
primary <- setNames(lapply(names(datasets), read_fit, stem = "logit_lm"), names(datasets))
balance <- overlap <- grids <- splits <- quality <- provenance <- list()
for (dataset in names(datasets)) {
  for (gps in names(gps_names)) {
    z <- read_fit(dataset, paste0(gps, "_lm"))
    d <- z$design
    dg <- z$diagnostics
    b <- dg$balance_max[dg$balance_max$sample == "After" | gps == "logit", ]
    b <- b[b$sample != "Before" | gps == "logit", ]
    b$design <- ifelse(b$sample == "Before", "Before", unname(gps_names[gps]))
    b$dataset <- datasets[dataset]
    balance[[paste(dataset, gps)]] <- b
    observed <- cbind(seq_along(d$treatment), as.integer(d$treatment))
    onehot <- matrix(0, nrow = nrow(d$probabilities), ncol = ncol(d$probabilities))
    onehot[observed] <- 1
    cross_distance <- unlist(lapply(levels(d$treatment), function(arm)
      d$distances[[arm]][d$treatment != arm, , drop = FALSE]), use.names = FALSE)
    quality[[paste(dataset, gps)]] <- data.frame(dataset = dataset, gps = gps,
      log_loss = -mean(log(d$probabilities[observed])),
      brier = mean(rowSums((d$probabilities - onehot)^2)),
      maximum_smd = max(dg$balance_max$abs_smd[dg$balance_max$sample == "After"]),
      minimum_ess = min(dg$reuse_summary$effective_sample_size),
      maximum_weight = max(dg$reuse_summary$maximum_reuse_weight),
      unique_coordinates = nrow(unique(as.data.frame(d$coordinates))),
      zero_distance_percent = 100 * mean(cross_distance == 0))
  }
  overlap[[dataset]] <- transform(primary[[dataset]]$diagnostics$overlap_coordinates,
    dataset = unname(datasets[dataset]))
  grids[[dataset]] <- transform(utils::read.csv(file.path(input_dir, dataset,
    "paired_grid_results.csv"), stringsAsFactors = FALSE), dataset = dataset)
  splits[[dataset]] <- transform(utils::read.csv(file.path(input_dir, dataset,
    "split_sensitivity_results.csv"), stringsAsFactors = FALSE), dataset = dataset)
  stopifnot(nrow(grids[[dataset]]) == if (dataset == "actg175") 90L else 45L,
    length(unique(splits[[dataset]]$fold_seed)) == 5L)
  provenance[[dataset]] <- list(primary_provenance = primary[[dataset]]$record$provenance,
    primary_metadata = attr(primary[[dataset]]$fit, "metadata", exact = TRUE))
}
balance <- do.call(rbind, balance)
balance$label <- unname(covariate_names[balance$covariate])
stopifnot(!anyNA(balance$label))
balance$design <- factor(balance$design, levels = c("Before", "Logit", "GAM", "GBM"))
# Display primary and the flexible GPS stress case; the complete three-GPS table is supplementary.
shown_balance <- balance[balance$design != "GAM", ]
p_balance <- ggplot2::ggplot(shown_balance,
    ggplot2::aes(abs_smd, reorder(label, abs_smd), colour = design, shape = design)) +
  ggplot2::geom_vline(xintercept = .10, linetype = "dashed", colour = "grey60") +
  ggplot2::geom_point(size = 1.9, alpha = .9) +
  ggplot2::facet_wrap(~dataset, ncol = 2, scales = "free") +
  ggplot2::scale_colour_manual(values = c(Before = "#555555", Logit = "#0072B2", GBM = "#D55E00")) +
  ggplot2::scale_shape_manual(values = c(Before = 1, Logit = 16, GBM = 17)) +
  ggplot2::labs(x = "Maximum pairwise absolute SMD", y = NULL, colour = "GPS design", shape = "GPS design") +
  theme_article(9)
save_plot(p_balance, "applications_design", 7.2, 3.7)

grid <- do.call(rbind, grids)
split <- do.call(rbind, splits)
reference <- c("ZDV+ddIvZDV", "ZDV+zalvZDV", "ddIvZDV", "SmallvRegular", "Regular + aidevRegular")
g <- grid[grid$contrast %in% reference, ]
s <- split[split$contrast %in% reference, ]
panel <- function(dataset, contrast) paste(unname(datasets[dataset]), unname(contrast_names[contrast]), sep = "\n")
g$panel <- panel(g$dataset, g$contrast)
s$panel <- panel(s$dataset, s$contrast)
panel_order <- panel(c(rep("actg175", 3), rep("project_star", 2)), reference)
g$panel <- factor(g$panel, levels = panel_order)
s$panel <- factor(s$panel, levels = panel_order)
g$group <- factor(unname(gps_names[g$gps_model]), levels = c("Five splits", "GBM", "GAM", "Logit"))
g$outcome <- factor(unname(outcome_names[g$outcome_model]), levels = unname(outcome_names))
s$group <- factor("Five splits", levels = levels(g$group))
baseline <- s[s$fold_seed == 20260825L, ]
p_sensitivity <- ggplot2::ggplot() +
  ggplot2::geom_vline(data = baseline, ggplot2::aes(xintercept = estimate),
    linetype = "dashed", colour = "grey60") +
  ggplot2::geom_point(data = g,
    ggplot2::aes(estimate, group, colour = outcome, shape = outcome),
    position = ggplot2::position_dodge(width = .55), size = 2) +
  ggplot2::geom_point(data = s, ggplot2::aes(estimate, group),
    colour = "black", shape = 4, size = 1.8, stroke = .6) +
  ggplot2::facet_wrap(~panel, ncol = 3, scales = "free_x") +
  ggplot2::scale_colour_manual(values = c("#555555", "#0072B2", "#009E73", "#D55E00", "#CC79A7")) +
  ggplot2::scale_shape_manual(values = c(1, 16, 17, 15, 18)) +
  ggplot2::scale_y_discrete(limits = c("Five splits", "GBM", "GAM", "Logit")) +
  ggplot2::labs(x = "Point estimate (ACTG: CD4 cells/mm³; STAR: SD units)", y = NULL,
    colour = "Outcome learner", shape = "Outcome learner") + theme_article(8.5) +
  ggplot2::theme(legend.key.width = grid::unit(7, "pt"))
save_plot(p_sensitivity, "applications_sensitivity", 7.2, 3.8)

overlap <- do.call(rbind, overlap)
arm_colors <- c("ZDV" = "#0072B2", "ZDV+ddI" = "#D55E00", "ZDV+zal" = "#009E73", "ddI" = "#CC79A7",
  "Regular" = "#0072B2", "Small" = "#D55E00", "Regular + aide" = "#009E73")
p_overlap <- ggplot2::ggplot(overlap, ggplot2::aes(value, colour = observed_arm)) +
  ggplot2::geom_density(linewidth = .6) +
  ggplot2::facet_wrap(~dataset + coordinate, scales = "free", ncol = 3) +
  ggplot2::scale_colour_manual(values = arm_colors) +
  ggplot2::labs(x = "Capped additive log-ratio coordinate", y = "Density",
    colour = "Observed arm within study") + theme_article(8.5)
save_plot(p_overlap, "applications_overlap", 7.2, 3.7)

for (dataset in names(datasets)) {
  groups <- if (dataset == "actg175") list(reference = reference[1:3],
    active = c("ZDV+zalvZDV+ddI", "ddIvZDV+ddI", "ddIvZDV+zal")) else list(star = names(contrast_names)[7:9])
  for (group in names(groups)) {
    contrasts <- groups[[group]]
    specs <- expand.grid(outcome = names(outcome_names), gps = names(gps_names), stringsAsFactors = FALSE)
    body <- data.frame(Specification = paste(gps_names[specs$gps], "+", outcome_names[specs$outcome]))
    for (contrast in contrasts) {
      body[[unname(contrast_names[contrast])]] <- vapply(seq_len(nrow(specs)), function(i) {
        z <- grid[grid$dataset == dataset & grid$contrast == contrast &
          grid$gps_model == specs$gps[i] & grid$outcome_model == specs$outcome[i], ]
        stopifnot(nrow(z) == 1L)
        if (dataset == "actg175") sprintf("%.2f [%.2f, %.2f]", z$estimate, z$ci_lower, z$ci_upper)
        else sprintf("%.3f", z$estimate)
      }, character(1))
    }
    stem <- if (dataset == "actg175") paste0("applications_grid_actg_", group) else "applications_grid_star"
    caption <- if (dataset == "actg175") paste("ACTG 175 common-fold nuisance grid,", group,
      "contrasts in cells/mm$^3$. Brackets contain nominal pointwise 95\\% multiplier intervals with the inferential limitations stated in the article.") else
      "Project STAR common-fold nuisance grid. All entries are descriptive standardized-score point estimates; no intervals or significance classifications are reported."
    write_table(body, caption, paste0("tab:supp-", stem), stem, "lrrr")
  }
}
quality <- do.call(rbind, quality)
utils::write.csv(quality, file.path(output_dir, "tables", "applications_design_quality_numeric.csv"), row.names = FALSE)
quality_body <- data.frame(Study = ifelse(quality$dataset == "actg175", "ACTG", "STAR"),
  GPS = gps_names[quality$gps], `Log loss` = sprintf("%.4f", quality$log_loss),
  Brier = sprintf("%.4f", quality$brier), `Max. SMD` = sprintf("%.3f", quality$maximum_smd),
  `Min. ESS` = sprintf("%.1f", quality$minimum_ess), `Max. weight` = quality$maximum_weight,
  check.names = FALSE)
write_table(quality_body, "Out-of-fold treatment-prediction quality and actual donor-design diagnostics. Brier loss sums squared errors over treatment arms before averaging over observations. One graph is shared by all five outcome learners for each GPS learner.",
  "tab:supp-applications-quality", "applications_prediction_quality", "llrrrrr")
reuse_rows <- lapply(names(datasets), function(dataset) {
  r <- primary[[dataset]]$diagnostics$reuse_summary
  distance <- primary[[dataset]]$diagnostics$match_distance_summary
  distance <- distance[match(r$target, distance$target), ]
  data.frame(Study = ifelse(dataset == "actg175", "ACTG", "STAR"), Arm = r$target,
    ESS = sprintf("%.1f", r$effective_sample_size), `Max. weight` = r$maximum_reuse_weight,
    `Top 1\\% (\\%)` = sprintf("%.2f", 100 * r$top_one_percent_weight_share),
    `Median distance` = sprintf("%.3f", distance$median),
    `99th percentile` = sprintf("%.3f", distance$q99), check.names = FALSE)
})
write_table(do.call(rbind, reuse_rows), "Primary fitted-design donor reuse and cross-arm match distances. Top 1\\% reports the fraction of each arm's total weight assigned to its most heavily weighted 1\\% of donors. Distances use the actual globally scaled matching coordinates; own-arm self use is excluded.",
  "tab:supp-applications-reuse", "applications_reuse_summary", "llrrrrr")
outcome_quality <- data.frame(`Outcome learner` = unname(outcome_names), check.names = FALSE)
for (dataset in names(datasets)) {
  outcome_quality[[if (dataset == "actg175") "ACTG RMSE" else "STAR RMSE"]] <-
    vapply(names(outcome_names), function(outcome) {
      d <- read_fit(dataset, paste0("logit_", outcome))$design
      prediction <- d$outcome_predictions[cbind(as.integer(d$treatment), seq_along(d$treatment))]
      sprintf("%.4f", sqrt(mean((prediction - d$outcome)^2)))
    }, character(1))
}
write_table(outcome_quality, "Observed-arm out-of-fold outcome prediction RMSE. Outcome units are CD4 cells/mm$^3$ for ACTG and standardized score for STAR. Each learner's predictions are shared across the three GPS specifications.",
  "tab:supp-applications-outcome-quality", "applications_outcome_quality", "lrr")
primary_numeric <- do.call(rbind, lapply(names(datasets), function(dataset) {
  z <- primary[[dataset]]$fit
  data.frame(dataset = dataset, contrast = names(z$estimate), estimate = z$estimate,
    ci_lower = z$ci_lower, ci_upper = z$ci_upper, row.names = NULL)
}))
utils::write.csv(primary_numeric, file.path(output_dir, "tables", "applications_primary_numeric.csv"), row.names = FALSE)
benchmark_inputs <- list()
canonical_contrast <- function(x) {
  x <- gsub("zalcitabine", "zal", tolower(x), fixed = TRUE)
  x <- gsub(" vs ", "v", x, fixed = TRUE)
  gsub("[[:space:]]+", "", x)
}
for (dataset in names(datasets)) {
  benchmark_path <- file.path(input_dir, dataset, "benchmark_results.csv")
  if (!file.exists(benchmark_path) && grepl("^stage_B_", basename(input_dir))) {
    # Explicit legacy input mode for the provisional review. Full runs require fresh benchmarks.
    benchmark_path <- file.path(input_dir, "..", "final", "tables",
      if (dataset == "actg175") "actg175_all_pairwise_primary.csv" else "project_star_primary_results.csv")
  }
  benchmark_path <- normalizePath(benchmark_path, mustWork = TRUE)
  benchmark_inputs[[dataset]] <- tools::md5sum(benchmark_path)
  b <- utils::read.csv(benchmark_path, stringsAsFactors = FALSE)
  b <- b[b$estimator_class == "Comparator", ]
  b$key <- canonical_contrast(b$contrast_label)
  b$display_method <- ifelse(grepl("ANCOVA", b$method), "ANCOVA (HC3)",
    ifelse(grepl("sGPSM", b$method), "sGPSM", "Mean difference"))
  p <- primary_numeric[primary_numeric$dataset == dataset, ]
  p$key <- canonical_contrast(p$contrast)
  digits <- if (dataset == "actg175") 2L else 3L
  display <- function(row) {
    stopifnot(nrow(row) == 1L)
    if (dataset == "actg175") sprintf("%.2f [%.2f, %.2f]", row$estimate, row$ci_lower, row$ci_upper)
    else sprintf("%.3f", row$estimate)
  }
  if (dataset == "actg175") {
    contrasts <- names(contrast_names)[1:6]
    body <- data.frame(Contrast = unname(contrast_names[contrasts]), check.names = FALSE)
    body[["Logit + linear"]] <- vapply(contrasts, function(x) display(p[p$key == canonical_contrast(x), ]), character(1))
    for (method in c("sGPSM", "ANCOVA (HC3)")) {
      body[[method]] <- vapply(contrasts, function(x)
        display(b[b$key == canonical_contrast(x) & b$display_method == method, ]), character(1))
    }
    write_table(body, "ACTG 175 primary all-pairs table counterpart; nominal pointwise intervals have the scope stated in the article.",
      "tab:actg-all-pairs-generated", "applications_main_actg", "lrrr")
  } else {
    body <- data.frame(Estimator = c("Logit + linear", "Mean difference", "ANCOVA"))
    for (contrast in names(contrast_names)[7:8]) {
      body[[unname(contrast_names[contrast])]] <- c(display(p[p$key == canonical_contrast(contrast), ]),
        vapply(c("Mean difference", "ANCOVA (HC3)"), function(method)
          display(b[b$key == canonical_contrast(contrast) & b$display_method == method, ]), character(1)))
    }
    write_table(body, "Project STAR primary table counterpart. Descriptive standardized-score point estimates only.",
      "tab:star-results-generated", "applications_main_star", "lrr")
  }
}
range_rows <- lapply(names(contrast_names), function(contrast) {
  dataset <- if (contrast %in% names(contrast_names)[1:6]) "actg175" else "project_star"
  g <- grid[grid$dataset == dataset & grid$contrast == contrast, ]
  s <- split[split$dataset == dataset & split$contrast == contrast, ]
  digits <- if (dataset == "actg175") 2L else 3L
  f <- function(x) formatC(x, format = "f", digits = digits)
  data.frame(Study = ifelse(dataset == "actg175", "ACTG", "STAR"), Contrast = contrast_names[contrast],
    Primary = f(s$estimate[s$fold_seed == 20260825L]),
    `Common-fold grid` = paste(f(range(g$estimate)), collapse = " to "),
    `Five splits` = paste(f(range(s$estimate)), collapse = " to "),
    `Split SD` = f(stats::sd(s$estimate)), check.names = FALSE)
})
write_table(do.call(rbind, range_rows), "Point-estimate ranges for the 15 common-fold nuisance specifications and five primary fold assignments. Split SD describes these five runs, not sampling uncertainty. STAR entries remain descriptive.",
  "tab:supp-applications-ranges", "applications_split_ranges", "llrrrr")

# Companion checks use exactly the printed summary calculation without refitting.
actg <- primary$actg175
printed <- capture.output({
  print(round(tapply(actg$diagnostics$balance_max$abs_smd,
    actg$diagnostics$balance_max$sample, max), 3))
  print(data.frame(arm = actg$diagnostics$reuse_summary$target,
    ESS = round(actg$diagnostics$reuse_summary$effective_sample_size, 1),
    max_weight = actg$diagnostics$reuse_summary$maximum_reuse_weight))
  print(range(rowSums(actg$design$weights)))
})
writeLines(printed, file.path(output_dir, "APPLICATION_PRINTED_DIAGNOSTICS.txt"))
stopifnot(identical(unname(input_hashes), unname(tools::md5sum(names(input_hashes)))))
stopifnot(all(vapply(benchmark_inputs, function(x)
  identical(unname(x), unname(tools::md5sum(names(x)))), logical(1))))
builder_snapshot <- deparse(sys.function(), width.cutoff = 120L)
builder_snapshot[1L] <- paste("stage_c_application_presentation <-", builder_snapshot[1L])
builder_path <- file.path(output_dir, "APPLICATION_BUILDER_FUNCTION.R")
writeLines(builder_snapshot, builder_path)
manifest <- list(created_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
  input_dir = input_dir, input_md5 = input_hashes, output_dir = output_dir,
  benchmark_inputs = benchmark_inputs,
  builder_function_md5 = tools::md5sum(builder_path),
  installed_package = find.package("BC.GPSM"),
  installed_version = as.character(utils::packageVersion("BC.GPSM")),
  producing_records = provenance, session_info = capture.output(sessionInfo()),
  note = "No fits, predictions, matches, or bootstrap draws were recomputed. Inputs are unchanged. Diagnostics were obtained through the installed exported accessors.")
saveRDS(manifest, file.path(output_dir, "APPLICATION_PRESENTATION_PROVENANCE.rds"))
writeLines(capture.output(str(manifest, max.level = 2)), file.path(output_dir, "APPLICATION_PRESENTATION_PROVENANCE.txt"))
message("Application presentation written to ", output_dir)

invisible(list(figures = list.files(file.path(output_dir, "figures"), full.names = TRUE),
               tables = list.files(file.path(output_dir, "tables"), full.names = TRUE)))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  argument <- function(key, default = NULL) {
    hit <- args[startsWith(args, paste0(key, "="))]
    if (!length(hit)) return(default)
    sub(paste0(key, "="), "", tail(hit, 1L), fixed = TRUE)
  }
  input <- argument("input_dir"); output <- argument("output_dir")
  if (is.null(input) || is.null(output)) stop("Supply input_dir and output_dir explicitly.")
  library_dir <- argument("library_dir")
  if (!is.null(library_dir)) .libPaths(c(normalizePath(library_dir, mustWork = TRUE), .libPaths()))
  stage_c_application_presentation(input, output)
}
