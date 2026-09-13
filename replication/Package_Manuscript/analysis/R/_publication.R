if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Package 'ggplot2' is required for manuscript figures.")
}

okabe_ito <- c(
  black = "#000000", orange = "#E69F00", sky = "#56B4E9",
  green = "#009E73", yellow = "#F0E442", blue = "#0072B2",
  vermillion = "#D55E00", purple = "#CC79A7", grey = "#777777"
)

theme_manuscript <- function(base_size = 8.5, base_family = "sans") {
  ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      plot.title.position = "plot",
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 0.5,
                                         margin = ggplot2::margin(b = 5)),
      plot.subtitle = ggplot2::element_text(size = base_size - 0.5, colour = "grey25",
                                            margin = ggplot2::margin(b = 6)),
      axis.title = ggplot2::element_text(size = base_size),
      axis.text = ggplot2::element_text(size = base_size - 0.5, colour = "black"),
      strip.background = ggplot2::element_rect(fill = "grey94", colour = NA),
      strip.text = ggplot2::element_text(face = "bold", size = base_size - 0.5,
                                         margin = ggplot2::margin(3, 3, 3, 3)),
      panel.spacing = grid::unit(5, "pt"),
      legend.position = "bottom",
      legend.title = ggplot2::element_text(face = "bold"),
      legend.key.width = grid::unit(13, "pt"),
      plot.margin = ggplot2::margin(5, 7, 5, 5)
    )
}

save_publication_plot <- function(plot, stem, width = 7.2, height = 4.8) {
  ensure_dirs()
  base <- final_output("figures", stem)
  ggplot2::ggsave(
    paste0(base, ".pdf"), plot = plot, width = width, height = height,
    units = "in", device = grDevices::cairo_pdf, bg = "white"
  )
  invisible(plot)
}

model_label <- function(gps, outcome) {
  gps_name <- c(logit = "Logit", gam = "GAM", gbm = "GBM")[gps]
  out_name <- c(none = "Intercept only", lm = "Linear", gam = "GAM",
                rf = "RF", gbm = "GBM")[outcome]
  paste0(unname(gps_name), " + ", unname(out_name))
}

short_model_label <- function(x) {
  x <- gsub("Multinomial logit", "Logit", x, fixed = TRUE)
  gsub("Random forest", "RF", x, fixed = TRUE)
}

clean_covariate_label <- function(x) {
  replacements <- c(
    age = "Age", wtkg = "Weight", race = "Non-White race", gender = "Male",
    hemo = "Hemophilia", homo = "Homosexual activity", drugs = "IV drug history",
    karnof = "Karnofsky score", symptom = "Symptomatic", oprior = "Prior non-ZDV therapy",
    z30 = "Recent ZDV", preanti = "Prior therapy (days)", str2 = "Prior therapy experience",
    strat = "Prior therapy duration stratum", cd40 = "Baseline CD4", cd80 = "Baseline CD8",
    genderfemale = "Female", gendermale = "Male", ethnicity3cauc = "White",
    ethnicity3afam = "Black", ethnicity3other = "Other race/ethnicity",
    birth = "Birth year", lunchkfree = "Free lunch", schoolk = "Kindergarten school",
    schoolkrural = "Rural school", schoolksuburban = "Suburban school",
    schoolkurban = "Urban school"
  )
  out <- unname(replacements[x])
  out[is.na(out)] <- gsub("[._]", " ", x[is.na(out)])
  out
}

make_diagnostics <- function(data, treatment, covariate, treatment_ref,
                             stem, arm_labels = NULL, seed = 1L,
                             gps_model = "logit") {
  gps_data <- gps_pre_process(
    data = data, treatment = treatment, treatment_ref = treatment_ref,
    covariate = covariate, gps_model = gps_model,
    gps_params = list(gbm = list(n.cores = 1L)), seed = seed, fit_gps = TRUE
  )
  trt_name <- names(gps_data)[treatment]
  trt <- gps_data[[trt_name]]
  coords <- grep("^loggps_", names(gps_data), value = TRUE)
  overlap <- do.call(rbind, lapply(coords, function(coord) {
    arm <- sub("^loggps_", "", coord)
    data.frame(
      coordinate = sprintf("log{GPS(%s) / GPS(%s)}", arm, treatment_ref),
      observed_arm = as.character(trt), value = gps_data[[coord]],
      stringsAsFactors = FALSE
    )
  }))
  if (!is.null(arm_labels)) {
    overlap$observed_arm <- unname(arm_labels[overlap$observed_arm])
  }
  overlap$observed_arm <- factor(overlap$observed_arm, levels = unique(overlap$observed_arm))

  q <- stats::aggregate(
    value ~ coordinate + observed_arm, data = overlap,
    FUN = function(z) stats::quantile(z, c(0.01, 0.5, 0.99), names = FALSE)
  )
  q_values <- if (is.matrix(q$value)) q$value else do.call(rbind, q$value)
  q <- cbind(q[c("coordinate", "observed_arm")], as.data.frame(q_values))
  names(q)[3:5] <- c("q01", "median", "q99")
  support <- do.call(rbind, lapply(split(q, q$coordinate), function(z) {
    data.frame(
      coordinate = z$coordinate[1L],
      common_lower = max(z$q01), common_upper = min(z$q99),
      common_width = max(0, min(z$q99) - max(z$q01))
    )
  }))

  balance_object <- balance_check_plot(
    data = data, treatment = treatment, treatment_ref = treatment_ref,
    covariate = covariate, match_on = "gps", gps_model = gps_model,
    gps_params = list(gbm = list(n.cores = 1L)), fit_gps = TRUE,
    match_ratio = 1L, style = "love", return_data = TRUE
  )
  balance <- balance_object$balance
  balance_max <- stats::aggregate(
    abs_smd ~ covariate + sample, data = balance, FUN = max
  )
  balance_max$sample <- factor(
    ifelse(balance_max$sample == "Before matching", "Before", "After"),
    levels = c("Before", "After")
  )
  balance_max$label <- clean_covariate_label(balance_max$covariate)
  order_data <- balance_max[balance_max$sample == "Before", ]
  order_data <- order_data[order(order_data$abs_smd), ]
  balance_max$label <- factor(balance_max$label, levels = order_data$label)

  p_overlap <- ggplot2::ggplot(
    overlap, ggplot2::aes(x = value, colour = observed_arm, linetype = observed_arm)
  ) +
    ggplot2::geom_density(linewidth = 0.65, adjust = 1.05) +
    ggplot2::facet_wrap(~coordinate, scales = "free", nrow = 1) +
    ggplot2::scale_colour_manual(values = unname(okabe_ito[c("blue", "vermillion", "green", "purple")])) +
    ggplot2::scale_linetype_manual(values = c("solid", "22", "42", "13")) +
    ggplot2::labs(
      title = "A  Generalized propensity-score overlap",
      x = "Additive log-ratio coordinate", y = "Density",
      colour = "Observed arm", linetype = "Observed arm"
    ) +
    theme_manuscript() +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_line(colour = "grey91", linewidth = 0.25))

  p_balance <- ggplot2::ggplot(
    balance_max, ggplot2::aes(x = abs_smd, y = label, shape = sample, fill = sample)
  ) +
    ggplot2::geom_vline(xintercept = 0.10, linetype = "dashed", colour = okabe_ito[["vermillion"]], linewidth = 0.5) +
    ggplot2::geom_segment(
      data = reshape(balance_max[, c("label", "sample", "abs_smd")],
                     idvar = "label", timevar = "sample", direction = "wide"),
      ggplot2::aes(x = abs_smd.Before, xend = abs_smd.After, y = label, yend = label),
      inherit.aes = FALSE, colour = "grey76", linewidth = 0.45
    ) +
    ggplot2::geom_point(size = 2.2, colour = "black", stroke = 0.55) +
    ggplot2::scale_shape_manual(values = c(Before = 21, After = 22)) +
    ggplot2::scale_fill_manual(values = c(Before = "white", After = okabe_ito[["blue"]])) +
    ggplot2::labs(
      title = "B  Covariate balance after GPS matching",
      x = "Maximum pairwise absolute standardized mean difference", y = NULL,
      shape = NULL, fill = NULL
    ) +
    theme_manuscript() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_line(colour = "grey92", linewidth = 0.25))

  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("Package 'patchwork' is required to assemble manuscript diagnostics.")
  }
  combined <- p_overlap / p_balance + patchwork::plot_layout(heights = c(0.78, 1.22))
  save_publication_plot(combined, stem, width = 7.2, height = 7.2)
  utils::write.csv(overlap, final_output("tables", paste0(stem, "_overlap_coordinates.csv")), row.names = FALSE)
  utils::write.csv(q, final_output("tables", paste0(stem, "_overlap_quantiles.csv")), row.names = FALSE)
  utils::write.csv(support, final_output("tables", paste0(stem, "_common_support.csv")), row.names = FALSE)
  utils::write.csv(balance, final_output("tables", paste0(stem, "_balance_pairwise.csv")), row.names = FALSE)
  utils::write.csv(balance_max, final_output("tables", paste0(stem, "_balance_max.csv")), row.names = FALSE)
  invisible(list(plot = combined, overlap = overlap, support = support,
                 balance = balance, balance_max = balance_max, gps_data = gps_data))
}

make_forest_plot <- function(results, stem, x_label, method_levels = NULL,
                             width = 7.2, height = 4.2, digits = 2L) {
  if (is.null(method_levels)) method_levels <- unique(results$method)
  results$method <- short_model_label(as.character(results$method))
  method_levels <- short_model_label(as.character(method_levels))
  results$method <- factor(results$method, levels = rev(method_levels))
  results$contrast_label <- factor(results$contrast_label,
                                   levels = unique(results$contrast_label))
  number_format <- paste0("%.", digits, "f (%.", digits, "f, %.", digits, "f)")
  results$estimate_ci <- sprintf(
    number_format, results$estimate, results$ci_lower, results$ci_upper
  )

  panel_count <- length(unique(results$contrast_label))
  longest_label <- max(nchar(results$estimate_ci), na.rm = TRUE)
  label_reserve <- 1.35 + 0.25 * max(0, panel_count - 2L) +
    0.015 * max(0, longest_label - 20L)

  panel_limits <- lapply(split(results, results$contrast_label), function(panel) {
    bounds <- c(0, panel$ci_lower, panel$ci_upper)
    span <- diff(range(bounds, na.rm = TRUE))
    if (!is.finite(span) || span <= 0) span <- max(1, abs(bounds), na.rm = TRUE)
    data.frame(
      contrast_label = as.character(panel$contrast_label[1L]),
      label_x = max(panel$ci_upper, na.rm = TRUE) + 0.08 * span,
      panel_limit = max(panel$ci_upper, na.rm = TRUE) + label_reserve * span,
      stringsAsFactors = FALSE
    )
  })
  panel_limits <- do.call(rbind, panel_limits)
  panel_match <- match(as.character(results$contrast_label), panel_limits$contrast_label)
  results$label_x <- panel_limits$label_x[panel_match]
  results$panel_limit <- panel_limits$panel_limit[panel_match]

  p <- ggplot2::ggplot(
    results, ggplot2::aes(x = estimate, y = method, colour = estimator_class)
  ) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey45", linetype = "dashed", linewidth = 0.45) +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = ci_lower, xmax = ci_upper),
      orientation = "y", width = 0, linewidth = 0.65
    ) +
    ggplot2::geom_point(size = 2.0, shape = 19) +
    ggplot2::geom_blank(
      ggplot2::aes(x = panel_limit, y = method), inherit.aes = FALSE
    ) +
    ggplot2::geom_text(
      ggplot2::aes(x = label_x, y = method, label = estimate_ci),
      inherit.aes = FALSE, hjust = 0, size = 2.35, colour = "black"
    ) +
    ggplot2::facet_wrap(~contrast_label, nrow = 1, scales = "free_x") +
    ggplot2::scale_colour_manual(values = c("BC-GPSM" = okabe_ito[["blue"]],
                                            "Comparator" = okabe_ito[["vermillion"]])) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.03, 0.01))) +
    ggplot2::labs(x = x_label, y = NULL, colour = NULL) +
    theme_manuscript() +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_line(colour = "grey92", linewidth = 0.25),
      legend.position = "bottom"
    )
  save_publication_plot(p, stem, width = width, height = height)
  invisible(p)
}

write_latex_table <- function(x, path, caption, label, digits = 3L) {
  escape <- function(z) {
    z <- gsub("\\\\", "\\\\textbackslash{}", z)
    z <- gsub("([%&_#$])", "\\\\\\1", z, perl = TRUE)
    z
  }
  fmt <- function(z) if (is.numeric(z)) formatC(z, digits = digits, format = "f") else escape(as.character(z))
  body <- vapply(seq_len(nrow(x)), function(i) {
    paste(vapply(x, function(col) fmt(col[i]), character(1)), collapse = " & ")
  }, character(1))
  lines <- c(
    "\\begin{table}[t]", "\\centering", "\\small",
    paste0("\\begin{tabular}{", paste0(rep("l", ncol(x)), collapse = ""), "}"),
    "\\toprule", paste(escape(names(x)), collapse = " & "), "\\\\", "\\midrule",
    paste0(body, " \\\\"), "\\bottomrule", "\\end{tabular}",
    paste0("\\caption{", escape(caption), "}"), paste0("\\label{", label, "}"),
    "\\end{table}"
  )
  writeLines(lines, path)
  invisible(path)
}
