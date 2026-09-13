# Derive review displays from one completed installed-package run.
# No numerical fits or historical-output fallbacks occur in this script.
stage_c_presentation <- function(output_root, mode = c("short", "full")) {
  mode <- match.arg(mode)
  output_root <- normalizePath(output_root, mustWork = TRUE)
  # The function is sourced by analysis/code.R from a portable bundle layout.
  candidates <- c(getOption("bcgpsm.analysis_dir", ""),
                  file.path(getwd(), "Package_Manuscript", "analysis"), getwd())
  ok <- file.exists(file.path(candidates, "stage_c_validation_presentation.R"))
  if (!any(ok)) stop("Cannot locate the presentation sources; set bcgpsm.analysis_dir.")
  analysis <- normalizePath(candidates[which(ok)[1L]])
  .libPaths(c(file.path(output_root, "_library"), .libPaths()))
  stopifnot(requireNamespace("BC.GPSM", quietly = TRUE), getRversion() == "4.4.2")
  stopifnot(normalizePath(find.package("BC.GPSM")) ==
              normalizePath(file.path(output_root, "_library", "BC.GPSM")))
  presentation <- file.path(output_root, "presentation")
  dir.create(presentation, recursive = TRUE, showWarnings = FALSE)
  for (folder in c("figures", "tables")) dir.create(file.path(presentation, folder), showWarnings = FALSE)
  source_paths <- file.path(analysis, c("stage_c_presentation.R", "stage_c_validation_presentation.R",
                                      "stage_c_application_presentation.R",
                                      "stage_c_legacy_validation_presentation.R",
                                      "stage_c_application_claims.R"))
  source_before <- tools::md5sum(source_paths)
  if (mode == "full") {
    validation_environment <- new.env(parent = .GlobalEnv)
    sys.source(source_paths[2L], envir = validation_environment)
    validation_environment$stage_c_validation_presentation(file.path(output_root, "higher_arm"), presentation)
    application_environment <- new.env(parent = .GlobalEnv)
    sys.source(source_paths[3L], envir = application_environment)
    application_environment$stage_c_application_presentation(file.path(output_root, "applications"), presentation)
    auxiliary <- file.path(output_root, "auxiliary")
    legacy_environment <- new.env(parent = .GlobalEnv)
    sys.source(source_paths[4L], envir = legacy_environment)
    legacy_claims <- legacy_environment$stage_c_legacy_validation_presentation(
      file.path(output_root, "main_simulation", "tables"), file.path(auxiliary, "tables"),
      file.path(presentation, "tables"), provenance = "fresh-installed")
    if (!all(legacy_claims$agrees_with_manuscript))
      stop("Fresh main/K-M results require manuscript updates; inspect legacy_validation_claim_checks.csv.")
    application_claim_environment <- new.env(parent = .GlobalEnv)
    sys.source(source_paths[5L], envir = application_claim_environment)
    application_claim_environment$stage_c_application_claims(
      output_root, normalizePath(file.path(analysis, "..", "GPSM_Package")), mode = "full")
    figure <- file.path(auxiliary, "figures", "simulated_example_estimates.pdf")
    stopifnot(file.exists(figure))
    file.copy(figure, file.path(presentation, "figures", basename(figure)), overwrite = TRUE)
    scaling_path <- file.path(auxiliary, "tables", "scaling_benchmark_summary.csv")
    scaling <- read.csv(scaling_path)
    stopifnot(nrow(scaling) == 10L, all(scaling$repetitions == 3L))
    changed <- c("None", "Sample size", "", "Treatment arms", "", "Donors per target arm", "", "Cross-fitting folds", "", "Nuisance learners")
    setting <- c("Baseline", "$n=500$", "$n=2000$", "$K=4$", "$K=5$", "$M=2$", "$M=4$", "2", "10", "GAM + GAM")
    rows <- vapply(seq_len(nrow(scaling)), function(i) sprintf("%s & %s & %.3f & %.1f \\\\",
      changed[i], setting[i], scaling$median_seconds[i], scaling$median_peak_r_heap_mb[i]), character(1))
    writeLines(c("% Generated from the fresh installed-package scaling run.",
      "\\begin{table}[htbp]", "\\centering\\footnotesize", "\\begin{tabular}{llrr}",
      "\\toprule", "Changed input & Setting & Seconds & Peak MB \\\\", "\\midrule", rows,
      "\\bottomrule", "\\end{tabular}",
      "\\caption{\\label{tab:scaling-benchmark}Controlled single-process scaling check on the documented system. Entries are medians over three datasets; peak memory is the R heap high-water mark. All unlisted inputs equal the baseline.}",
      "\\end{table}"), file.path(presentation, "tables", "scaling_benchmark_table.tex"))
    file.copy(scaling_path, file.path(presentation, "tables", basename(scaling_path)), overwrite = TRUE)
    writeLines(c("mode=full", "inputs=fresh installed-package outputs only",
                 "manuscript_values=full validation and application specifications"),
               file.path(presentation, "PRESENTATION_SCOPE.txt"))
  } else {
    # Short checks have two simulation replications: avoid full-study coverage captions.
    balance <- lapply(c("actg175", "project_star"), function(dataset) {
      record <- readRDS(file.path(output_root, "applications", dataset, "fits", "logit_lm.rds"))
      diagnostic <- BC.GPSM::matching_diagnostics(record$fit)
      data <- diagnostic$balance_max
      data$dataset <- dataset
      write.csv(diagnostic$reuse_summary, file.path(presentation, "tables", paste0(dataset, "_short_reuse.csv")), row.names = FALSE)
      data
    })
    balance <- do.call(rbind, balance)
    plot <- ggplot2::ggplot(balance, ggplot2::aes(x = abs_smd, y = covariate, colour = sample)) +
      ggplot2::geom_point(size = 1.8) + ggplot2::facet_wrap(~dataset, scales = "free_y") +
      ggplot2::scale_colour_manual(values = c(Before = "#777777", After = "#0072B2")) +
      ggplot2::labs(x = "Maximum absolute standardized mean difference", y = NULL,
                    title = "Short replication: fitted-design check",
                    caption = "Two folds and 49 draws; separate seeds. These are execution-check results.") +
      ggplot2::theme_bw(base_size = 10) + ggplot2::theme(legend.position = "bottom")
    ggplot2::ggsave(file.path(presentation, "figures", "short_design_check.png"), plot,
                    width = 9, height = 6, dpi = 150, bg = "white")
    write.csv(balance, file.path(presentation, "tables", "short_balance.csv"), row.names = FALSE)
    writeLines(c("mode=short", "purpose=execution and workflow check",
                 "Each simulation scenario has two replications, 49 draws, and two folds.",
                 "No full-study coverage claim or full-study manuscript table is generated."),
               file.path(presentation, "PRESENTATION_SCOPE.txt"))
  }
  stopifnot(identical(source_before, tools::md5sum(source_paths)))
  write.csv(data.frame(source = basename(source_paths), md5 = unname(source_before)),
            file.path(presentation, "presentation_source_manifest.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(presentation, "presentation_sessionInfo.txt"))
  invisible(presentation)
}

if (sys.nframe() == 0L) {
  script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))
  options(bcgpsm.analysis_dir = dirname(script))
  args <- commandArgs(TRUE)
  arg <- function(key, default = NULL) {
    hit <- args[startsWith(args, paste0(key, "="))]
    if (length(hit)) sub(paste0(key, "="), "", tail(hit, 1L), fixed = TRUE) else default
  }
  if (is.null(arg("output_root"))) stop("Supply output_root explicitly.")
  stage_c_presentation(arg("output_root"), arg("mode", "short"))
}
