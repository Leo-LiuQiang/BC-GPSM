# Operational audit of the installed multilevelMatching implementation.
# Source application_diagnostics.R first. No analysis runs when sourced.
rr_application_comparator <- function(input_root, output_root) {
  stopifnot(getRversion() == "4.4.2")
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  frame_path <- file.path(input_root, "actg175", "frames.rds")
  frame <- readRDS(frame_path); dat <- frame$data
  W <- as.vector(dat$treatment); Y <- dat$outcome
  X <- data.matrix(dat[, frame$covariates, drop = FALSE])
  ids <- paste0("ID", seq_along(Y)); names(Y) <- names(W) <- rownames(X) <- ids
  # Compatibility with this archived package's scalar matrix-class check.
  attr(X, "class") <- "matrix"
  default_reference <- unname(sort(W)[1L])
  references <- c(protocol_explicit = "ZDV", historical_default = default_reference)
  stopifnot(all(references %in% W))
  ns <- asNamespace("multilevelMatching")
  relevant <- c("multiMatch", "prepareData", "estimateTrtModel", "matchAllTreatments", "estimateTau", "calcSigSqAI2016")
  relevant <- relevant[vapply(relevant, exists, logical(1), envir = ns, inherits = FALSE)]
  writeLines(unlist(lapply(relevant, function(n) c(paste0("# ", n), deparse(get(n, ns)), ""))),
             file.path(output_root, "installed_multilevelMatching_functions.R.txt"))
  help <- tools::Rd_db("multilevelMatching")
  h <- grep("multiMatch", names(help), value = TRUE)
  if (length(h)) writeLines(capture.output(tools::Rd2txt(help[[h[1L]]])), file.path(output_root, "multiMatch_help.txt"))
  metadata <- packageDescription("multilevelMatching")
  jsonlite::write_json(unclass(metadata), file.path(output_root, "installed_package_description.json"), auto_unbox = TRUE, pretty = TRUE)
  rows <- summaries <- settings <- list()
  legacy <- read.csv(file.path(input_root, "actg175", "benchmark_results.csv"), check.names = FALSE)
  legacy <- legacy[legacy$method == "sGPSM", ]
  for (tag in names(references)) {
    options <- list(reference_level = unname(references[tag]))
    warnings <- character()
    invisible(gc(reset = TRUE)); baseline_mb <- sum(gc()[, 2L]); started <- rr_elapsed()
    fit <- withCallingHandlers(multilevelMatching::multiMatch(Y, W, X, trimming = FALSE,
      match_on = "multinom", model_options = options, M_matches = 1L, J_var_matches = 1L),
      warning = function(w) {warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")})
    elapsed <- rr_elapsed() - started; gc_result <- gc(); peak_mb <- sum(gc_result[, match("max used", colnames(gc_result)) + 1L])
    saveRDS(fit, file.path(output_root, paste0(tag, ".rds")))
    writeLines(capture.output(str(fit, max.level = 3L, list.len = 25L)), file.path(output_root, paste0(tag, "_structure.txt")))
    writeLines(unique(warnings), file.path(output_root, paste0(tag, "_warnings.txt")))
    a <- as.data.frame(fit$results)
    out <- data.frame(run = tag, reference = unname(references[tag]), contrast = paste(a$Trt2, "vs", a$Trt1),
      estimate = a$Estimate, variance_AI2016 = a$VarianceAI2016,
      ci_lower = a$Estimate - 1.96 * sqrt(a$VarianceAI2016), ci_upper = a$Estimate + 1.96 * sqrt(a$VarianceAI2016))
    rows[[tag]] <- out
    summaries[[tag]] <- data.frame(run = tag, reference = unname(references[tag]), n = length(Y), elapsed_seconds = elapsed,
       object_bytes = as.numeric(object.size(fit)), compressed_RDS_bytes = file.info(file.path(output_root, paste0(tag, ".rds")))$size,
       baseline_R_heap_MB = baseline_mb, peak_R_heap_MB = peak_mb,
       returned_components = paste(names(fit), collapse = ";"), convergence = fit$model$convergence,
       warnings = paste(unique(warnings), collapse = " | "))
    settings[[tag]] <- list(reference = references[tag], reference_origin = if(tag == "historical_default") "explicit replay of sort(W)[1]" else "prespecified explicit ZDV",
      trimming = FALSE, match_on = "multinom", M_matches = 1L, J_var_matches = 1L,
      nnet_multinom_defaults = list(maxit = 100L, decay = 0, Hess = FALSE), covariates = frame$covariates,
      matrix_class_compatibility = "attr(X, 'class') <- 'matrix'", estimator = "scalar GPS matching; no BC outcome correction or cross-fitting")
  }
  all <- rr_bind(rows); rr_csv(all, file.path(output_root, "comparator_results.csv"))
  rr_csv(rr_bind(summaries), file.path(output_root, "comparator_operations.csv"))
  # Canonical orientation permits exact comparison even if returned arm order differs.
  comparison <- rr_bind(lapply(names(references), function(tag) {
    a <- rows[[tag]]; direct <- setNames(a$estimate, gsub(" vs ", "vs", a$contrast, fixed = TRUE))
    reverse <- vapply(strsplit(a$contrast, " vs ", fixed = TRUE), function(p) paste0(p[2L], "vs", p[1L]), character(1))
    estimates <- c(direct, setNames(-a$estimate, reverse))
    data.frame(run = tag, reference = unname(references[tag]), contrast = legacy$contrast_label,
       historical_estimate = legacy$estimate, operational_estimate = unname(estimates[gsub(" vs ", "vs", legacy$contrast_label, fixed = TRUE)]))
  }))
  comparison$delta <- comparison$operational_estimate - comparison$historical_estimate
  stopifnot(all(is.finite(comparison$delta)))
  rr_csv(comparison, file.path(output_root, "comparison_to_frozen.csv"))
  jsonlite::write_json(settings, file.path(output_root, "SETTINGS.json"), auto_unbox = TRUE, pretty = TRUE)
  rr_source_manifest(c(frame_path, file.path(input_root, "actg175", "benchmark_results.csv"),
       file.path(find.package("multilevelMatching"), "DESCRIPTION")), file.path(output_root, "input_manifest.csv"))
  writeLines(capture.output(sessionInfo()), file.path(output_root, "SESSION.txt"))
  invisible(output_root)
}
