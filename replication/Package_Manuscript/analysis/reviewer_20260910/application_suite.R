# Portable reviewer/full application suite; launch in a fresh R process.
rr_application_suite <- function(input_root, output_root, library_dir, scripts,
                                 mode = c("reviewer", "full"), raw_path = NULL) {
  mode <- match.arg(mode); input_root <- normalizePath(input_root); scripts <- normalizePath(scripts)
  library_dir <- normalizePath(library_dir)
  .libPaths(c(library_dir, .libPaths()))
  if ("BC.GPSM" %in% loadedNamespaces() && normalizePath(find.package("BC.GPSM")) != normalizePath(file.path(library_dir, "BC.GPSM")))
    stop("Another BC.GPSM namespace is loaded. Run the application suite in its own R process with the explicit legacy library.")
  suppressPackageStartupMessages(library(BC.GPSM))
  if(as.character(packageVersion("BC.GPSM")) != "0.1.0.9000")
    stop("The fixed historical-design suite requires pinned BC.GPSM0.1.0.9000; current API comparisons belong to a separate process.")
  source(file.path(scripts, "revision_integrity.R"))
  comparator_identity <- rr_multilevel_matching_identity()
  source_names <- c("revision_integrity.R", "application_diagnostics.R", "application_edge_cases.R", "application_comparator.R",
                    "application_benchmarks.R", "application_presentation.R", "application_suite.R", "run_application_suite.R", "run_application_operations.R")
  source_paths <- file.path(scripts, source_names)
  for (s in source_paths[!basename(source_paths) %in% c("application_suite.R", "run_application_suite.R", "run_application_operations.R")]) source(s)
  input_paths <- unlist(lapply(c("actg175", "project_star"), function(ds)
    file.path(input_root, ds, c("frames.rds", paste0("fits/", c("logit", "gam", "gbm"), "_lm.rds")))))
  if(mode == "full") input_paths <- c(input_paths, file.path(input_root, "actg175", "benchmark_results.csv"))
  input_keys <- substring(input_paths, nchar(input_root) + 2L)
  if(!is.null(raw_path)) {input_paths <- c(input_paths, normalizePath(raw_path)); input_keys <- c(input_keys, "raw/actg175.rds")}
  installed_paths <- list.files(file.path(library_dir, "BC.GPSM"), recursive = TRUE, full.names = TRUE)
  installed_paths <- installed_paths[!file.info(installed_paths)$isdir]
  config <- list(mode = mode, package_version = as.character(packageVersion("BC.GPSM")),
    comparator_dependency = comparator_identity,
    source_sha256 = setNames(vapply(source_paths, rr_sha, character(1)), basename(source_paths)),
    input_sha256 = setNames(vapply(input_paths, rr_sha, character(1)), input_keys),
    installed_sha256 = setNames(vapply(installed_paths, rr_sha, character(1)), substring(installed_paths, nchar(library_dir) + 2L)),
    raw_coding_check = !is.null(raw_path), permutations = 100L)
  checkpoint <- file.path(output_root, "SUITE_COMPLETE.rds")
  if(file.exists(checkpoint)) {
    old <- readRDS(checkpoint)
    stopifnot(identical(config, old$config))
    paths <- file.path(output_root, old$outputs$file)
    stopifnot(all(file.exists(paths)), identical(unname(vapply(paths, rr_sha, character(1))), old$outputs$sha256))
    message("Verified application suite checkpoint; no fits or displays rerun.")
    return(invisible(output_root))
  }
  if(dir.exists(output_root) && length(list.files(output_root, all.files = TRUE, no.. = TRUE)))
    stop("Application suite output is nonempty without a complete checkpoint. Choose a fresh directory; partial outputs are preserved.")
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  started <- rr_elapsed(); saveRDS(config, file.path(output_root, "SETTINGS.rds"))
  source_dir <- file.path(output_root, "source"); dir.create(source_dir)
  stopifnot(all(file.copy(source_paths, source_dir)))
  rr_source_manifest(c(source_paths, input_paths), file.path(output_root, "source_input_manifest.csv"))
  fixed <- file.path(output_root, "fixed_design"); edge <- file.path(output_root, "edge_cases")
  rr_application_diagnostics(input_root, fixed, 100L)
  rr_application_edge_cases(edge, 100L)
  if(!is.null(raw_path)) rr_raw_coding_check(raw_path, file.path(input_root, "actg175", "frames.rds"), edge)
  rr_application_presentation(fixed, file.path(output_root, "presentation"), input_root)
  if(mode == "full") {
    rr_application_comparator(input_root, file.path(output_root, "comparator"))
    rr_application_benchmarks(file.path(output_root, "benchmarks"), library_dir = library_dir,
      runner_path = file.path(scripts, "run_application_operations.R"))
  }
  stopifnot(identical(comparator_identity, rr_multilevel_matching_identity()))
  writeLines(capture.output(sessionInfo()), file.path(output_root, "SESSION.txt"))
  writeLines(paste0("elapsed_seconds=", rr_elapsed() - started), file.path(output_root, "RUNTIME.txt"))
  paths <- list.files(output_root, recursive = TRUE, full.names = TRUE); paths <- paths[!file.info(paths)$isdir]
  outputs <- data.frame(file = substring(paths, nchar(output_root) + 2L), sha256 = unname(vapply(paths, rr_sha, character(1))))
  saveRDS(list(config = config, outputs = outputs), checkpoint)
  invisible(output_root)
}
