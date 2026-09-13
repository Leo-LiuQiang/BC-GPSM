# Read-only verification functions; source this file before rendering results.
stage_c_verify_files <- function(record, base) {
  paths <- file.path(base, record$path)
  if (any(!file.exists(paths))) stop("Missing manifested artifact: ", paste(record$path[!file.exists(paths)], collapse = ", "))
  hashes <- vapply(paths, function(p) digest::digest(file = p, algo = "sha256", serialize = FALSE), character(1))
  if (!identical(unname(hashes), record$sha256) || any(unname(file.info(paths)$size) != record$bytes)) {
    stop("Stale or modified manifested artifacts under ", base)
  }
  invisible(TRUE)
}

stage_c_verify_component <- function(output_root, name, project_root) {
  directory <- file.path(output_root, name)
  completion <- file.path(directory, "stage_c_completion.rds")
  if (!file.exists(completion)) return(FALSE)
  record <- readRDS(completion)
  manifest <- readRDS(file.path(directory, "stage_c_manifest.rds"))
  if (!isTRUE(record$complete) || !identical(record$signature, manifest$signature)) stop("Invalid component completion: ", name)
  stage_c_verify_files(manifest$sources, project_root)
  if (nrow(manifest$inputs)) stage_c_verify_files(manifest$inputs, project_root)
  stage_c_verify_files(utils::read.csv(file.path(directory, "stage_c_output_manifest.csv"), stringsAsFactors = FALSE), directory)
  if (any(!file.exists(file.path(directory, record$required)))) stop("Required component outputs are missing: ", name)
  TRUE
}

stage_c_verify <- function(output_root, require_presentation = TRUE, check_output_manifest = TRUE) {
  output_root <- normalizePath(output_root, mustWork = TRUE)
  manifest <- readRDS(file.path(output_root, "manifest.rds"))
  analysis <- getOption("stage_c.analysis_dir")
  if (is.null(analysis)) stop("Set options(stage_c.analysis_dir=...) or use analysis/code.R.")
  project <- normalizePath(file.path(analysis, "..", ".."))
  stage_c_verify_files(manifest$inputs, analysis)
  components <- c("main_simulation", "higher_arm", "applications/actg175", "applications/project_star",
                  "auxiliary/example", "auxiliary/km", "auxiliary/design", "auxiliary/scaling")
  completed <- vapply(components, function(name) stage_c_verify_component(output_root, name, project), logical(1))
  if (!all(completed)) stop("Incomplete numerical components: ", paste(components[!completed], collapse = ", "))
  main <- utils::read.csv(file.path(output_root, "main_simulation", "tables", "performance_by_contrast.csv"))
  higher <- utils::read.csv(file.path(output_root, "higher_arm", "performance_by_contrast.csv"))
  stopifnot(nrow(main) == 22L * 3L * 3L, all(main$n_attempted == manifest$main_reps), all(main$n_failed == 0L),
            nrow(higher) == 2L * (4L * 6L + 6L * 10L), all(higher$n_attempted == manifest$higher_reps), all(higher$n_failed == 0L))
  for (dataset in c("actg175", "project_star")) {
    files <- list.files(file.path(output_root, "applications", dataset, "fits"), pattern = "[.]rds$", full.names = TRUE)
    stopifnot(length(files) == manifest$application_fits / 2L,
              all(vapply(files, function(path) isTRUE(readRDS(path)$success), logical(1))))
    paired <- utils::read.csv(file.path(output_root, "applications", dataset, "paired_design_checks.csv"))
    stopifnot(all(paired$shared_folds), all(paired$shared_probabilities), all(paired$shared_matches))
  }
  if (require_presentation && !file.exists(file.path(output_root, "presentation", "presentation_source_manifest.csv"))) {
    stop("Presentation manifest is missing; the numerical run alone is not the complete replication.")
  }
  if (check_output_manifest) {
    path <- file.path(output_root, "output_manifest.csv")
    if (!file.exists(path)) stop("The final output manifest is missing.")
    stage_c_verify_files(utils::read.csv(path, stringsAsFactors = FALSE), output_root)
  }
  if (require_presentation) {
    stage_c_verify_files(utils::read.csv(file.path(output_root, "source_manifest.csv"), stringsAsFactors = FALSE), project)
  }
  invisible(list(mode = manifest$mode, main_checkpoints = 22L * manifest$main_reps,
                 higher_checkpoints = 10L * manifest$higher_reps, application_fits = manifest$application_fits))
}
