# Shared installed-package and provenance contract for Stage C replication.
sc_arg <- function(name, default = NULL) {
  values <- commandArgs(TRUE)
  hit <- values[startsWith(values, paste0(name, "="))]
  if (length(hit)) substring(tail(hit, 1L), nchar(name) + 2L) else default
}

sc_analysis_dir <- function() {
  option <- getOption("stage_c.analysis_dir")
  if (!is.null(option)) return(option)
  file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
  directory <- dirname(normalizePath(file, mustWork = TRUE))
  if (basename(directory) == "R") directory <- dirname(directory)
  directory
}

sc_hash <- function(object) digest::digest(object, algo = "sha256", serialize = TRUE)
sc_file_hash <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)

sc_atomic_rds <- function(object, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(".stage-c-", tmpdir = dirname(path))
  on.exit(unlink(temporary), add = TRUE)
  saveRDS(object, temporary, version = 2)
  if (!file.rename(temporary, path)) stop("Cannot finalize ", path)
  invisible(path)
}

sc_files <- function(paths, root) {
  paths <- sort(unique(normalizePath(paths, mustWork = TRUE)))
  prefix <- paste0(normalizePath(root, mustWork = TRUE), "/")
  stopifnot(all(startsWith(paths, prefix)))
  data.frame(path = substring(paths, nchar(prefix) + 1L),
             sha256 = vapply(paths, sc_file_hash, character(1)),
             bytes = unname(file.info(paths)$size), row.names = NULL)
}

sc_output_root <- function(path, analysis) {
  if (!grepl("^(/|[A-Za-z]:[/\\\\])", path)) path <- file.path(getwd(), path)
  # Resolve the existing ancestor first so symlinks cannot bypass protection.
  suffix <- character(); ancestor <- path
  while (!dir.exists(ancestor)) {
    suffix <- c(basename(ancestor), suffix)
    parent <- dirname(ancestor)
    if (identical(parent, ancestor)) stop("Cannot resolve output root.")
    ancestor <- parent
  }
  path <- do.call(file.path, c(list(normalizePath(ancestor)), as.list(suffix)))
  path <- normalizePath(path, mustWork = FALSE)
  protected <- file.path(analysis, "output", c("final", "stage_B_20260908", "simulation"))
  related <- function(p) identical(path, p) || startsWith(path, paste0(p, "/")) || startsWith(p, paste0(path, "/"))
  if (any(vapply(protected, related, logical(1)))) stop("Output root overlaps protected evidence: ", path)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  normalizePath(path, mustWork = TRUE)
}

sc_context <- function(mode = sc_arg("mode", "short"), output_root = sc_arg("output_root")) {
  if (!identical(as.character(getRversion()), "4.4.2")) stop("Stage C requires true R 4.4.2.")
  mode <- match.arg(mode, c("short", "full"))
  analysis <- sc_analysis_dir()
  project <- normalizePath(file.path(analysis, "..", ".."))
  if (is.null(output_root)) output_root <- file.path(analysis, "output", "stage_C_20260908", mode)
  root <- sc_output_root(output_root, analysis)
  lock_path <- file.path(analysis, "R", "stage_c_dependencies.csv")
  lock <- utils::read.csv(lock_path, stringsAsFactors = FALSE)
  actual <- vapply(lock$package, function(p) {
    if (!requireNamespace(p, quietly = TRUE)) stop("Missing locked dependency: ", p)
    as.character(utils::packageVersion(p))
  }, character(1))
  locked_versions <- as.character(package_version(lock$version))
  if (!identical(unname(actual), locked_versions)) {
    bad <- lock$package[actual != locked_versions]
    stop("Dependency version mismatch: ", paste(bad, collapse = ", "), ". See stage_c_dependencies.csv.")
  }
  dependencies <- transform(lock, library_path = vapply(lock$package, find.package, character(1)))
  pin <- list(name = "BC.GPSM", version = "0.1.0.9000",
              source_fingerprint = "23a3f06516cb531d810123e63006b162",
              tarball_sha256 = "6ef16295211bed7713c79430bea1140b8079770f69af093cf11839c9d48e459b")
  tarball <- file.path(project, "Package_Manuscript", "output", "review", "stage_B_20260908", "BC.GPSM_0.1.0.9000.tar.gz")
  if (!file.exists(tarball) || !identical(sc_file_hash(tarball), pin$tarball_sha256)) stop("Missing or altered tested package tarball: ", tarball)
  input_paths <- file.path(analysis, "data", "raw", c("actg175.rds", "project_star.rds", "data_sources.csv"))
  if (any(!file.exists(input_paths))) stop("Pinned raw inputs are missing; restore the distributed data/raw files.")
  inputs <- sc_files(input_paths, analysis)
  settings <- list(mode = mode, R = as.character(getRversion()), platform = R.version$platform,
                   pin = pin, dependencies = lock, inputs = inputs,
                   main_reps = if (mode == "full") 1000L else 2L,
                   higher_reps = if (mode == "full") 500L else 2L,
                   nboot = if (mode == "full") 999L else 49L,
                   folds = if (mode == "full") 5L else 2L,
                   application_nboot = if (mode == "full") 4000L else 49L,
                   application_fits = if (mode == "full") 38L else 4L)
  signature <- sc_hash(settings)
  manifest_path <- file.path(root, "manifest.rds")
  if (file.exists(manifest_path)) {
    manifest <- readRDS(manifest_path)
    if (!identical(manifest$signature, signature)) stop("Stale run root: package, mode, inputs, runtime or dependencies differ. Use a new output_root.")
  } else {
    if (length(list.files(root, all.files = TRUE, no.. = TRUE))) stop("New output_root must be empty.")
    manifest <- c(settings, list(signature = signature, created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)))
    sc_atomic_rds(manifest, manifest_path)
    utils::write.csv(inputs, file.path(root, "input_manifest.csv"), row.names = FALSE)
    utils::write.csv(dependencies, file.path(root, "dependency_manifest.csv"), row.names = FALSE)
  }
  for (directory in c("logs", "_library", "_package", "tables", "figures")) dir.create(file.path(root, directory), showWarnings = FALSE)
  library_path <- file.path(root, "_library")
  install_record <- file.path(root, "_package", "installation.rds")
  if (!file.exists(install_record)) {
    if (dir.exists(file.path(library_path, pin$name))) stop("Unrecorded package installation; use a clean output_root.")
    copied_tarball <- file.path(root, "_package", basename(tarball))
    if (!file.exists(copied_tarball)) stopifnot(file.copy(tarball, copied_tarball))
    stopifnot(identical(sc_file_hash(copied_tarball), pin$tarball_sha256))
    message("Installing tested package into ", library_path)
    installer <- file.path(analysis, "R", "stage_c_install.R")
    binary <- file.path(R.home("bin"), "exec", "R")
    if (!file.exists(binary)) binary <- file.path(R.home("bin"), "R")
    status <- system2(binary, c("--no-echo", "--no-restore", shQuote(paste0("--file=", installer)), "--args",
                               shQuote(paste0("library=", library_path)), shQuote(paste0("tarball=", copied_tarball))),
                      env = paste0("R_HOME=", shQuote(R.home())),
                      stdout = file.path(root, "logs", "installation.txt"), stderr = file.path(root, "logs", "installation.txt"))
    if (status != 0L) stop("Pinned installation failed; see logs/installation.txt.")
    package_path <- file.path(library_path, pin$name)
    if (!file.exists(file.path(package_path, "DESCRIPTION"))) stop("Pinned installation failed.")
    built <- readRDS(file.path(package_path, "Meta", "package.rds"))$Built
    if (!identical(as.character(built$R), "4.4.2")) stop("Installed package was built under a different R.")
    installed_files <- sc_files(list.files(package_path, recursive = TRUE, full.names = TRUE), root)
    sc_atomic_rds(list(pin = pin, files = installed_files, R = as.character(getRversion())), install_record)
  }
  installed <- readRDS(install_record)
  if (!identical(installed$pin, pin) || !identical(installed$files,
      sc_files(file.path(root, installed$files$path), root))) stop("Installed package files changed.")
  .libPaths(c(library_path, .libPaths()))
  if ("BC.GPSM" %in% loadedNamespaces() &&
      !identical(normalizePath(getNamespaceInfo("BC.GPSM", "path")), normalizePath(file.path(library_path, "BC.GPSM")))) {
    stop("Another BC.GPSM namespace is already loaded; start a clean R process.")
  }
  loadNamespace("BC.GPSM", lib.loc = library_path)
  stopifnot(identical(as.character(utils::packageVersion("BC.GPSM")), pin$version),
            identical(environment(BC.GPSM::dr_gpsm), asNamespace("BC.GPSM")))
  options(stage_c.output_root = root, stage_c.analysis_dir = analysis,
          stage_c.library = library_path, stage_c.pin = pin)
  writeLines(capture.output(sessionInfo()), file.path(root, "logs", "sessionInfo.txt"))
  list(root = root, analysis = analysis, project = project, mode = mode, manifest = manifest,
       library = library_path, package = asNamespace("BC.GPSM"), pin = pin)
}

sc_component <- function(ctx, name, settings, source_paths, input_paths = character()) {
  directory <- file.path(ctx$root, name)
  sources <- sc_files(c(file.path(ctx$analysis, "R", c("stage_c_support.R", "stage_c_install.R", "stage_c_dependencies.csv")), source_paths), ctx$project)
  inputs <- if (length(input_paths)) sc_files(input_paths, ctx$project) else data.frame()
  specification <- list(run_signature = ctx$manifest$signature, settings = settings, sources = sources, inputs = inputs)
  signature <- sc_hash(specification)
  path <- file.path(directory, "stage_c_manifest.rds")
  if (file.exists(path)) {
    old <- readRDS(path)
    if (!identical(old$signature, signature)) stop("Stale component ", name, ": source/settings/input mismatch. Use a new root.")
  } else {
    if (dir.exists(directory) && length(list.files(directory, all.files = TRUE, no.. = TRUE))) stop("Unrecorded component directory: ", directory)
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    sc_atomic_rds(c(specification, list(signature = signature)), path)
    utils::write.csv(sources, file.path(directory, "source_manifest.csv"), row.names = FALSE)
  }
  list(directory = directory, signature = signature, sources = sources, inputs = inputs)
}

sc_finish_component <- function(ctx, component, expected, started) {
  missing <- expected[!file.exists(file.path(component$directory, expected))]
  if (length(missing)) stop("Missing required output: ", paste(missing, collapse = ", "))
  if (!identical(component$sources, sc_files(file.path(ctx$project, component$sources$path), ctx$project))) stop("Numerical source changed during component run.")
  if (nrow(component$inputs) && !identical(component$inputs, sc_files(file.path(ctx$project, component$inputs$path), ctx$project))) stop("Component inputs changed during run.")
  files <- list.files(component$directory, recursive = TRUE, full.names = TRUE)
  files <- files[!basename(files) %in% c("stage_c_output_manifest.csv", "stage_c_completion.rds")]
  hashes <- sc_files(files, component$directory)
  utils::write.csv(hashes, file.path(component$directory, "stage_c_output_manifest.csv"), row.names = FALSE)
  sc_atomic_rds(list(signature = component$signature, mode = ctx$mode, complete = TRUE,
                    required = expected, elapsed_seconds = proc.time()[["elapsed"]] - started,
                    completed_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)),
                file.path(component$directory, "stage_c_completion.rds"))
  message("Stage C component complete: ", component$directory)
}
