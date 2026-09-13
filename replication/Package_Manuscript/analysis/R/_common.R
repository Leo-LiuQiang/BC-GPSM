script_path <- function() {
  hit <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (!length(hit)) stop("Run this file with Rscript.")
  normalizePath(sub("^--file=", "", hit[[1L]]), mustWork = TRUE)
}

analysis_dir <- function() {
  normalizePath(file.path(dirname(script_path()), ".."), mustWork = TRUE)
}

repo_dir <- function() {
  normalizePath(file.path(analysis_dir(), "..", ".."), mustWork = TRUE)
}

arg_value <- function(name, default = NULL) {
  args <- commandArgs(trailingOnly = TRUE)
  prefix <- paste0(name, "=")
  hit <- args[startsWith(args, prefix)]
  if (!length(hit)) return(default)
  sub(prefix, "", hit[[length(hit)]], fixed = TRUE)
}

arg_character <- function(name, default) {
  value <- arg_value(name, paste(default, collapse = ","))
  trimws(strsplit(value, ",", fixed = TRUE)[[1L]])
}

arg_integer <- function(name, default) {
  value <- suppressWarnings(as.integer(arg_value(name, default)))
  if (length(value) != 1L || is.na(value)) stop("Invalid integer argument: ", name)
  value
}

arg_numeric <- function(name, default) {
  value <- suppressWarnings(as.numeric(arg_value(name, default)))
  if (length(value) != 1L || is.na(value)) stop("Invalid numeric argument: ", name)
  value
}

arg_logical <- function(name, default = FALSE) {
  value <- tolower(arg_value(name, if (default) "true" else "false"))
  if (!value %in% c("true", "false", "1", "0", "yes", "no")) {
    stop("Invalid logical argument: ", name)
  }
  value %in% c("true", "1", "yes")
}

ensure_dirs <- function() {
  if (identical(arg_value("package_mode", "source"), "installed")) {
    root <- stage_c_analysis_output()
    dirs <- file.path(root, c("figures", "tables", "logs", "validation"))
    invisible(vapply(dirs, dir.create, logical(1), recursive = TRUE, showWarnings = FALSE))
    return(invisible(dirs))
  }
  dirs <- c(
    file.path(analysis_dir(), "data", "raw"),
    file.path(analysis_dir(), "output"),
    file.path(analysis_dir(), "output", "figures"),
    file.path(analysis_dir(), "output", "tables"),
    file.path(analysis_dir(), "output", "logs"),
    file.path(analysis_dir(), "output", "validation"),
    file.path(analysis_dir(), "output", "final", "figures"),
    file.path(analysis_dir(), "output", "final", "tables"),
    file.path(analysis_dir(), "output", "final", "logs"),
    file.path(analysis_dir(), "output", "final", "validation"),
    file.path(analysis_dir(), "tmp", "pdfs")
  )
  invisible(vapply(dirs, dir.create, logical(1), recursive = TRUE, showWarnings = FALSE))
}

load_local_drgpsm <- function() {
  if (identical(arg_value("package_mode", "source"), "installed")) {
    source(file.path(analysis_dir(), "R", "stage_c_support.R"))
    context <- sc_context()
    suppressPackageStartupMessages(library("BC.GPSM", lib.loc = context$library, character.only = TRUE))
    options(drgpsm.local.path = file.path(context$library, "BC.GPSM"),
            drgpsm.local.version = context$pin$version,
            drgpsm.local.source_id = context$pin$source_fingerprint,
            drgpsm.analysis.source_id = context$manifest$signature,
            drgpsm.local.git_commit = NA_character_, drgpsm.local.git_dirty = NA,
            drgpsm.package.loading = "installed namespace")
    message("Loaded tested installed BC.GPSM from ", context$library)
    return(invisible(file.path(context$library, "BC.GPSM")))
  }
  candidates <- file.path(repo_dir(), c("BC-GPSM", "DR.GPSM"))
  package_dir <- candidates[dir.exists(candidates)][1L]
  if (is.na(package_dir)) {
    stop("Neither BC-GPSM nor DR.GPSM source directory was found under ", repo_dir())
  }
  r_files <- sort(list.files(file.path(package_dir, "R"), pattern = "[.]R$", full.names = TRUE))
  if (!length(r_files)) stop("No DR.GPSM R source files found at ", package_dir)

  for (file in r_files) sys.source(file, envir = .GlobalEnv)

  # Recreate the two namespace imports used unqualified by gps_histogram().
  # A normal package load supplies these from NAMESPACE; direct source loading
  # is used here so optional backends do not have to be installed.
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    assign("aes", ggplot2::aes, envir = .GlobalEnv)
  }
  if (requireNamespace("rlang", quietly = TRUE)) {
    assign(".data", rlang::.data, envir = .GlobalEnv)
  }

  desc <- read.dcf(file.path(package_dir, "DESCRIPTION"))
  source_id <- fingerprint_files(
    c(file.path(package_dir, "DESCRIPTION"), r_files), package_dir
  )
  analysis_files <- c(
    file.path(analysis_dir(), "code.R"),
    list.files(file.path(analysis_dir(), "R"), pattern = "[.]R$", full.names = TRUE)
  )
  analysis_id <- fingerprint_files(analysis_files, analysis_dir())
  git <- git_identity(package_dir)
  options(
    drgpsm.local.path = package_dir,
    drgpsm.local.version = unname(desc[1L, "Version"]),
    drgpsm.local.source_id = source_id,
    drgpsm.analysis.source_id = analysis_id,
    drgpsm.local.git_commit = git$commit,
    drgpsm.local.git_dirty = git$dirty
  )
  message(
    "Loaded local ", unname(desc[1L, "Package"]), " ", getOption("drgpsm.local.version"),
    " source (fingerprint ", source_id, "; analysis ", analysis_id, ")"
  )
  invisible(package_dir)
}

result_table <- function(fit) {
  data.frame(
    contrast = names(fit$estimate),
    estimate = as.numeric(fit$estimate),
    ci_lower = as.numeric(fit$ci_lower),
    ci_upper = as.numeric(fit$ci_upper),
    row.names = NULL,
    check.names = FALSE
  )
}

write_provenance <- function(stem, elapsed_seconds = NA_real_, extra = list(), final = TRUE) {
  ensure_dirs()
  log_dir <- if (identical(arg_value("package_mode", "source"), "installed")) final_output("logs") else
    file.path(analysis_dir(), "output", if (isTRUE(final)) "final" else NULL, "logs")
  lines <- c(
    paste0("analysis=", stem),
    paste0("completed_at=", format(Sys.time(), tz = "UTC", usetz = TRUE)),
    paste0("drgpsm_version=", getOption("drgpsm.local.version", NA_character_)),
    paste0("drgpsm_source_fingerprint=", getOption("drgpsm.local.source_id", NA_character_)),
    paste0("analysis_source_fingerprint=", getOption("drgpsm.analysis.source_id", NA_character_)),
    paste0("drgpsm_git_commit=", getOption("drgpsm.local.git_commit", NA_character_)),
    paste0("drgpsm_git_dirty=", getOption("drgpsm.local.git_dirty", NA)),
    paste0("elapsed_seconds=", format(elapsed_seconds, digits = 12)),
    if (length(extra)) paste0(names(extra), "=", unlist(extra, use.names = FALSE)) else character()
  )
  writeLines(lines, file.path(log_dir, paste0(stem, "_run.txt")))
  writeLines(capture.output(sessionInfo()), file.path(log_dir, paste0(stem, "_sessionInfo.txt")))
  invisible(lines)
}

final_output <- function(...) {
  if (identical(arg_value("package_mode", "source"), "installed")) return(file.path(stage_c_analysis_output(), ...))
  file.path(analysis_dir(), "output", "final", ...)
}

stage_c_analysis_output <- function() {
  source(file.path(analysis_dir(), "R", "stage_c_support.R"))
  path <- arg_value("analysis_output_root")
  if (is.null(path)) stop("Installed auxiliary scripts require analysis_output_root=... explicitly.")
  sc_output_root(path, analysis_dir())
}

fingerprint_files <- function(paths, root) {
  root <- normalizePath(root, mustWork = TRUE)
  paths <- sort(normalizePath(paths, mustWork = TRUE))
  prefix <- paste0(root, .Platform$file.sep)
  if (any(!startsWith(paths, prefix))) {
    stop("Every fingerprinted file must be below ", root)
  }
  relative_paths <- substring(paths, nchar(prefix) + 1L)
  hashes <- tools::md5sum(paths)
  fingerprint_file <- tempfile(fileext = ".txt")
  on.exit(unlink(fingerprint_file), add = TRUE)
  writeLines(paste(relative_paths, unname(hashes), sep = "="), fingerprint_file)
  unname(tools::md5sum(fingerprint_file))
}

runtime_signature <- function(packages = character()) {
  packages <- sort(unique(packages))
  versions <- vapply(packages, function(package) {
    if (!requireNamespace(package, quietly = TRUE)) return(NA_character_)
    as.character(utils::packageVersion(package))
  }, character(1))
  list(
    r_version = paste(R.version$major, R.version$minor, sep = "."),
    platform = R.version$platform,
    packages = versions
  )
}

git_identity <- function(path) {
  run_git <- function(arguments) {
    tryCatch(
      suppressWarnings(system2(
        "git", c("-C", shQuote(path), arguments), stdout = TRUE, stderr = TRUE
      )),
      error = function(e) character()
    )
  }
  commit_output <- run_git(c("rev-parse", "HEAD"))
  status <- run_git(c("status", "--porcelain"))
  commit <- if (length(commit_output) == 1L &&
                grepl("^[0-9a-f]{40}$", commit_output)) {
    commit_output
  } else {
    NA_character_
  }
  list(
    commit = commit,
    dirty = if (is.na(commit)) NA else length(status) > 0L
  )
}
