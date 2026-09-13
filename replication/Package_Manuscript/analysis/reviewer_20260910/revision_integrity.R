# Read-only source/dependency guards and write-once execution provenance.
rr_is_absolute_path <- function(path) {
  startsWith(path, "/") | startsWith(path, "\\\\") |
    (grepl("^[[:alpha:]]:", path) & substring(path, 3L, 3L) %in% c("/", "\\"))
}

rr_resolve_output_path <- function(path, working_directory = getwd()) {
  path <- path.expand(path)
  if (length(path) != 1L || is.na(path) || !nzchar(path)) stop("Supply one nonempty output path.")
  if (rr_is_absolute_path(path)) path else file.path(working_directory, path)
}

rr_validate_multilevel_matching <- function(metadata) {
  expected_sha <- "7ec8932c8cc0b99d0321cf526d225958c8a759d0"
  if (!identical(metadata$Version, "1.0.0") || !identical(metadata$RemoteSha, expected_sha)) {
    stop("multilevelMatching must be version 1.0.0 from recorded GitHub revision ", expected_sha,
         "; version alone is insufficient. See the dependency setup instructions.")
  }
  invisible(TRUE)
}

rr_multilevel_matching_identity <- function(package_path = find.package("multilevelMatching")) {
  package_path <- normalizePath(package_path, winslash = "/", mustWork = TRUE)
  metadata <- as.list(read.dcf(file.path(package_path, "DESCRIPTION"))[1L, ])
  rr_validate_multilevel_matching(metadata)
  files <- sort(list.files(package_path, recursive = TRUE, full.names = TRUE))
  files <- files[!dir.exists(files)]
  list(package = "multilevelMatching", version = metadata$Version,
       remote_sha = metadata$RemoteSha,
       repository = paste(metadata$RemoteUsername, metadata$RemoteRepo, sep = "/"),
       files = data.frame(path = substring(files, nchar(package_path) + 2L),
         sha256 = unname(vapply(files, function(p) digest::digest(file = p, algo = "sha256", serialize = FALSE), character(1))),
         stringsAsFactors = FALSE))
}

rr_verify_first_execution <- function(output_root, signature) {
  path <- file.path(output_root, "FIRST_EXECUTION.rds")
  checksum <- file.path(output_root, "FIRST_EXECUTION.sha256")
  if (!file.exists(path) && !file.exists(checksum)) return(invisible(FALSE))
  if (!file.exists(path) || !file.exists(checksum)) stop("Incomplete first-execution provenance record.")
  if (!identical(readLines(checksum, warn = FALSE), digest::digest(file = path, algo = "sha256", serialize = FALSE)) ||
      !identical(readRDS(path)$signature, signature)) stop("First-execution provenance record changed.")
  invisible(TRUE)
}

rr_record_first_execution <- function(output_root, record) {
  if (rr_verify_first_execution(output_root, record$signature)) return(invisible(FALSE))
  path <- file.path(output_root, "FIRST_EXECUTION.rds")
  saveRDS(record, path)
  writeLines(digest::digest(file = path, algo = "sha256", serialize = FALSE),
             file.path(output_root, "FIRST_EXECUTION.sha256"))
  writeLines(capture.output(record), file.path(output_root, "FIRST_EXECUTION.txt"))
  invisible(TRUE)
}

# Public distribution: a separately declared numeric-only evidence contract.
# The removed private all-files manifests are not represented as unchanged.
rr_verify_historical_full <- function(historical, analysis) {
  public_root <- normalizePath(file.path(analysis, "..", ".."), mustWork=TRUE)
  source(file.path(public_root, "public_integrity.R"), local=environment())
  public_verify_legacy(historical, analysis)
}
