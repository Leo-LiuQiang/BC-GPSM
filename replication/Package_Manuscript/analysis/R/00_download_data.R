source(file.path(dirname(script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "_common.R"))
ensure_dirs()

repo <- arg_value("repo", "https://cloud.r-project.org")
actg_version <- arg_value("actg_version", "1.0.5")
star_version <- arg_value("star_version", "1.2-17")
raw_dir <- file.path(analysis_dir(), "data", "raw")

download_cran_dataset <- function(package, version, dataset, output_stem) {
  root <- sub("/$", "", repo)
  urls <- c(
    paste0(root, "/src/contrib/", package, "_", version, ".tar.gz"),
    paste0(root, "/src/contrib/Archive/", package, "/", package, "_", version, ".tar.gz")
  )
  tarball <- tempfile(fileext = ".tar.gz")
  extract_dir <- tempfile(pattern = paste0(package, "_"))
  dir.create(extract_dir)
  on.exit(unlink(c(tarball, extract_dir), recursive = TRUE, force = TRUE), add = TRUE)

  source_url <- NA_character_
  failures <- character()
  for (url in urls) {
    message("Downloading ", url)
    attempt <- try(utils::download.file(url, tarball, mode = "wb", quiet = FALSE),
                   silent = TRUE)
    if (!inherits(attempt, "try-error") && identical(as.integer(attempt), 0L) &&
        file.exists(tarball) && file.size(tarball) > 0L) {
      source_url <- url
      break
    }
    failures <- c(failures, paste0(url, ": ", as.character(attempt)))
    unlink(tarball)
  }
  if (is.na(source_url)) {
    stop("Could not download pinned source for ", package, " ", version, ":\n",
         paste(failures, collapse = "\n"))
  }
  members <- utils::untar(tarball, list = TRUE)
  serialized <- members[grepl("/data/.*[.](rda|RData|rdata)$", members, ignore.case = TRUE)]
  text_data <- members[grepl(
    paste0("/data/", dataset, "[.](txt|csv|tab)$"), members, ignore.case = TRUE
  )]
  candidates <- c(serialized, text_data)
  if (!length(candidates)) stop("No usable data members found in ", package)
  utils::untar(tarball, files = candidates, exdir = extract_dir)

  env <- new.env(parent = baseenv())
  loaded <- character()
  for (candidate in serialized) {
    loaded <- c(loaded, load(file.path(extract_dir, candidate), envir = env))
    if (dataset %in% loaded) break
  }
  if (exists(dataset, envir = env, inherits = FALSE)) {
    object <- get(dataset, envir = env, inherits = FALSE)
  } else if (length(text_data) == 1L) {
    text_path <- file.path(extract_dir, text_data)
    object <- if (grepl("[.]csv$", text_path, ignore.case = TRUE)) {
      utils::read.csv(text_path, stringsAsFactors = FALSE, check.names = FALSE)
    } else {
      utils::read.table(text_path, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    }
  } else {
    stop("Dataset object ", dataset, " was not found; objects were: ",
         paste(unique(loaded), collapse = ", "))
  }
  if (!is.data.frame(object)) object <- as.data.frame(object)

  rds_path <- file.path(raw_dir, paste0(output_stem, ".rds"))
  csv_path <- file.path(raw_dir, paste0(output_stem, ".csv"))
  saveRDS(object, rds_path, version = 3)
  utils::write.csv(object, csv_path, row.names = FALSE, na = "")

  data.frame(
    output_stem = output_stem,
    package = package,
    package_version = version,
    dataset = dataset,
    source_url = source_url,
    downloaded_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
    rows = nrow(object),
    columns = ncol(object),
    rds_md5 = unname(tools::md5sum(rds_path)),
    csv_md5 = unname(tools::md5sum(csv_path)),
    stringsAsFactors = FALSE
  )
}

manifest <- do.call(rbind, list(
  download_cran_dataset("speff2trial", actg_version, "ACTG175", "actg175"),
  download_cran_dataset("AER", star_version, "STAR", "project_star")
))

utils::write.csv(manifest, file.path(raw_dir, "data_sources.csv"), row.names = FALSE)
print(manifest[, c("package", "package_version", "dataset", "rows", "columns")])
message("Data written to ", raw_dir)
