# Public-only verification. Private session and manuscript metadata are omitted.
public_sha <- function(path) digest::digest(file=path,algo="sha256",serialize=FALSE)
public_verify_files <- function(records, root) {
  stopifnot(all(c("path","sha256","bytes") %in% names(records)), !anyDuplicated(records$path))
  bad_path <- grepl("^/|^[A-Za-z]:|(^|/)\\.\\.(/|$)", records$path)
  if(any(bad_path)) stop("Unsafe manifest path")
  paths <- file.path(root,records$path)
  if(any(!file.exists(paths))) stop("Run python3 replication/prepare.py first; missing public inputs.")
  actual <- unname(vapply(paths,public_sha,character(1)))
  if(!identical(actual,records$sha256) || any(file.info(paths)$size != records$bytes))
    stop("Public source/evidence hash mismatch; preserve the changed files and restore a clean distribution.")
  invisible(TRUE)
}
public_verify_evidence <- function(root) {
  pin <- jsonlite::read_json(file.path(root,"asset.json"),simplifyVector=TRUE)
  m <- file.path(root,"PUBLIC_EVIDENCE_MANIFEST.csv")
  if(!file.exists(m) || !identical(public_sha(m),pin$manifest_sha256))
    stop("Public evidence manifest absent or changed; run prepare.py.")
  records <- read.csv(m,stringsAsFactors=FALSE)
  public_verify_files(records,root)
  invisible(records)
}
public_verify_code <- function(root) {
  records <- read.csv(file.path(root,"CODE_MANIFEST.csv"),stringsAsFactors=FALSE)
  public_verify_files(records,root)
}
public_verify_legacy <- function(historical, analysis) {
  root <- normalizePath(file.path(analysis,"..",".."),mustWork=TRUE)
  bundled <- file.path(root,"Package_Manuscript","analysis","output","stage_C_20260908","full")
  if(identical(normalizePath(historical),normalizePath(bundled))) {
    m <- public_verify_evidence(root)
    prefix <- "Package_Manuscript/analysis/output/stage_C_20260908/full/"
    n <- function(pattern)sum(grepl(paste0("^",prefix,pattern),m$path))
    counts <- c(main=n("main_simulation/replications/.+[.]rds$"),
                higher=n("higher_arm/replications/.+[.]rds$"),
                applications=n("applications/[^/]+/fits/.+[.]rds$"),
                km=n("auxiliary/km/validation/.+[.]rds$"))
    stopifnot(identical(unname(counts),c(22000L,5000L,38L,400L)))
    main <- read.csv(file.path(historical,"main_simulation/tables/performance_by_contrast.csv"))
    higher <- read.csv(file.path(historical,"higher_arm/performance_by_contrast.csv"))
    km <- read.csv(file.path(historical,"auxiliary/km/tables/km_robustness_results.csv"))
    stopifnot(nrow(main)==198L,all(main$n_attempted==1000L),all(main$n_failed==0L),
      nrow(higher)==168L,all(higher$n_attempted==500L),all(higher$n_failed==0L),
      nrow(km)==19200L,all(km$status=="ok"),
      nrow(unique(km[c("k","overlap","replication","method","match_ratio")]))==2400L)
    return(invisible(list(mode="full",main_checkpoints=22000L,higher_checkpoints=5000L,
      application_fits=38L,km_fits=2400L,
      verification="Public numeric-only allowlist, exact original file hashes and counts; private all-files metadata is not included or claimed verified by this distribution.")))
  }
  verification <- new.env(parent=globalenv())
  sys.source(file.path(analysis,"R","stage_c_verify.R"),envir=verification)
  prior <- options(stage_c.analysis_dir=analysis);on.exit(options(prior),add=TRUE)
  result <- verification$stage_c_verify(historical,require_presentation=FALSE,check_output_manifest=TRUE)
  stopifnot(result$mode=="full",result$main_checkpoints==22000L,result$higher_checkpoints==5000L,result$application_fits==38L)
  km <- read.csv(file.path(historical,"auxiliary/km/tables/km_robustness_results.csv"))
  stopifnot(nrow(km)==19200L,all(km$status=="ok"))
  result$km_fits <- 2400L
  invisible(result)
}
