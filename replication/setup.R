# Check dependencies by default; installation requires install=true.
arg<-function(k,d=NULL){x<-commandArgs(TRUE);x<-x[startsWith(x,paste0(k,"="))];if(length(x))substring(tail(x,1),nchar(k)+2) else d}
file<-normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L]));root<-dirname(file)
if(as.character(getRversion())!="4.4.2")stop("This numerical distribution requires R 4.4.2.")
lib<-arg("library")
if(!is.null(lib)){dir.create(lib,recursive=TRUE,showWarnings=FALSE);lib<-normalizePath(lib);.libPaths(c(lib,.libPaths()))}
if(identical(arg("install","false"),"true")){
 if(is.null(lib))stop("Supply an explicit library= destination for installation")
 if(!requireNamespace("renv",quietly=TRUE))install.packages("renv",repos="https://cloud.r-project.org",lib=lib)
 renv::restore(lockfile=file.path(root,"renv.lock"),library=lib,prompt=FALSE)
}
lock<-read.csv(file.path(root,"Package_Manuscript/analysis/R/stage_c_dependencies.csv"),stringsAsFactors=FALSE)
actual<-vapply(lock$package,function(p)if(requireNamespace(p,quietly=TRUE))as.character(packageVersion(p)) else NA_character_,character(1))
expected<-as.character(package_version(lock$version));bad<-is.na(actual)|actual!=expected
if(any(bad)){print(data.frame(package=lock$package[bad],expected=expected[bad],actual=actual[bad]));stop("Dependency lock not satisfied; no numerical run started")}
source(file.path(root,"Package_Manuscript/analysis/reviewer_20260910/revision_integrity.R"))
invisible(rr_multilevel_matching_identity())
cat("R 4.4.2, all locked dependencies and comparator identity verified.\n")
