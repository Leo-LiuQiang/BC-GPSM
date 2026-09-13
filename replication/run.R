# Portable public entry point; no package development source is loaded.
args <- commandArgs(TRUE)
get_arg <- function(name,default=NULL) {
  x <- args[startsWith(args,paste0(name,"="))]
  if(length(x)>1L)stop("Duplicate argument: ",name)
  if(length(x))substring(x,nchar(name)+2L) else default
}
if(!identical(as.character(getRversion()),"4.4.2"))stop("Use R 4.4.2; see replication/README.md.")
script <- normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L]),winslash="/",mustWork=TRUE)
root <- dirname(script)
source(file.path(root,"public_integrity.R"))
public_verify_code(root)
public_verify_evidence(root)
mode <- match.arg(get_arg("mode","reviewer"),c("reviewer","short","full"))
resolve <- function(path) {
  absolute <- startsWith(path,"/") || startsWith(path,"\\\\") ||
    (grepl("^[[:alpha:]]:",path) && substring(path,3L,3L) %in% c("/","\\"))
  if(!absolute)path<-file.path(root,path)
  normalizePath(path,winslash="/",mustWork=FALSE)
}
out <- resolve(get_arg("output_root",file.path("runs",mode)))
# Fresh historical components record inputs relative to this portable project.
if(mode=="full" && is.null(get_arg("legacy_root")) && !startsWith(out,paste0(root,"/")))
  stop("Fresh full output_root must be inside the replication folder; use runs/full.")
legacy <- get_arg("legacy_root")
if(!is.null(legacy)) {
 if(mode!="full")stop("legacy_root is only used in full mode")
 legacy<-if(legacy=="bundled")file.path(root,"Package_Manuscript/analysis/output/stage_C_20260908/full") else resolve(legacy)
}
worker_args <- c(paste0("mode=",mode),paste0("output_root=",out),paste0("workers=",get_arg("workers","4")))
if(!is.null(legacy))worker_args<-c(worker_args,paste0("legacy_root=",legacy))
binary<-file.path(R.home("bin"),"exec","R");if(!file.exists(binary))binary<-file.path(R.home("bin"),"R")
worker<-file.path(root,"Package_Manuscript/analysis/reviewer_20260910/run_revision.R")
status<-system2(binary,c("--no-echo","--no-restore",shQuote(paste0("--file=",worker)),"--args",shQuote(worker_args)),env=paste0("R_HOME=",shQuote(R.home())))
if(status!=0L)stop("Replication failed; inspect logs under ",out)
public_verify_code(root);public_verify_evidence(root)
cat("Public replication complete: ",out,"\n",sep="")
