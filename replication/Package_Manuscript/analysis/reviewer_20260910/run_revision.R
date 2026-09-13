# Standalone reviewer revision entry point. Does not download dependencies.
# mode=reviewer: full-size primary applications and worked example plus 40
# paired diagnostic datasets. mode=short: two datasets/cell, execution only.
# mode=full: all 750 new diagnostic datasets; legacy studies are regenerated
# unless a separately verified legacy_root is explicitly supplied.
options(width=110,useFancyQuotes=FALSE)
arg <- function(name,default=NULL) {
  x<-commandArgs(TRUE);x<-x[startsWith(x,paste0(name,"="))]
  if(length(x))substring(tail(x,1L),nchar(name)+2L) else default
}
if(!identical(as.character(getRversion()),"4.4.2"))stop("Use true R 4.4.2; see the replication README.")
script<-normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L]),winslash="/")
scripts<-dirname(script);analysis<-dirname(scripts);project<-normalizePath(file.path(analysis,"..",".."),winslash="/")
source(file.path(scripts,"revision_integrity.R"))
review<-file.path(project,"Package_Manuscript","output","review","reviewer_revision_20260910")
mode<-match.arg(arg("mode","reviewer"),c("reviewer","short","full"))
out<-arg("output_root",file.path(analysis,"output","reviewer_20260910",mode))
out<-rr_resolve_output_path(out)
dir.create(out,recursive=TRUE,showWarnings=FALSE);out<-normalizePath(out,winslash="/")
protected<-normalizePath(file.path(analysis,"output",c("final","simulation","stage_B_20260908","stage_C_20260908")),winslash="/",mustWork=FALSE)
related<-function(p)identical(out,p)||startsWith(out,paste0(p,"/"))||startsWith(p,paste0(out,"/"))
if(any(vapply(protected,related,logical(1))))stop("Choose a new output root outside historical evidence.")
sha<-function(p)digest::digest(file=p,algo="sha256",serialize=FALSE)
hashes<-function(paths,root) {
 paths<-sort(unique(normalizePath(paths,winslash="/",mustWork=TRUE)))
 data.frame(path=substring(paths,nchar(normalizePath(root,winslash="/"))+2L),sha256=vapply(paths,sha,character(1)),row.names=NULL)
}
lock_path<-file.path(analysis,"R","stage_c_dependencies.csv")
lock<-read.csv(lock_path,stringsAsFactors=FALSE)
actual<-vapply(lock$package,function(p)as.character(packageVersion(p)),character(1))
if(!identical(unname(actual),as.character(package_version(lock$version))))stop("Dependencies differ from the supplied lock.")
comparator_identity<-rr_multilevel_matching_identity()
pin<-jsonlite::read_json(file.path(review,"CANDIDATE_PIN.json"),simplifyVector=TRUE)
archive<-file.path(project,pin$archive)
stopifnot(file.exists(archive),sha(archive)==pin$sha256)
historical_applications<-arg("application_inputs",file.path(analysis,"output","stage_C_20260908","full","applications"))
historical_applications<-normalizePath(historical_applications,mustWork=TRUE)
legacy_archive<-file.path(project,"Package_Manuscript","output","review","stage_B_20260908","BC.GPSM_0.1.0.9000.tar.gz")
legacy_sha<-"6ef16295211bed7713c79430bea1140b8079770f69af093cf11839c9d48e459b"
stopifnot(sha(legacy_archive)==legacy_sha)
input_paths<-c(file.path(analysis,"data","raw",c("actg175.rds","project_star.rds","data_sources.csv")),
 unlist(lapply(c("actg175","project_star"),function(d)file.path(historical_applications,d,
  c("frames.rds",file.path("fits",paste0(c("logit","gam","gbm"),"_lm.rds")))))),
 file.path(historical_applications,"actg175","benchmark_results.csv"))
source_paths<-c(script,file.path(scripts,c("revision_integrity.R","reviewer_worker.R","statistical_diagnostics.R","STATISTICAL_PROTOCOL.md","STATISTICAL_PROTOCOL_CANDIDATE.md")),
                file.path(analysis,"R",c("stage_c_frames.R","stage_c_install.R","stage_c_verify.R","stage_c_dependencies.csv")))
source_paths<-c(source_paths,list.files(scripts,pattern="^(application_|run_application_).*\\.R$",full.names=TRUE))
identity<-list(legacy_archive_sha256=legacy_sha,mode=mode,R=as.character(getRversion()),platform=R.version$platform,pin=pin,
    inputs=hashes(input_paths,project),sources=hashes(source_paths,project),dependencies=lock,comparator_dependency=comparator_identity,
    settings=list(folds=5L,application_nboot=4000L,bootstrap_seed=20260910L,
                  diagnostic_nboot=999L,diagnostic_reps=switch(mode,full=150L,reviewer=20L,short=2L)))
signature<-digest::digest(identity,algo="sha256")
manifest_path<-file.path(out,"manifest.rds")
if(file.exists(manifest_path)) {
 if(!identical(readRDS(manifest_path)$signature,signature))stop("Source/input/settings changed; use a fresh output root.")
} else {
 if(length(list.files(out,all.files=TRUE,no..=TRUE)))stop("New output root must be empty.")
 saveRDS(c(identity,list(signature=signature)),manifest_path)
}
rr_verify_first_execution(out,signature)
for(n in c("logs","_library"))dir.create(file.path(out,n),showWarnings=FALSE)
write.csv(identity$inputs,file.path(out,"input_manifest.csv"),row.names=FALSE)
write.csv(identity$sources,file.path(out,"source_manifest.csv"),row.names=FALSE)
write.csv(lock,file.path(out,"dependency_manifest.csv"),row.names=FALSE)
binary<-file.path(R.home("bin"),"exec","R")
if(!file.exists(binary))binary<-file.path(R.home("bin"),"R")
child<-function(file,args,log) {
 status<-system2(binary,c("--no-echo","--no-restore",shQuote(paste0("--file=",file)),"--args",shQuote(args)),
   env=paste0("R_HOME=",shQuote(R.home())),stdout=log,stderr=log)
 if(status!=0L)stop("Child failed; inspect ",log)
}
began<-proc.time()[["elapsed"]]
invocation_started_utc<-format(Sys.time(),tz="UTC",usetz=TRUE)
library_path<-file.path(out,"_library")
installed_record<-file.path(out,"installation.rds")
if(!file.exists(installed_record)) {
 if(dir.exists(file.path(library_path,"BC.GPSM")))stop("Unrecorded installation; use fresh output root.")
 child(file.path(analysis,"R","stage_c_install.R"),
       c(paste0("library=",library_path),paste0("tarball=",archive)),file.path(out,"logs","installation.txt"))
 pkg<-file.path(library_path,"BC.GPSM")
 built<-readRDS(file.path(pkg,"Meta","package.rds"))$Built
 stopifnot(as.character(built$R)=="4.4.2")
 files<-list.files(pkg,recursive=TRUE,full.names=TRUE)
 saveRDS(list(pin=pin,files=hashes(files,library_path)),installed_record)
}
installed<-readRDS(installed_record)
stopifnot(identical(installed$pin,pin),identical(installed$files,
 hashes(file.path(library_path,installed$files$path),library_path)))

# A full fresh run regenerates the unchanged historical evidence using its
# own pinned package and source. Supplying legacy_root requests verified
# read-only reuse; this is always labeled separately from fresh computation.
if(mode=="full") {
 legacy<-arg("legacy_root")
 if(is.null(legacy)) {
   legacy<-file.path(out,"legacy_full")
   child(file.path(analysis,"code.R"),c("mode=full",paste0("workers=",arg("workers","4")),
         paste0("output_root=",legacy),"presentation=false"),file.path(out,"logs","legacy_full.txt"))
   legacy_policy<-"Fresh historical full regeneration, including all 2400 K/M fits."
 } else {
   legacy<-normalizePath(legacy,mustWork=TRUE)
   verified_legacy<-rr_verify_historical_full(legacy,analysis)
   saveRDS(verified_legacy,file.path(out,"legacy_verification.rds"))
   legacy_policy<-"Explicit read-only reuse under the declared public numeric-only evidence manifest and count checks; omitted private metadata is not verified or distributed; no legacy refits in this invocation."
 }
 writeLines(c(legacy_policy,paste0("legacy_root=",legacy)),file.path(out,"LEGACY_POLICY.txt"))
}
# The fixed-design audit deliberately uses the frozen historical nuisance fits
# and their producing implementation. Install that implementation separately.
legacy_library<-file.path(out,"_legacy_library")
legacy_installation<-file.path(out,"legacy_installation.rds")
if(!file.exists(legacy_installation)) {
 dir.create(legacy_library,showWarnings=FALSE)
 if(dir.exists(file.path(legacy_library,"BC.GPSM")))stop("Unrecorded legacy installation; use fresh output root.")
 child(file.path(analysis,"R","stage_c_install.R"),
   c(paste0("library=",legacy_library),paste0("tarball=",legacy_archive)),file.path(out,"logs","legacy_installation.txt"))
 pkg<-file.path(legacy_library,"BC.GPSM")
 stopifnot(as.character(readRDS(file.path(pkg,"Meta","package.rds"))$Built$R)=="4.4.2")
 saveRDS(list(sha256=legacy_sha,files=hashes(list.files(pkg,recursive=TRUE,full.names=TRUE),legacy_library)),legacy_installation)
}
old_installed<-readRDS(legacy_installation)
stopifnot(old_installed$sha256==legacy_sha,identical(old_installed$files,
 hashes(file.path(legacy_library,old_installed$files$path),legacy_library)))
child(file.path(scripts,"run_application_suite.R"),c(paste0("mode=",if(mode=="full")"full" else "reviewer"),
 paste0("input=",if(mode=="full")file.path(legacy,"applications") else historical_applications),
 paste0("output=",file.path(out,"application_audit")),paste0("library=",legacy_library),
 paste0("raw=",file.path(analysis,"data","raw","actg175.rds"))),file.path(out,"logs","application_audit.txt"))
config<-list(analysis=analysis,scripts=scripts,library=library_path,output=file.path(out,"fresh"),
             package_version=pin$version,mode=mode)
saveRDS(config,file.path(out,"worker_config.rds"))
worker_complete<-file.path(config$output,"WORKER_COMPLETE.rds")
prior_outputs<-file.path(out,"output_manifest.csv")
if(file.exists(worker_complete)) {
 if(!file.exists(prior_outputs))stop("Unverified existing worker output; choose a fresh output root.")
 m<-read.csv(prior_outputs,stringsAsFactors=FALSE)
 stopifnot(identical(unname(vapply(file.path(out,m$path),sha,character(1))),m$sha256))
 computation<-"Verified completed worker outputs reused"
} else {
 child(file.path(scripts,"reviewer_worker.R"),paste0("config=",file.path(out,"worker_config.rds")),file.path(out,"logs","worker.txt"))
 computation<-"Fresh candidate-package application/example/diagnostic execution"
}
complete<-readRDS(worker_complete);stopifnot(isTRUE(complete$complete),complete$mode==mode)
stopifnot(identical(identity$sources,hashes(source_paths,project)),identical(identity$inputs,hashes(input_paths,project)),
          identical(comparator_identity,rr_multilevel_matching_identity()))
files<-unlist(lapply(file.path(out,c("fresh","application_audit")),list.files,recursive=TRUE,full.names=TRUE))
write.csv(hashes(files,out),prior_outputs,row.names=FALSE)
finish<-list(complete=TRUE,mode=mode,signature=signature,policy=computation,
             worker_elapsed_seconds=complete$elapsed_seconds,
             invocation_started_utc=invocation_started_utc,
             invocation_elapsed_seconds=proc.time()[["elapsed"]]-began,
             completed_utc=format(Sys.time(),tz="UTC",usetz=TRUE))
rr_record_first_execution(out,c(finish,list(legacy_policy=if(mode=="full")legacy_policy else "No full historical study requested",
  sources=identity$sources,inputs=identity$inputs,comparator_dependency=comparator_identity)))
saveRDS(finish,file.path(out,"completion.rds"))
writeLines(capture.output(finish),file.path(out,"completion.txt"));print(finish)
