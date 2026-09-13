# Public presentation subset: explicit CSV inputs; no fitting or interval creation.
a<-commandArgs(TRUE);arg<-function(k,d){x<-a[startsWith(a,paste0(k,"="))];if(length(x))substring(tail(x,1),nchar(k)+2)else d}
f<-normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L]));root<-dirname(f)
stopifnot(as.character(getRversion())=="4.4.2")
source(file.path(root,"public_integrity.R"));public_verify_code(root);public_verify_evidence(root)
analysis<-file.path(root,"Package_Manuscript/analysis")
resolve<-function(p)if(grepl("^/",p))p else file.path(root,p)
input<-arg("input_root","bundled");historical<-file.path(analysis,"output/stage_C_20260908/full")
if(input=="bundled")current<-file.path(analysis,"output/reviewer_20260910/full_verified") else {
 current<-normalizePath(resolve(input),mustWork=TRUE)
 if(dir.exists(file.path(current,"legacy_full")))historical<-file.path(current,"legacy_full")
 complete<-readRDS(file.path(current,"completion.rds"));manifest<-readRDS(file.path(current,"manifest.rds"))
 stopifnot(isTRUE(complete$complete),complete$mode=="full",identical(complete$signature,manifest$signature))
 for(spec in list(c("output_manifest.csv",current),c("source_manifest.csv",root),c("input_manifest.csv",root))) {
   m<-read.csv(file.path(current,spec[1]),stringsAsFactors=FALSE);paths<-file.path(spec[2],m$path)
   stopifnot(all(file.exists(paths)),identical(unname(vapply(paths,public_sha,character(1))),m$sha256))
 }
 source(file.path(analysis,"reviewer_20260910/revision_integrity.R"))
 rr_verify_first_execution(current,complete$signature)
}
public_verify_legacy(historical,analysis)
out<-resolve(arg("output_root","runs/presentation"))
if(dir.exists(out)&&length(list.files(out,all.files=TRUE,no..=TRUE)))stop("Choose a new presentation output_root")
dir.create(out,recursive=TRUE)
for(n in c("stage_c_validation_presentation.R","stage_c_legacy_validation_presentation.R"))source(file.path(analysis,n))
source(file.path(analysis,"reviewer_20260910/statistical_presentation.R"))
source(file.path(analysis,"reviewer_20260910/statistical_supplement.R"))
source(file.path(analysis,"reviewer_20260910/statistical_diagnostics.R"))
inputs<-c(file.path(historical,"higher_arm",c("replication_results.csv","scenario_summary.csv","performance_by_contrast.csv","replication_diagnostics.csv")),
 file.path(historical,"main_simulation/tables/performance_by_contrast.csv"),
 file.path(historical,"auxiliary/km/tables",c("km_robustness_results.csv","km_robustness_summary.csv")),
 file.path(current,"fresh",c("primary_applications.csv","worked_example.csv")),
 list.files(file.path(current,"fresh/statistical"),pattern="[.]csv$|^manifest[.]rds$",full.names=TRUE))
stopifnot(all(file.exists(inputs)))
before<-vapply(inputs,public_sha,character(1))
stage_c_validation_presentation(file.path(historical,"higher_arm"),file.path(out,"historical_higher_arm"))
stage_c_legacy_validation_presentation(file.path(historical,"main_simulation/tables"),file.path(historical,"auxiliary/km/tables"),file.path(out,"historical_main_km"),"fresh-installed")
reviewer_existing_coverage_figure(file.path(historical,"higher_arm/replication_results.csv"),file.path(out,"historical_coverage_mcse"))
reviewer_diagnostic_presentation(file.path(current,"fresh/statistical"),file.path(out,"current_diagnostics"))
reviewer_statistical_supplement(file.path(current,"fresh/statistical"),file.path(out,"current_diagnostics"))
stopifnot(all(file.copy(file.path(current,"fresh",c("primary_applications.csv","worked_example.csv")),out)))
stopifnot(identical(before,vapply(inputs,public_sha,character(1))))
write.csv(data.frame(path=inputs,sha256=unname(before)),file.path(out,"presentation_inputs.csv"),row.names=FALSE)
writeLines(c(paste0("historical_input=",historical),paste0("current_input=",current),
 "Historical producing package:0.1.0.9000; current producing package:0.1.0.9001",
 "Presentation only; all supplied numbers are read from explicitly identified evidence.",
 "Legacy child label fresh-installed identifies the original producing fitted run, not fresh fitting during this presentation invocation.",
 "This subset regenerates validation displays and copies current primary numeric examples; application-display sources are supplied separately."),file.path(out,"PRESENTATION_POLICY.txt"))
cat("Public presentation subset complete:",out,"\n")
