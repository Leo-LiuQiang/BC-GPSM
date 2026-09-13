script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(normalizePath(script)), "stage_c_support.R"))
ctx <- sc_context()
phase <- match.arg(sc_arg("phase", "example"), c("example", "km", "design", "scaling"))
started <- proc.time()[["elapsed"]]
settings <- list(phase = phase, mode = ctx$mode, reps = if (ctx$mode == "full") 100L else 2L,
                 km_n = 750L, km_nboot = if (ctx$mode == "full") 199L else 49L,
                 km_folds = if (ctx$mode == "full") 5L else 2L,
                 workers = 1L, scaling_repetitions = if (ctx$mode == "full") 3L else 1L)
input_paths <- character()
if (phase == "design") {
  input_paths <- c(file.path(ctx$root, "main_simulation", "tables", "performance_by_contrast.csv"),
                   file.path(ctx$root, "auxiliary", "km", "tables", c("km_robustness_results.csv", "km_robustness_summary.csv")),
                   file.path(ctx$analysis, "data", "raw", "actg175.rds"))
}
sources <- c(normalizePath(script), file.path(ctx$analysis, "R", c("_common.R", "_publication.R", "stage_c_frames.R",
           switch(phase, example = "01_simulated_example.R", km = "08_priority1_revisions.R",
                  design = "08_priority1_revisions.R", scaling = "07_scaling_benchmark.R"))))
component <- sc_component(ctx, file.path("auxiliary", phase), settings, sources, input_paths)
directory <- component$directory
for (name in c("tables", "figures", "logs", "validation")) dir.create(file.path(directory, name), showWarnings = FALSE)
if (phase == "design") {
  file.copy(input_paths[1L], file.path(directory, "tables", "full_validation_performance_by_contrast.csv"), overwrite = TRUE)
  stopifnot(all(file.copy(input_paths[2:3], file.path(directory, "tables"), overwrite = TRUE)))
  source(file.path(ctx$analysis, "R", "stage_c_frames.R"))
  frame <- stage_c_application_frame("actg175", ctx$analysis)
  sc_atomic_rds(frame, file.path(directory, "tables", "actg175_analysis.rds"))
}
if (phase == "scaling" && ctx$mode == "full") {
  required_components <- c("main_simulation", "higher_arm", "applications/actg175", "applications/project_star", "auxiliary/km", "auxiliary/design")
  if (any(!file.exists(file.path(ctx$root, required_components, "stage_c_completion.rds")))) {
    stop("Full scaling is scheduled last, after all other heavy components complete.")
  }
}
child <- switch(phase, example = "01_simulated_example.R", km = "08_priority1_revisions.R",
                design = "08_priority1_revisions.R", scaling = "07_scaling_benchmark.R")
arguments <- c(paste0("mode=", ctx$mode), paste0("output_root=", ctx$root),
               paste0("analysis_output_root=", directory), "package_mode=installed")
if (phase == "example") arguments <- c(arguments, "seed=20260721", paste0("nboot=", if (ctx$mode == "full") 4000L else 49L),
                                        paste0("folds=", if (ctx$mode == "full") 5L else 2L))
if (phase %in% c("km", "design")) arguments <- c(arguments, paste0("phase=", phase), paste0("reps=", settings$reps),
                "n=750", paste0("nboot=", settings$km_nboot), paste0("folds=", settings$km_folds), "workers=1")
if (phase == "scaling") arguments <- c(arguments, paste0("repetitions=", settings$scaling_repetitions),
                                        paste0("nboot=", if (ctx$mode == "full") 199L else 49L))
binary <- file.path(R.home("bin"), "exec", "R")
if (!file.exists(binary)) binary <- file.path(R.home("bin"), "R")
status <- system2(binary, c("--no-echo", "--no-restore", shQuote(paste0("--file=", file.path(ctx$analysis, "R", child))),
                            "--args", shQuote(arguments)), env = paste0("R_HOME=", shQuote(R.home())),
                  stdout = file.path(directory, "logs", "console.txt"), stderr = file.path(directory, "logs", "console.txt"))
if (status != 0L) stop("Auxiliary ", phase, " failed; see ", file.path(directory, "logs", "console.txt"))
expected <- switch(phase,
  example = c("tables/simulated_example.csv", "tables/simulated_example.rds", "figures/simulated_example_estimates.pdf"),
  km = c("tables/km_robustness_results.csv", "tables/km_robustness_summary.csv"),
  design = c("tables/actg175_design_sensitivity.csv", "tables/actg175_design_sensitivity_effects.csv",
             "tables/actg175_design_sensitivity_balance.csv", "tables/full_validation_primary_n1500_coverage_range.csv"),
  scaling = c("tables/scaling_benchmark_runs.csv", "tables/scaling_benchmark_summary.csv"))
if (phase == "km") {
  rows <- utils::read.csv(file.path(directory, "tables", "km_robustness_results.csv"))
  stopifnot(nrow(rows) == settings$reps * 2L * (6L + 10L) * 2L * 3L, all(rows$status == "ok"),
            !anyDuplicated(rows[c("k", "overlap", "replication", "method", "match_ratio", "contrast")]))
}
# Stable public artifact names consumed by the manuscript presentation layer.
public <- file.path(ctx$root, "auxiliary")
for (name in c("tables", "figures", "logs")) dir.create(file.path(public, name), showWarnings = FALSE)
for (path in expected) stopifnot(file.copy(file.path(directory, path), file.path(public, path), overwrite = TRUE))
sc_finish_component(ctx, component, expected, started)
