# Run the unchanged higher-arm worker in an isolated, byte-identical project.
# Optional historical comparison data stay outside its numerical execution.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
script <- normalizePath(script, mustWork = TRUE)
source(file.path(dirname(script), "stage_c_support.R"))
stage_c_higher_worker <- function() {
  ctx <- sc_context()
  directory <- file.path(ctx$root, "higher_arm")
  if (file.exists(file.path(directory, "stage_c_completion.rds"))) stop("Higher-arm component is already complete; use the main driver to verify/reuse it.")
  source_paths <- c(file.path(ctx$analysis, "R", c("stage_c_support.R", "stage_c_install.R",
                     "stage_c_dependencies.csv", "stage_c_simulations.R")),
                    file.path(ctx$analysis, "simulation", c("stage_b_framework.R", "stage_b_scenarios.csv",
                     "stage_b_20260908/VALIDATION_PROTOCOL.md")))
  required <- c(source_paths, file.path(ctx$analysis, "data", "raw", c("actg175.rds", "project_star.rds", "data_sources.csv")),
                file.path(ctx$project, "Package_Manuscript", "output", "review", "stage_B_20260908", "BC.GPSM_0.1.0.9000.tar.gz"))
  original <- sc_files(required, ctx$project)
  snapshot <- tempfile("bcgpsm-higher-project-")
  dir.create(snapshot)
  on.exit(unlink(snapshot, recursive = TRUE), add = TRUE)
  for (path in original$path) {
    target <- file.path(snapshot, path)
    dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
    stopifnot(file.copy(file.path(ctx$project, path), target))
  }
  copied <- sc_files(file.path(snapshot, original$path), snapshot)
  stopifnot(identical(original, copied))
  snapshot_analysis <- file.path(snapshot, "Package_Manuscript", "analysis")
  stopifnot(!dir.exists(file.path(snapshot_analysis, "output")))
  snapshot_inputs <- sc_files(file.path(snapshot_analysis, ctx$manifest$inputs$path), snapshot_analysis)
  stopifnot(identical(snapshot_inputs, ctx$manifest$inputs))
  run_settings <- ctx$manifest[setdiff(names(ctx$manifest), c("signature", "created_utc"))]
  run_settings$inputs <- snapshot_inputs
  stopifnot(identical(sc_hash(run_settings), ctx$manifest$signature))
  scenarios <- utils::read.csv(file.path(snapshot_analysis, "simulation", "stage_b_scenarios.csv"), stringsAsFactors = FALSE)
  if (ctx$mode == "short") scenarios$scenario_seed <- scenarios$scenario_seed + 50000000L
  sources <- sc_files(source_paths, ctx$project)
  specification <- list(run_signature = ctx$manifest$signature,
    settings = list(scenarios = scenarios, reps = ctx$manifest$higher_reps,
                    nboot = ctx$manifest$nboot, folds = ctx$manifest$folds), sources = sources, inputs = data.frame())
  expected_signature <- sc_hash(specification)
  prior <- file.path(directory, "stage_c_manifest.rds")
  if (file.exists(prior)) stopifnot(identical(readRDS(prior)$signature, expected_signature))
  record_root <- file.path(ctx$root, "_worker", "higher_arm")
  dir.create(record_root, recursive = TRUE, showWarnings = FALSE)
  record <- tempfile("attempt_", tmpdir = record_root)
  dir.create(record)
  utils::write.csv(copied, file.path(record, "snapshot_manifest.csv"), row.names = FALSE)
  stopifnot(file.copy(script, file.path(record, "helper_source.R")))
  writeLines(c("policy=byte-identical required numerical sources, protocols, raw inputs, and tested tarball",
               "excluded=optional historical comparison outputs; no numerical input excluded",
               "purpose=avoid the frozen worker's named-method order() conflict in optional comparison",
               "run_signature_verified_before_execution=TRUE", "component_signature_verified_before_execution=TRUE",
               paste0("existing_checkpoints=", length(list.files(file.path(directory, "replications"), "[.]rds$", recursive = TRUE))),
               paste0("expected_component_signature=", expected_signature),
               paste0("started_utc=", format(Sys.time(), tz = "UTC", usetz = TRUE))), file.path(record, "policy.txt"))
  binary <- file.path(R.home("bin"), "exec", "R")
  if (!file.exists(binary)) binary <- file.path(R.home("bin"), "R")
  arguments <- c(paste0("mode=", ctx$mode), "study=higher_arm", "workers=1", paste0("output_root=", ctx$root))
  message("Running isolated higher-arm worker; progress log: ", file.path(record, "worker.log"))
  started <- proc.time()[["elapsed"]]
  status <- system2(binary, c("--no-echo", "--no-restore",
    shQuote(paste0("--file=", file.path(snapshot_analysis, "R", "stage_c_simulations.R"))), "--args", shQuote(arguments)),
    env = paste0("R_HOME=", shQuote(R.home())), stdout = file.path(record, "worker.log"), stderr = file.path(record, "worker.log"))
  sc_atomic_rds(list(status = status, elapsed_seconds = proc.time()[["elapsed"]] - started,
                    completed_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)), file.path(record, "invocation.rds"))
  if (status != 0L) stop("Isolated higher-arm worker failed; inspect ", file.path(record, "worker.log"))
  stopifnot(identical(readRDS(prior)$signature, expected_signature),
            identical(sc_files(required, ctx$project), original))
  # A separate optional comparison never affects fitting or component completion.
  historical <- file.path(ctx$analysis, "output", "stage_B_20260908", "validation", "full", "replication_results.csv")
  fresh_path <- file.path(directory, "replication_results.csv")
  if (ctx$mode == "full" && file.exists(historical)) {
    old <- utils::read.csv(historical); fresh <- utils::read.csv(fresh_path)
    keys <- c("scenario_id", "replication", "method", "contrast")
    order_rows <- function(x) x[do.call(order, unname(x[keys])), ]
    old <- order_rows(old); fresh <- order_rows(fresh)
    stopifnot(identical(unname(as.matrix(old[keys])), unname(as.matrix(fresh[keys]))))
    fields <- c("truth", "sample_truth", "estimate", "ci_lower", "ci_upper", "covered", "status")
    comparison <- data.frame(quantity = fields, exactly_identical = vapply(fields, function(field) identical(old[[field]], fresh[[field]]), logical(1)))
    utils::write.csv(comparison, file.path(record_root, "historical_comparison.csv"), row.names = FALSE)
    utils::write.csv(sc_files(c(historical, fresh_path), ctx$project), file.path(record_root, "historical_comparison_inputs.csv"), row.names = FALSE)
  }
  message("Isolated higher-arm worker completed; original numerical source and checkpoint identities preserved.")
}
stage_c_higher_worker()
