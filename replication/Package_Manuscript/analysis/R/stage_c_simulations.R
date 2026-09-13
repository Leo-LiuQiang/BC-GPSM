script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(normalizePath(script)), "stage_c_support.R"))
ctx <- sc_context()
which_study <- match.arg(sc_arg("study", "main"), c("main", "higher_arm"))
workers <- as.integer(sc_arg("workers", "4"))
if (is.na(workers) || workers < 1L || workers > 4L) stop("Use 1 through 4 workers.")
sim_dir <- file.path(ctx$analysis, "simulation")
started <- proc.time()[["elapsed"]]
env <- new.env(parent = globalenv())

if (which_study == "main") {
  sources <- c(file.path(sim_dir, "R", c("framework.R", "summarize.R")),
               file.path(sim_dir, "config", c("full_scenarios.csv", "methods.csv")),
               file.path(sim_dir, "SIMULATION_PROTOCOL.md"), normalizePath(script))
  sys.source(file.path(sim_dir, "R", "framework.R"), env)
  sys.source(file.path(sim_dir, "R", "summarize.R"), env)
  scenarios <- env$read_scenarios(file.path(sim_dir, "config", "full_scenarios.csv"))
  methods <- env$read_methods(file.path(sim_dir, "config", "methods.csv"), phase = "full")
  if (ctx$mode == "short") scenarios$scenario_seed <- scenarios$scenario_seed + 50000000L
  reps <- ctx$manifest$main_reps
  component <- sc_component(ctx, "main_simulation", list(scenarios = scenarios, methods = methods,
                            reps = reps, nboot = ctx$manifest$nboot, folds = ctx$manifest$folds), sources)
  directory <- component$directory
  manifest <- list(run_id = paste0("stage_c_", ctx$mode), phase = if (ctx$mode == "full") "full" else "pilot",
                   run_signature = component$signature, scenarios = scenarios, methods = methods,
                   reps = reps, nboot = ctx$manifest$nboot, folds = ctx$manifest$folds,
                   failure_threshold = 0, package = list(package = ctx$pin$name, version = ctx$pin$version,
                   source_fingerprint = ctx$pin$source_fingerprint, tarball_sha256 = ctx$pin$tarball_sha256,
                   loading = "installed namespace", git_dirty = NA, git_commit = NA_character_),
                   stage_c_run_signature = ctx$manifest$signature)
  if (!file.exists(file.path(directory, "manifest.rds"))) sc_atomic_rds(manifest, file.path(directory, "manifest.rds"))
  tasks <- expand.grid(scenario = seq_len(nrow(scenarios)), replication = seq_len(reps))
  run_one <- function(i) {
    task <- tasks[i, ]; scenario <- as.list(scenarios[task$scenario, , drop = FALSE])
    path <- env$checkpoint_path(directory, scenario$scenario_id, task$replication)
    if (file.exists(path)) {
      object <- readRDS(path)
    } else {
      object <- env$run_replication(scenario, task$replication, methods, ctx$manifest$nboot,
                                   ctx$manifest$folds, ctx$package, component$signature)
      sc_atomic_rds(object, path)
    }
    problem <- env$validate_replication_object(object, manifest)
    if (!is.na(problem)) stop("Invalid checkpoint ", path, ": ", problem)
    invisible(TRUE)
  }
} else {
  sources <- c(file.path(sim_dir, c("stage_b_framework.R", "stage_b_scenarios.csv")),
               file.path(sim_dir, "stage_b_20260908", "VALIDATION_PROTOCOL.md"), normalizePath(script))
  sys.source(file.path(sim_dir, "stage_b_framework.R"), env)
  scenarios <- utils::read.csv(file.path(sim_dir, "stage_b_scenarios.csv"), stringsAsFactors = FALSE)
  if (ctx$mode == "short") scenarios$scenario_seed <- scenarios$scenario_seed + 50000000L
  reps <- ctx$manifest$higher_reps
  component <- sc_component(ctx, "higher_arm", list(scenarios = scenarios, reps = reps,
                            nboot = ctx$manifest$nboot, folds = ctx$manifest$folds), sources)
  directory <- component$directory
  manifest <- list(phase = if (ctx$mode == "full") "full" else "pilot", reps = reps,
                   scenarios = scenarios, signature = component$signature,
                   nboot = ctx$manifest$nboot, folds = ctx$manifest$folds,
                   package = ctx$pin, loading = "installed namespace")
  if (!file.exists(file.path(directory, "manifest.rds"))) sc_atomic_rds(manifest, file.path(directory, "manifest.rds"))
  tasks <- expand.grid(scenario = seq_len(nrow(scenarios)), replication = seq_len(reps))
  higher_path <- function(i) file.path(directory, "replications", scenarios$scenario_id[tasks$scenario[i]],
                                      sprintf("rep_%04d.rds", tasks$replication[i]))
  validate <- function(object, i) {
    scenario <- scenarios[tasks$scenario[i], ]; rows <- object$results
    expected <- as.vector(outer(c("bcgpsm_logit_lm", "paired_aipw_point"),
                                rownames(env$stage_b_contrast(scenario$k)), paste, sep = "::"))
    keys <- paste(rows$method, rows$contrast, sep = "::")
    stopifnot(identical(object$signature, component$signature),
              identical(object$scenario_id, scenario$scenario_id),
              object$replication == tasks$replication[i], !anyDuplicated(keys), setequal(keys, expected),
              all(rows$scenario_id == scenario$scenario_id), all(rows$replication == tasks$replication[i]))
  }
  run_one <- function(i) {
    path <- higher_path(i)
    if (file.exists(path)) {
      object <- readRDS(path)
    } else {
      object <- env$stage_b_run_replication(as.list(scenarios[tasks$scenario[i], , drop = FALSE]),
        tasks$replication[i], manifest$phase, ctx$package, component$signature,
        nboot = ctx$manifest$nboot, folds = ctx$manifest$folds)
      sc_atomic_rds(object, path)
    }
    validate(object, i)
    invisible(TRUE)
  }
}

for (first in seq.int(1L, nrow(tasks), by = 100L)) {
  indices <- seq.int(first, min(nrow(tasks), first + 99L))
  if (workers > 1L && .Platform$OS.type != "windows") {
    result <- parallel::mclapply(indices, run_one, mc.cores = workers, mc.preschedule = FALSE, mc.set.seed = FALSE)
    if (any(vapply(result, inherits, logical(1), "try-error"))) stop("Replication worker failed.")
  } else invisible(lapply(indices, run_one))
  cat(sprintf("%s %s checkpoints %d/%d; %.1f seconds\n", ctx$mode, which_study, max(indices), nrow(tasks),
              proc.time()[["elapsed"]] - started)); flush.console()
}

if (which_study == "main") {
  summary <- env$summarize_run(directory, strict = TRUE, failure_threshold = 0)
  expected <- c("tables/replication_results.csv", "tables/performance_by_contrast.csv", "tables/failure_summary.csv",
                "tables/replication_diagnostics.csv", "tables/scenario_diagnostics.csv", "run_validation.txt")
  # The inherited git-clean flag is historical; Stage C verifies a tested tarball/installed namespace instead.
  writeLines(c("package_loading=installed namespace", paste0("tested_tarball_sha256=", ctx$pin$tarball_sha256),
               paste0("package_source_fingerprint=", ctx$pin$source_fingerprint),
               "git_clean_publication_ready_flag_is_not_the_Stage_C_gate=TRUE",
               paste0("mode=", ctx$mode), paste0("checkpoints=", nrow(tasks))),
             file.path(directory, "installed_validation.txt"))
  original <- file.path(ctx$analysis, "output", "simulation", "full1000_s3_r442_v2", "tables", "performance_by_contrast.csv")
  if (ctx$mode == "full" && file.exists(original)) {
    old <- utils::read.csv(original); fresh <- utils::read.csv(file.path(directory, "tables", "performance_by_contrast.csv"))
    keys <- c("scenario_id", "method_id", "contrast")
    fields <- setdiff(intersect(names(old)[vapply(old, is.numeric, logical(1))], names(fresh)), "mean_elapsed_seconds")
    paired <- merge(old[c(keys, fields)], fresh[c(keys, fields)], by = keys, suffixes = c("_old", "_new"))
    stopifnot(nrow(paired) == nrow(old), nrow(paired) == nrow(fresh))
    comparison <- data.frame(quantity = fields, max_absolute_difference = vapply(fields, function(field) {
      delta <- abs(paired[[paste0(field, "_new")]] - paired[[paste0(field, "_old")]])
      if (all(is.na(delta))) NA_real_ else max(delta, na.rm = TRUE)
    }, numeric(1)))
    utils::write.csv(comparison, file.path(directory, "historical_summary_comparison.csv"), row.names = FALSE)
  }
} else {
  objects <- lapply(seq_len(nrow(tasks)), function(i) { object <- readRDS(higher_path(i)); validate(object, i); object })
  summary <- env$stage_b_summarize(objects, manifest, directory)
  if (any(summary$status$status != "success")) stop("Higher-arm pipeline failures require review; all attempted records are retained.")
  expected <- c("replication_results.csv", "performance_by_contrast.csv", "scenario_summary.csv", "fit_status.csv",
                "replication_diagnostics.csv", "validation.txt")
  if (ctx$mode == "full") {
    old_path <- file.path(ctx$analysis, "output", "stage_B_20260908", "validation", "full", "replication_results.csv")
    if (file.exists(old_path)) {
      old <- utils::read.csv(old_path); fresh <- utils::read.csv(file.path(directory, "replication_results.csv"))
      keys <- c("scenario_id", "replication", "method", "contrast")
      order_rows <- function(x) x[do.call(order, x[keys]), ]
      old <- order_rows(old); fresh <- order_rows(fresh)
      fields <- c("truth", "sample_truth", "estimate", "ci_lower", "ci_upper", "covered", "status")
      stopifnot(identical(unname(as.matrix(old[keys])), unname(as.matrix(fresh[keys]))))
      comparison <- data.frame(quantity = fields, exactly_identical = vapply(fields, function(field) identical(old[[field]], fresh[[field]]), logical(1)))
      utils::write.csv(comparison, file.path(directory, "stage_b_numeric_comparison.csv"), row.names = FALSE)
    }
  }
}
sc_finish_component(ctx, component, expected, started)
