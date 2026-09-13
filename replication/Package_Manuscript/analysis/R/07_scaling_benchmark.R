source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])), "_common.R"))
source(file.path(dirname(script_path()), "_publication.R"))
ensure_dirs()
load_local_drgpsm()

seed <- arg_integer("seed", 20260817L)
repetitions <- arg_integer("repetitions", 3L)
nboot <- arg_integer("nboot", 199L)

configurations <- data.frame(
  configuration = c(
    "baseline", "n = 500", "n = 2000", "K = 4", "K = 5",
    "M = 2", "M = 4", "2 folds", "10 folds", "GAM + GAM"
  ),
  n = c(1000L, 500L, 2000L, 1000L, 1000L, 1000L, 1000L, 1000L, 1000L, 1000L),
  k = c(3L, 3L, 3L, 4L, 5L, 3L, 3L, 3L, 3L, 3L),
  match_ratio = c(1L, 1L, 1L, 1L, 1L, 2L, 4L, 1L, 1L, 1L),
  folds = c(5L, 5L, 5L, 5L, 5L, 5L, 5L, 2L, 10L, 5L),
  gps_model = c(rep("logit", 9L), "gam"),
  outcome_model = c(rep("lm", 9L), "gam"),
  stringsAsFactors = FALSE
)
selected_configurations <- arg_character(
  "configurations", configurations$configuration
)
unknown_configurations <- setdiff(
  selected_configurations, configurations$configuration
)
if (length(unknown_configurations)) {
  stop(
    "Unknown scaling configuration(s): ",
    paste(unknown_configurations, collapse = ", "), "."
  )
}
configurations <- configurations[
  match(selected_configurations, configurations$configuration), , drop = FALSE
]

make_benchmark_data <- function(n, k, data_seed) {
  set.seed(data_seed)
  p <- 6L
  x <- matrix(stats::rnorm(n * p), nrow = n, ncol = p)
  colnames(x) <- paste0("x", seq_len(p))
  eta <- matrix(0, nrow = n, ncol = k)
  if (k > 1L) {
    for (arm in 2:k) {
      first <- ((arm - 2L) %% p) + 1L
      second <- (arm %% p) + 1L
      eta[, arm] <- 0.35 * x[, first] - 0.20 * x[, second]
    }
  }
  eta <- eta - apply(eta, 1L, max)
  probability <- exp(eta)
  probability <- probability / rowSums(probability)
  treatment_integer <- vapply(
    seq_len(n), function(i) sample.int(k, 1L, prob = probability[i, ]),
    integer(1L)
  )
  treatment_levels <- paste0("T", seq_len(k))
  response_mean <- x[, 1L] + 0.8 * x[, 2L] - 0.5 * x[, 3L]
  treatment_effect <- seq(0, by = 0.5, length.out = k)
  outcome <- response_mean + treatment_effect[treatment_integer] +
    stats::rnorm(n)
  data.frame(
    outcome = outcome,
    treatment = factor(treatment_levels[treatment_integer], levels = treatment_levels),
    x,
    check.names = FALSE
  )
}

started <- proc.time()[["elapsed"]]
rows <- vector("list", nrow(configurations) * repetitions)
index <- 0L
for (configuration_index in seq_len(nrow(configurations))) {
  configuration <- configurations[configuration_index, , drop = FALSE]
  for (replication in seq_len(repetitions)) {
    index <- index + 1L
    run_seed <- seed + 1000L * configuration_index + replication
    invisible(gc(reset = TRUE))
    data <- make_benchmark_data(configuration$n, configuration$k, run_seed)
    message(
      "Scaling benchmark ", configuration_index, "/", nrow(configurations),
      ", repetition ", replication, "/", repetitions
    )
    elapsed <- system.time({
      fit <- dr_gpsm(
        data = data, treatment = 2L, treatment_ref = "T1",
        covariate = 3:8, outcome = 1L,
        gps_model = configuration$gps_model,
        outcome_model = configuration$outcome_model,
        folds = configuration$folds,
        fold_seed = run_seed + 100L,
        gps_seed = run_seed + 200L,
        outcome_seed = run_seed + 300L,
        match_ratio = configuration$match_ratio,
        nboot = nboot, boot_weight = "exp"
      )
    })[["elapsed"]]
    memory <- gc()
    rows[[index]] <- cbind(
      configuration, repetition = replication, elapsed_seconds = elapsed,
      peak_r_heap_mb = sum(memory[, ncol(memory)]),
      contrasts = nrow(result_table(fit)), stringsAsFactors = FALSE
    )
    rm(fit)
    invisible(gc(FALSE))
  }
}

results <- do.call(rbind, rows)
summary_rows <- lapply(split(results, results$configuration), function(z) {
  data.frame(
    configuration = z$configuration[1L], n = z$n[1L], k = z$k[1L],
    match_ratio = z$match_ratio[1L], folds = z$folds[1L],
    gps_model = z$gps_model[1L], outcome_model = z$outcome_model[1L],
    repetitions = nrow(z),
    median_seconds = stats::median(z$elapsed_seconds),
    q25_seconds = unname(stats::quantile(z$elapsed_seconds, 0.25)),
    q75_seconds = unname(stats::quantile(z$elapsed_seconds, 0.75)),
    median_peak_r_heap_mb = stats::median(z$peak_r_heap_mb),
    stringsAsFactors = FALSE
  )
})
summary <- do.call(rbind, summary_rows)
summary$order <- match(summary$configuration, configurations$configuration)
summary <- summary[order(summary$order), setdiff(names(summary), "order"), drop = FALSE]

utils::write.csv(
  results, final_output("tables", "scaling_benchmark_runs.csv"), row.names = FALSE
)
utils::write.csv(
  summary, final_output("tables", "scaling_benchmark_summary.csv"), row.names = FALSE
)
write_provenance(
  "scaling_benchmark", proc.time()[["elapsed"]] - started,
  list(
    seed = seed, repetitions = repetitions, nboot = nboot,
    configurations = nrow(configurations), boot_weight = "exp",
    note = paste(
      "Elapsed wall-clock time and peak R heap from gc() high-water marks;",
      "one process; no parallel model fitting."
    )
  )
)
print(summary)
