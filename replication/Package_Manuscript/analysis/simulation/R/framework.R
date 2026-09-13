`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

parse_key_value_args <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (!length(args)) return(list())
  pieces <- strsplit(args, "=", fixed = TRUE)
  valid <- lengths(pieces) >= 2L & nzchar(vapply(pieces, `[[`, character(1), 1L))
  if (!all(valid)) {
    stop("Every command-line argument must have the form name=value.", call. = FALSE)
  }
  values <- lapply(pieces, function(x) paste(x[-1L], collapse = "="))
  names(values) <- vapply(pieces, `[[`, character(1), 1L)
  values
}

arg_value <- function(args, name, default = NULL) {
  value <- args[[name]]
  if (is.null(value)) default else value
}

arg_integer <- function(args, name, default, minimum = NULL) {
  value <- suppressWarnings(as.integer(arg_value(args, name, default)))
  if (length(value) != 1L || is.na(value) ||
      (!is.null(minimum) && value < minimum)) {
    stop("Invalid integer argument `", name, "`.", call. = FALSE)
  }
  value
}

arg_logical <- function(args, name, default = FALSE) {
  value <- tolower(as.character(arg_value(args, name, if (default) "true" else "false")))
  if (!value %in% c("true", "false", "1", "0", "yes", "no")) {
    stop("Invalid logical argument `", name, "`.", call. = FALSE)
  }
  value %in% c("true", "1", "yes")
}

arg_character <- function(args, name, default = character()) {
  value <- arg_value(args, name, if (length(default)) paste(default, collapse = ",") else "")
  if (!nzchar(value)) return(character())
  trimws(strsplit(value, ",", fixed = TRUE)[[1L]])
}

read_flag <- function(x, name) {
  if (is.logical(x)) return(x)
  value <- tolower(trimws(as.character(x)))
  if (any(!value %in% c("true", "false", "1", "0", "yes", "no"))) {
    stop("Column `", name, "` must contain logical values.", call. = FALSE)
  }
  value %in% c("true", "1", "yes")
}

hash_object <- function(x) {
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(x, path, version = 2)
  unname(tools::md5sum(path))
}

fingerprint_files <- function(paths, root) {
  root <- normalizePath(root, mustWork = TRUE)
  paths <- sort(normalizePath(paths, mustWork = TRUE))
  prefix <- paste0(root, .Platform$file.sep)
  if (any(!startsWith(paths, prefix))) {
    stop("Every fingerprinted file must be below ", root, ".", call. = FALSE)
  }
  relative <- substring(paths, nchar(prefix) + 1L)
  hashes <- unname(tools::md5sum(paths))
  fingerprint_file <- tempfile(fileext = ".txt")
  on.exit(unlink(fingerprint_file), add = TRUE)
  writeLines(paste(relative, hashes, sep = "="), fingerprint_file)
  unname(tools::md5sum(fingerprint_file))
}

git_identity <- function(path) {
  run_git <- function(arguments) {
    suppressWarnings(tryCatch(
      system2("git", c("-C", shQuote(path), arguments), stdout = TRUE, stderr = TRUE),
      error = function(e) character()
    ))
  }
  commit <- run_git(c("rev-parse", "HEAD"))
  status <- run_git(c("status", "--porcelain"))
  list(
    commit = if (length(commit) == 1L && grepl("^[0-9a-f]{40}$", commit)) commit else NA_character_,
    dirty = if (length(commit) == 1L) length(status) > 0L else NA
  )
}

package_identity <- function(package_dir) {
  package_dir <- normalizePath(package_dir, mustWork = TRUE)
  r_files <- sort(list.files(file.path(package_dir, "R"), pattern = "[.]R$", full.names = TRUE))
  if (!length(r_files)) stop("No R source files found in ", package_dir, ".", call. = FALSE)
  desc <- read.dcf(file.path(package_dir, "DESCRIPTION"))
  git <- git_identity(package_dir)
  list(
    package = unname(desc[1L, "Package"]),
    version = unname(desc[1L, "Version"]),
    source_fingerprint = fingerprint_files(
      c(file.path(package_dir, "DESCRIPTION"), r_files), package_dir
    ),
    git_commit = git$commit,
    git_dirty = git$dirty
  )
}

load_package_source <- function(package_dir) {
  package_dir <- normalizePath(package_dir, mustWork = TRUE)
  r_files <- sort(list.files(file.path(package_dir, "R"), pattern = "[.]R$", full.names = TRUE))
  env <- new.env(parent = globalenv())
  for (file in r_files) sys.source(file, envir = env)
  if (!exists("dr_gpsm", envir = env, inherits = FALSE)) {
    stop("The local package source did not define `dr_gpsm()`.", call. = FALSE)
  }
  env
}

validate_scenarios <- function(scenarios) {
  required <- c(
    "scenario_id", "n", "gps_form", "outcome_form", "overlap",
    "allocation", "heterogeneity", "scenario_seed"
  )
  missing <- setdiff(required, names(scenarios))
  if (length(missing)) {
    stop("Scenario configuration is missing: ", paste(missing, collapse = ", "), ".", call. = FALSE)
  }
  if (!nrow(scenarios) || anyNA(scenarios[, required, drop = FALSE])) {
    stop("Scenario configuration must contain complete rows.", call. = FALSE)
  }
  if (any(!grepl("^[a-z][a-z0-9_]*$", scenarios$scenario_id)) ||
      anyDuplicated(scenarios$scenario_id)) {
    stop("`scenario_id` values must be unique lower-case identifiers.", call. = FALSE)
  }
  scenarios$n <- suppressWarnings(as.integer(scenarios$n))
  scenarios$scenario_seed <- suppressWarnings(as.integer(scenarios$scenario_seed))
  if (anyNA(scenarios$n) || any(scenarios$n < 90L)) {
    stop("Every scenario must have an integer `n` of at least 90.", call. = FALSE)
  }
  if (anyNA(scenarios$scenario_seed) || any(scenarios$scenario_seed < 1L) ||
      anyDuplicated(scenarios$scenario_seed)) {
    stop("Every scenario must have a unique positive integer `scenario_seed`.", call. = FALSE)
  }
  allowed <- list(
    gps_form = c("linear", "nonlinear"),
    outcome_form = c("linear", "nonlinear"),
    overlap = c("good", "moderate", "poor"),
    allocation = c("balanced", "rare_c"),
    heterogeneity = c("constant", "heterogeneous")
  )
  for (field in names(allowed)) {
    scenarios[[field]] <- as.character(scenarios[[field]])
    invalid <- setdiff(unique(scenarios[[field]]), allowed[[field]])
    if (length(invalid)) {
      stop("Unsupported `", field, "`: ", paste(invalid, collapse = ", "), ".", call. = FALSE)
    }
  }
  scenarios
}

read_scenarios <- function(path) {
  validate_scenarios(utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE))
}

validate_methods <- function(methods) {
  required <- c(
    "method_id", "label", "estimator", "gps_model", "outcome_model",
    "match_on", "standardize", "match_ratio", "pilot", "full"
  )
  missing <- setdiff(required, names(methods))
  if (length(missing)) {
    stop("Method configuration is missing: ", paste(missing, collapse = ", "), ".", call. = FALSE)
  }
  if (!nrow(methods) || anyNA(methods[, required, drop = FALSE])) {
    stop("Method configuration must contain complete rows.", call. = FALSE)
  }
  if (any(!grepl("^[a-z][a-z0-9_]*$", methods$method_id)) ||
      anyDuplicated(methods$method_id)) {
    stop("`method_id` values must be unique lower-case identifiers.", call. = FALSE)
  }
  if (any(methods$estimator != "bcgpsm")) {
    stop("The current method registry supports only `estimator = 'bcgpsm'`.", call. = FALSE)
  }
  if (any(!methods$gps_model %in% c("logit", "gam")) ||
      any(!methods$outcome_model %in% c("none", "lm", "gam"))) {
    stop("Method configuration contains an unsupported nuisance model.", call. = FALSE)
  }
  if (any(!methods$match_on %in% c("gps", "covariates"))) {
    stop("`match_on` must be `gps` or `covariates`.", call. = FALSE)
  }
  methods$standardize <- read_flag(methods$standardize, "standardize")
  methods$pilot <- read_flag(methods$pilot, "pilot")
  methods$full <- read_flag(methods$full, "full")
  methods$match_ratio <- suppressWarnings(as.integer(methods$match_ratio))
  if (anyNA(methods$match_ratio) || any(methods$match_ratio < 1L)) {
    stop("`match_ratio` must contain positive integers.", call. = FALSE)
  }
  methods
}

read_methods <- function(path, phase = c("pilot", "full"), method_ids = character()) {
  phase <- match.arg(phase)
  methods <- validate_methods(utils::read.csv(
    path, stringsAsFactors = FALSE, check.names = FALSE
  ))
  methods <- methods[methods[[phase]], , drop = FALSE]
  if (length(method_ids)) {
    missing <- setdiff(method_ids, methods$method_id)
    if (length(missing)) {
      stop("Requested methods are unavailable for phase `", phase, "`: ",
           paste(missing, collapse = ", "), ".", call. = FALSE)
    }
    methods <- methods[match(method_ids, methods$method_id), , drop = FALSE]
  }
  if (!nrow(methods)) stop("No methods are enabled for phase `", phase, "`.", call. = FALSE)
  methods
}

softmax_rows <- function(eta) {
  shifted <- eta - apply(eta, 1L, max)
  out <- exp(shifted)
  out / rowSums(out)
}

simulation_truth <- function() {
  c(BvA = 0.5, CvA = 1.0, CvB = 0.5)
}

simulate_dgm <- function(scenario, replication) {
  replication <- as.integer(replication)
  data_seed <- as.integer(scenario$scenario_seed) + replication
  set.seed(data_seed)

  n <- as.integer(scenario$n)
  sigma <- matrix(
    c(1.0, 0.3, 0.2,
      0.3, 1.0, -0.1,
      0.2, -0.1, 1.0),
    nrow = 3L, byrow = TRUE
  )
  z <- matrix(stats::rnorm(n * 3L), nrow = n, ncol = 3L)
  x_normal <- z %*% chol(sigma)
  x1 <- x_normal[, 1L]
  x2 <- x_normal[, 2L]
  x3 <- x_normal[, 3L]
  x4 <- stats::runif(n, -sqrt(3), sqrt(3))
  x5 <- (stats::rchisq(n, df = 2) - 2) / 2
  x6 <- stats::rbinom(n, size = 1L, prob = 0.5)
  x6c <- x6 - 0.5

  overlap_scale <- c(good = 0.45, moderate = 0.80, poor = 1.20)[[scenario$overlap]]
  allocation_intercepts <- switch(
    scenario$allocation,
    balanced = c(B = 0, C = 0),
    rare_c = c(B = 0.15, C = -1.00)
  )
  eta_b <- allocation_intercepts[["B"]] + overlap_scale * (
    0.45 * x1 - 0.35 * x2 + 0.25 * x3 + 0.20 * x4 + 0.25 * x6c
  )
  eta_c <- allocation_intercepts[["C"]] + overlap_scale * (
    -0.35 * x1 + 0.40 * x2 + 0.20 * x3 - 0.25 * x4 + 0.20 * x5
  )
  if (scenario$gps_form == "nonlinear") {
    eta_b <- eta_b + overlap_scale * (
      0.35 * (x1^2 - 1) + 0.25 * sin(x2) + 0.20 * (x1 * x3 - 0.2)
    )
    eta_c <- eta_c + overlap_scale * (
      -0.30 * (x2^2 - 1) + 0.25 * sin(x4) - 0.20 * (x1 * x2 - 0.3)
    )
  }
  propensity <- softmax_rows(cbind(A = 0, B = eta_b, C = eta_c))
  u <- stats::runif(n)
  treatment_code <- ifelse(
    u <= propensity[, "A"], 1L,
    ifelse(u <= propensity[, "A"] + propensity[, "B"], 2L, 3L)
  )
  treatment <- factor(c("A", "B", "C")[treatment_code], levels = c("A", "B", "C"))

  base_mean <- 1 + 0.60 * x1 - 0.35 * x2 + 0.25 * x3 +
    0.20 * x4 + 0.20 * x5 - 0.25 * x6c
  if (scenario$outcome_form == "nonlinear") {
    base_mean <- base_mean + 0.60 * (x1^2 - 1) + 0.45 * sin(x2) +
      0.35 * (x1 * x3 - 0.2) + 0.20 * (x4^2 - 1)
  }
  effect_b <- rep(0.5, n)
  effect_c <- rep(1.0, n)
  if (scenario$heterogeneity == "heterogeneous") {
    effect_b <- effect_b + 0.35 * x1 + 0.20 * x6c
    effect_c <- effect_c - 0.30 * x2 + 0.25 * x4
  }
  potential_mean <- cbind(A = base_mean, B = base_mean + effect_b, C = base_mean + effect_c)
  outcome <- potential_mean[cbind(seq_len(n), treatment_code)] + stats::rnorm(n)

  arm_counts <- table(factor(treatment, levels = c("A", "B", "C")))
  observed_propensity <- propensity[cbind(seq_len(n), treatment_code)]
  truth <- simulation_truth()
  sample_truth <- c(
    BvA = mean(potential_mean[, "B"] - potential_mean[, "A"]),
    CvA = mean(potential_mean[, "C"] - potential_mean[, "A"]),
    CvB = mean(potential_mean[, "C"] - potential_mean[, "B"])
  )
  entropy <- -rowSums(propensity * log(propensity)) / log(ncol(propensity))

  list(
    data = data.frame(
      treatment = treatment, x1 = x1, x2 = x2, x3 = x3,
      x4 = x4, x5 = x5, x6 = x6, outcome = outcome
    ),
    truth = truth,
    sample_truth = sample_truth,
    propensity = propensity,
    diagnostics = list(
      data_seed = data_seed,
      arm_A = unname(arm_counts[["A"]]),
      arm_B = unname(arm_counts[["B"]]),
      arm_C = unname(arm_counts[["C"]]),
      min_arm = min(arm_counts),
      mean_min_propensity = mean(apply(propensity, 1L, min)),
      observed_propensity_below_0_05 = mean(observed_propensity < 0.05),
      all_propensities_below_0_05 = mean(propensity < 0.05),
      mean_normalized_entropy = mean(entropy)
    )
  )
}

replication_seeds <- function(scenario_seed, replication, method_index) {
  base <- as.integer(scenario_seed) + as.integer(replication) +
    as.integer(method_index) * 1000000L
  list(
    method_seed = base + 10000000L,
    fold_seed = base + 20000000L,
    gps_seed = base + 30000000L,
    outcome_seed = base + 40000000L
  )
}

empty_method_rows <- function(scenario_id, replication, method, sim, elapsed,
                              status, error, warnings, seeds) {
  contrasts <- names(sim$truth)
  data.frame(
    scenario_id = scenario_id,
    replication = as.integer(replication),
    method_id = method$method_id,
    method_label = method$label,
    contrast = contrasts,
    truth = unname(sim$truth[contrasts]),
    sample_truth = unname(sim$sample_truth[contrasts]),
    estimate = NA_real_,
    ci_lower = NA_real_,
    ci_upper = NA_real_,
    covered = NA,
    interval_width = NA_real_,
    status = status,
    error = error,
    warnings = warnings,
    elapsed_seconds = elapsed,
    data_seed = sim$diagnostics$data_seed,
    method_seed = seeds$method_seed,
    fold_seed = seeds$fold_seed,
    gps_seed = seeds$gps_seed,
    outcome_seed = seeds$outcome_seed,
    stringsAsFactors = FALSE
  )
}

run_bcgpsm_method <- function(sim, scenario, replication, method, method_index,
                              nboot, folds, package_env) {
  seeds <- replication_seeds(scenario$scenario_seed, replication, method_index)
  warning_messages <- character()
  started <- proc.time()[["elapsed"]]
  result <- tryCatch(
    withCallingHandlers({
      set.seed(seeds$method_seed)
      fit <- package_env$dr_gpsm(
        data = sim$data,
        treatment = 1L,
        treatment_ref = "A",
        covariate = 2:7,
        outcome = 8L,
        gps_model = method$gps_model,
        outcome_model = method$outcome_model,
        folds = as.integer(folds),
        fold_seed = seeds$fold_seed,
        gps_seed = seeds$gps_seed,
        outcome_seed = seeds$outcome_seed,
        match_on = method$match_on,
        standardize = isTRUE(method$standardize),
        match_ratio = as.integer(method$match_ratio),
        nboot = as.integer(nboot),
        boot_weight = "exp",
        gps_params = list(gbm = list(n.cores = 1L)),
        outcome_params = list(
          rf = list(ntree = 1000L, mtry = 3L),
          gam = list(df_max = 4L),
          gbm = list(n.cores = 1L)
        )
      )
      fit
    }, warning = function(w) {
      warning_messages <<- c(warning_messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) e
  )
  elapsed <- proc.time()[["elapsed"]] - started
  warning_text <- if (length(warning_messages)) {
    paste(unique(warning_messages), collapse = " | ")
  } else {
    NA_character_
  }
  if (inherits(result, "error")) {
    return(empty_method_rows(
      scenario$scenario_id, replication, method, sim, elapsed,
      "error", conditionMessage(result), warning_text, seeds
    ))
  }

  contrasts <- names(sim$truth)
  if (!identical(names(result$estimate), contrasts) ||
      !identical(names(result$ci_lower), contrasts) ||
      !identical(names(result$ci_upper), contrasts)) {
    return(empty_method_rows(
      scenario$scenario_id, replication, method, sim, elapsed,
      "error", "Estimator returned unexpected or misaligned contrasts.",
      warning_text, seeds
    ))
  }
  estimate <- unname(result$estimate)
  ci_lower <- unname(result$ci_lower)
  ci_upper <- unname(result$ci_upper)
  valid <- all(is.finite(c(estimate, ci_lower, ci_upper))) && all(ci_lower <= ci_upper)
  if (!valid) {
    return(empty_method_rows(
      scenario$scenario_id, replication, method, sim, elapsed,
      "error", "Estimator returned non-finite or reversed intervals.",
      warning_text, seeds
    ))
  }
  truth <- unname(sim$truth[contrasts])
  data.frame(
    scenario_id = scenario$scenario_id,
    replication = as.integer(replication),
    method_id = method$method_id,
    method_label = method$label,
    contrast = contrasts,
    truth = truth,
    sample_truth = unname(sim$sample_truth[contrasts]),
    estimate = estimate,
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    covered = ci_lower <= truth & ci_upper >= truth,
    interval_width = ci_upper - ci_lower,
    status = "success",
    error = NA_character_,
    warnings = warning_text,
    elapsed_seconds = elapsed,
    data_seed = sim$diagnostics$data_seed,
    method_seed = seeds$method_seed,
    fold_seed = seeds$fold_seed,
    gps_seed = seeds$gps_seed,
    outcome_seed = seeds$outcome_seed,
    stringsAsFactors = FALSE
  )
}

run_replication <- function(scenario, replication, methods, nboot, folds,
                            package_env, run_signature) {
  sim <- simulate_dgm(scenario, replication)
  rows <- lapply(seq_len(nrow(methods)), function(i) {
    run_bcgpsm_method(
      sim = sim,
      scenario = scenario,
      replication = replication,
      method = as.list(methods[i, , drop = FALSE]),
      method_index = i,
      nboot = nboot,
      folds = folds,
      package_env = package_env
    )
  })
  list(
    run_signature = run_signature,
    scenario_id = scenario$scenario_id,
    replication = as.integer(replication),
    scenario = scenario,
    diagnostics = sim$diagnostics,
    results = do.call(rbind, rows)
  )
}

atomic_save_rds <- function(object, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(pattern = paste0(".", basename(path), "-"), tmpdir = dirname(path))
  on.exit(unlink(temporary), add = TRUE)
  saveRDS(object, temporary, version = 2)
  if (!file.rename(temporary, path)) {
    stop("Could not atomically move the checkpoint to ", path, ".", call. = FALSE)
  }
  invisible(path)
}

checkpoint_path <- function(run_dir, scenario_id, replication) {
  file.path(
    run_dir, "replications", scenario_id,
    sprintf("rep_%06d.rds", as.integer(replication))
  )
}

valid_checkpoint <- function(path, run_signature, scenario_id, replication) {
  if (!file.exists(path)) return(FALSE)
  object <- tryCatch(readRDS(path), error = function(e) NULL)
  is.list(object) && identical(object$run_signature, run_signature) &&
    identical(object$scenario_id, scenario_id) &&
    identical(object$replication, as.integer(replication)) &&
    is.data.frame(object$results)
}

write_text_manifest <- function(manifest, path) {
  package <- manifest$package
  lines <- c(
    paste0("run_id=", manifest$run_id),
    paste0("phase=", manifest$phase),
    paste0("created_utc=", manifest$created_utc),
    paste0("run_signature=", manifest$run_signature),
    paste0("configuration_fingerprint=", manifest$configuration_fingerprint),
    paste0("simulation_source_fingerprint=", manifest$simulation_source_fingerprint),
    paste0("package=", package$package),
    paste0("package_version=", package$version),
    paste0("package_source_fingerprint=", package$source_fingerprint),
    paste0("package_git_commit=", package$git_commit),
    paste0("package_git_dirty=", package$git_dirty),
    paste0("r_version=", manifest$runtime$r_version),
    paste0("platform=", manifest$runtime$platform),
    paste0("reps=", manifest$reps),
    paste0("nboot=", manifest$nboot),
    paste0("folds=", manifest$folds),
    paste0("failure_rate_threshold=", manifest$failure_threshold),
    paste0("workers=", manifest$workers),
    paste0("scenario_ids=", paste(manifest$scenarios$scenario_id, collapse = ",")),
    paste0("method_ids=", paste(manifest$methods$method_id, collapse = ","))
  )
  writeLines(lines, path)
  invisible(path)
}

validate_replication_object <- function(object, manifest) {
  if (!is.list(object) || !identical(object$run_signature, manifest$run_signature) ||
      !is.data.frame(object$results)) {
    return("invalid checkpoint structure or run signature")
  }
  expected <- expand.grid(
    method_id = manifest$methods$method_id,
    contrast = names(simulation_truth()),
    stringsAsFactors = FALSE
  )
  observed <- object$results[, c("method_id", "contrast"), drop = FALSE]
  key <- function(x) paste(x$method_id, x$contrast, sep = "::")
  if (!setequal(key(expected), key(observed)) || anyDuplicated(key(observed))) {
    return("missing or duplicated method-by-contrast rows")
  }
  if (any(object$results$scenario_id != object$scenario_id) ||
      any(object$results$replication != object$replication)) {
    return("result rows do not match the checkpoint scenario and replication")
  }
  if (any(!object$results$status %in% c("success", "error"))) {
    return("result rows contain an unsupported status")
  }
  expected_truth <- simulation_truth()[object$results$contrast]
  if (!isTRUE(all.equal(
    unname(object$results$truth), unname(expected_truth),
    tolerance = 0, check.attributes = FALSE
  ))) {
    return("result rows do not contain the prespecified estimand truths")
  }
  successful <- object$results$status == "success"
  if (any(successful)) {
    values <- object$results[successful, c("estimate", "ci_lower", "ci_upper", "interval_width")]
    if (any(!is.finite(as.matrix(values))) ||
        any(object$results$ci_lower[successful] > object$results$ci_upper[successful])) {
      return("non-finite or reversed successful intervals")
    }
  }
  NA_character_
}
