# Verify article/supplement application numbers from retained fits; never refit.
# Full mode has no historical fallback. Provisional mode requires explicit roots.
stage_c_application_claims <- function(output_root, manuscript_root, mode = c("full", "provisional"),
                                      stage_b_root = NULL, frozen_root = NULL) {
  mode <- match.arg(mode)
  manuscript_root <- normalizePath(manuscript_root, mustWork = TRUE)
  output_root <- normalizePath(output_root, mustWork = TRUE)
  analysis <- normalizePath(file.path(manuscript_root, "..", "analysis"))
  if (mode == "full") {
    apps <- file.path(output_root, "applications")
    auxiliary <- file.path(output_root, "auxiliary", "tables")
  } else {
    if (is.null(stage_b_root) || is.null(frozen_root)) stop("Provisional mode requires stage_b_root and frozen_root.")
    apps <- normalizePath(stage_b_root, mustWork = TRUE)
    auxiliary <- normalizePath(frozen_root, mustWork = TRUE)
  }
  stopifnot(requireNamespace("BC.GPSM", quietly = TRUE), getRversion() == "4.4.2")
  report_dir <- file.path(output_root, "presentation")
  dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)
  inputs <- character()
  read_rds <- function(path) { inputs <<- unique(c(inputs, normalizePath(path, mustWork = TRUE))); readRDS(path) }
  read_csv <- function(path) { inputs <<- unique(c(inputs, normalizePath(path, mustWork = TRUE))); read.csv(path, stringsAsFactors = FALSE) }
  canon <- function(x) gsub("[[:space:]]+", "", gsub(" vs ", "v", gsub("zalcitabine", "zal", tolower(x), fixed = TRUE), fixed = TRUE))
  main_path <- file.path(manuscript_root, "sec_illustrations.tex")
  supp_path <- file.path(manuscript_root, "supp_applications.tex")
  tex <- lapply(c(main = main_path, supplement = supp_path), function(p) paste(readLines(p, warn = FALSE), collapse = "\n"))
  tex_hash <- tools::md5sum(c(main_path, supp_path))
  registry <- list(); independent <- list()
  add <- function(id, observed, expected, source, kind = "computed", location = NA_character_) {
    good <- length(observed) == length(expected) && isTRUE(all.equal(as.numeric(observed), as.numeric(expected), tolerance = 1e-10, check.attributes = FALSE))
    registry[[length(registry) + 1L]] <<- data.frame(id = id, kind = kind, location = location,
      observed = paste(observed, collapse = ";"), expected = paste(expected, collapse = ";"), source = source, passed = good)
    invisible(good)
  }
  datasets <- c("actg175", "project_star")
  gps <- c("logit", "gam", "gbm"); outcome <- c("none", "lm", "rf", "gam", "gbm")
  fold_seeds <- 20260825L:20260829L
  frames <- records <- designs <- diagnostics <- grids <- splits <- benches <- list()
  for (dataset in datasets) {
    frame_path <- if (mode == "full") file.path(apps, dataset, "frames.rds") else file.path(auxiliary, paste0(dataset, "_analysis.rds"))
    frames[[dataset]] <- read_rds(frame_path)
    paths <- list.files(file.path(apps, dataset, "fits"), pattern = "[.]rds$", full.names = TRUE)
    stopifnot(length(paths) == 19L)
    rr <- setNames(lapply(paths, read_rds), sub("[.]rds$", "", basename(paths)))
    stopifnot(all(vapply(rr, function(z) isTRUE(z$success), logical(1))))
    dd <- lapply(rr, function(z) BC.GPSM::matching_design(z$fit))
    records[[dataset]] <- rr; designs[[dataset]] <- dd
    diagnostics[[dataset]] <- lapply(rr, function(z) BC.GPSM::matching_diagnostics(z$fit))
    baseline <- dd$logit_lm
    checks <- list()
    for (g in gps) for (o in outcome) {
      key <- paste(g, o, sep = "_"); d <- dd[[key]]
      settings <- attr(rr[[key]]$fit, "metadata")$settings
      stopifnot(identical(d$fold_id, baseline$fold_id),
        identical(d$probabilities, dd[[paste(g, "lm", sep = "_")]]$probabilities),
        identical(d$matches, dd[[paste(g, "lm", sep = "_")]]$matches),
        identical(d$outcome_predictions, dd[[paste("logit", o, sep = "_")]]$outcome_predictions),
        settings$fold_seed == fold_seeds[1], settings$gps_seed == 20260924L + match(g, gps),
        settings$outcome_seed == 20261023L + match(o, outcome),
        settings$folds == 5L, settings$match_ratio == 1L, settings$nboot == 4000L,
        identical(settings$boot_weight, "exp"), identical(settings$two_step_calibration, FALSE),
        settings$outcome_params$rf$ntree == 2000L, settings$outcome_params$gam$df_max == 6L,
        settings$gps_params$gbm$n.cores == 1L)
      checks[[key]] <- data.frame(dataset = dataset, specification = key,
        shared_folds = TRUE, shared_gps = TRUE, shared_matches = TRUE, shared_outcomes = TRUE)
    }
    for (seed in fold_seeds) {
      key <- if (seed == fold_seeds[1]) "logit_lm" else paste0("split_", seed)
      settings <- attr(rr[[key]]$fit, "metadata")$settings
      stopifnot(settings$fold_seed == seed, settings$gps_seed == 20260925L,
        settings$outcome_seed == 20261025L, settings$gps_model == "logit", settings$outcome_model == "lm")
    }
    stopifnot(all(vapply(dd, function(d) all(abs(rowSums(d$weights) - nrow(frames[[dataset]]$data)) < 1e-10), logical(1))))
    independent[[dataset]] <- do.call(rbind, checks)
    grids[[dataset]] <- read_csv(file.path(apps, dataset, "paired_grid_results.csv"))
    splits[[dataset]] <- read_csv(file.path(apps, dataset, "split_sensitivity_results.csv"))
    stopifnot(nrow(grids[[dataset]]) == 15L * length(rr$logit_lm$fit$estimate),
      !anyDuplicated(grids[[dataset]][c("contrast", "gps_model", "outcome_model")]),
      nrow(splits[[dataset]]) == 5L * length(rr$logit_lm$fit$estimate),
      !anyDuplicated(splits[[dataset]][c("contrast", "fold_seed")]),
      identical(sort(unique(splits[[dataset]]$fold_seed)), fold_seeds))
    for (row in seq_len(nrow(grids[[dataset]]))) {
      z <- grids[[dataset]][row, ]; fit <- rr[[paste(z$gps_model, z$outcome_model, sep = "_")]]$fit
      stopifnot(isTRUE(all.equal(unname(c(fit$estimate[z$contrast], fit$ci_lower[z$contrast], fit$ci_upper[z$contrast])),
        unname(unlist(z[c("estimate", "ci_lower", "ci_upper")])), tolerance = 1e-12)))
    }
    for (row in seq_len(nrow(splits[[dataset]]))) {
      z <- splits[[dataset]][row, ]; key <- if (z$fold_seed == fold_seeds[1]) "logit_lm" else paste0("split_", z$fold_seed)
      stopifnot(abs(rr[[key]]$fit$estimate[z$contrast] - z$estimate) < 1e-12)
    }
    benchmark_path <- if (mode == "full") file.path(apps, dataset, "benchmark_results.csv") else
      file.path(auxiliary, if (dataset == "actg175") "actg175_all_pairwise_primary.csv" else "project_star_primary_results.csv")
    b <- read_csv(benchmark_path); b <- b[b$estimator_class == "Comparator", ]
    b$key <- canon(b$contrast_label)
    b$method_key <- ifelse(grepl("ANCOVA", b$method), "ANCOVA", ifelse(grepl("sGPSM", b$method), "sGPSM", "Mean"))
    benches[[dataset]] <- b
  }
  actg <- diagnostics$actg175$logit_lm; star <- diagnostics$project_star$logit_lm
  actg_n <- nrow(frames$actg175$data); star_n <- nrow(frames$project_star$data)
  raw_star <- read_rds(file.path(analysis, "data", "raw", "project_star.rds"))
  kindergarten_n <- sum(!is.na(raw_star$stark))
  star_rows <- match(rownames(frames$project_star$data), rownames(raw_star))
  stopifnot(!anyNA(star_rows), !anyDuplicated(star_rows), all(star_rows %in% seq_len(nrow(raw_star))))
  score <- (raw_star$readk + raw_star$mathk)[star_rows]
  stopifnot(isTRUE(all.equal((score - mean(score)) / sd(score), frames$project_star$data$outcome, check.attributes = FALSE)))
  school_n <- length(unique(raw_star$schoolidk[star_rows]))
  maximum <- function(q, sample) max(q$balance_pairwise$abs_smd[q$balance_pairwise$sample == sample])
  support <- function(q) {
    z <- aggregate(value ~ coordinate + observed_arm, q$overlap_coordinates, function(x) quantile(x, c(.01, .99)))
    vapply(split(z, z$coordinate), function(x) max(0, min(x$value[, 2]) - max(x$value[, 1])), numeric(1))
  }
  quality <- function(dataset, g) {
    d <- designs[[dataset]][[paste0(g, "_lm")]]; q <- diagnostics[[dataset]][[paste0(g, "_lm")]]
    ix <- cbind(seq_along(d$treatment), as.integer(d$treatment)); onehot <- d$probabilities * 0; onehot[ix] <- 1
    distance <- unlist(lapply(levels(d$treatment), function(t) d$distances[[t]][d$treatment != t, , drop = FALSE]))
    c(smd = maximum(q, "After"), ess = min(q$reuse_summary$effective_sample_size),
      weight = max(q$reuse_summary$maximum_reuse_weight), loss = -mean(log(d$probabilities[ix])),
      brier = mean(rowSums((d$probabilities - onehot)^2)), unique = nrow(unique(as.data.frame(d$coordinates))),
      zero = mean(distance == 0) * 100)
  }
  aq <- sapply(gps, function(g) quality("actg175", g)); sq <- sapply(gps, function(g) quality("project_star", g))
  stopifnot(all(actg$probability_summary$proportion_below_0_05 == 0),
    all(actg$probability_summary$proportion_at_clip == 0), all(star$probability_summary$proportion_at_clip == 0))
  before <- actg$balance_pairwise[actg$balance_pairwise$sample == "Before", ]
  after <- actg$balance_pairwise[actg$balance_pairwise$sample == "After", ]
  delta <- merge(before, after, by = c("pair", "covariate"), suffixes = c("_before", "_after"))
  worst <- delta[which.max(delta$abs_smd_after - delta$abs_smd_before), ]
  stopifnot(worst$pair == "ZDV+zal vs ZDV+ddI", worst$covariate == "age")
  estimate_range <- function(dataset, contrast, split = FALSE) {
    z <- if (split) splits[[dataset]] else grids[[dataset]]
    round(range(z$estimate[z$contrast == contrast]), if (dataset == "actg175") 2 else 3)
  }
  benchmark <- function(dataset, contrast, method) {
    b <- benches[[dataset]]; b <- b[b$key == canon(contrast) & b$method_key == method, ]
    stopifnot(nrow(b) == 1L); b
  }
  known <- read_csv(file.path(auxiliary, "simulated_example.csv"))
  known_fit <- read_rds(file.path(auxiliary, "simulated_example.rds"))
  design <- read_csv(file.path(auxiliary, "actg175_design_sensitivity.csv"))
  effects <- read_csv(file.path(auxiliary, "actg175_design_sensitivity_effects.csv")); effects$key <- canon(effects$contrast)
  full <- design[design$support_rule == "Full sample", ]; restricted <- design[design$support_rule != "Full sample", ]
  donor_order <- c(1L, 2L, 4L)
  primary_design <- full[full$reference == "ZDV", ]; primary_design <- primary_design[match(donor_order, primary_design$match_ratio), ]
  restricted <- restricted[match(donor_order, restricted$match_ratio), ]
  best <- full[which.min(full$maximum_smd_after), ]
  stopifnot(best$reference == "ZDV+zal", best$match_ratio == 4L,
    identical(sort(unique(full$match_ratio)), donor_order), nrow(full) == 12L)
  ref_effect <- effects[effects$support_rule == "Full sample" & effects$match_ratio == 1L, ]
  ref_range <- function(contrast) round(range(ref_effect$estimate[ref_effect$key == canon(contrast)]), 2)
  stopifnot(all(vapply(split(ref_effect$estimate, ref_effect$key), function(x) length(unique(sign(x))) == 1L, logical(1))))

  # Every numeric prose paragraph has one rule. Unknown numeric paragraphs fail closed.
  numbers <- function(text) {
    text <- gsub("\\\\(?:ref|label|citep|citet|citealp|includegraphics)(?:\\[[^]]*\\])?\\{[^}]*\\}", "", text, perl = TRUE)
    text <- gsub("\\\\[A-Za-z]+", " ", text, perl = TRUE)
    text <- gsub("--", " ", gsub("$", "", text, fixed = TRUE), fixed = TRUE)
    hit <- regmatches(text, gregexpr("(?<![A-Za-z0-9_])[+-]?(?:[0-9]{1,3}(?:,[0-9]{3})+|[0-9]+)(?:\\.[0-9]+)?", text, perl = TRUE))[[1L]]
    as.numeric(gsub(",", "", hit, fixed = TRUE))
  }
  rules <- list()
  rule <- function(anchor, values, source, kind = "computed") rules[[length(rules) + 1L]] <<- list(anchor = anchor, values = values, source = source, kind = kind)
  doc_source <- "https://doi.org/10.1056/NEJM199610103351501 ; https://stat.ethz.ch/CRAN/web/packages/speff2trial/speff2trial.pdf (ACTG175 data documentation)"
  acontrast <- c("ZDV+ddIvZDV", "ZDV+zalvZDV", "ddIvZDV")
  scontrast <- c("SmallvRegular", "Regular + aidevRegular")
  rule("The following examples connect", c(175, attr(records$actg175$logit_lm$fit, "metadata")$settings$nboot), "Application metadata; ACTG study identifier")
  rule("The known-truth simulation tests", c(nrow(known_fit$data), .5, .5, .5, .8, .5, 0, 1.5, 3, 0, 1, 1.5, 3, 1.5), "Declared DGP in 01_simulated_example.R plus retained sample and truth", "specified_model")
  rule("simulated_example_estimates", 95, "Nominal confidence level 0.95", "specified_display")
  rule("All 12 realized intervals", c(sum(known$covered), round(max(abs(known$bias[known$outcome_model == "none"])), 3), round(max(abs(known$bias[known$outcome_model != "none"])), 3)), "simulated_example.csv covered/bias")
  rule("\\subsection{AIDS Clinical Trials", 175, doc_source, "reviewed_documentary")
  rule("report ACTG 175,", c(175, 200, 500, 3, 20, actg_n, unname(table(frames$actg175$data$treatment)), length(frames$actg175$covariates)), paste("Frame counts/variables; clinical criteria and units:", doc_source), "computed_and_documentary")
  rule("Each row of", actg_n, "All retained design weight sums independently checked")
  rule("The primary logit design has close", c(.05, round(maximum(actg, "Before"), 3), round(maximum(actg, "After"), 3), round(worst$abs_smd_before, 3), round(worst$abs_smd_after, 3), round(range(actg$match_distance_summary$median), 3), 1, round(range(actg$reuse_summary$top_one_percent_weight_share) * 100, 1)), "Native probability, pairwise balance, distance, and donor-reuse diagnostics")
  rule("Covariate balance in the recorded", .10, "Figure reference line, explicitly not a validity criterion", "specified_display")
  rule("reports all six contrasts", actg_n, "Retained common index population")
  rule("The Tennessee Student/Teacher", c(kindergarten_n, star_n, unname(table(frames$project_star$data$treatment)), round(mean(score), 3), round(sd(score), 3)), "Raw kindergarten assignment, retained rows, treatment counts and score scaling")
  rule("The primary STAR design reduces", c(round(maximum(star, "Before"), 4), round(maximum(star, "After"), 4), round(range(star$reuse_summary$effective_sample_size)), 1, round(range(star$reuse_summary$top_one_percent_weight_share) * 100, 1), round(records$project_star$logit_lm$fit$estimate[scontrast[1]], 3), round(benchmark("project_star", scontrast[1], "Mean")$estimate, 3), round(benchmark("project_star", scontrast[1], "ANCOVA")$estimate, 3)), "Native STAR diagnostics and primary/comparator outputs")
  rule("For each study, we cross", c(length(gps) * length(outcome), range(fold_seeds), length(records$actg175)), "Independent 38-fit seed, graph and prediction checks")
  rule("For ACTG, the common-fold ranges", c(unlist(lapply(acontrast, function(x) estimate_range("actg175", x))), 3, unlist(lapply(acontrast, function(x) estimate_range("actg175", x, TRUE))), round(aq["smd", "gbm"], 3), round(aq["ess", "gbm"], 1), aq["weight", "gbm"], round(aq["smd", "logit"], 3), round(aq["ess", "logit"], 1), aq["weight", "logit"], round(aq["loss", c("gbm", "logit")], 4), round(aq["brier", c("gbm", "logit")], 4), aq["unique", "gbm"], actg_n, round(aq["zero", "gbm"], 1)), "Fresh common-fold/split estimates plus native GBM/logit diagnostics")
  rule("For STAR, small-class estimates", c(estimate_range("project_star", scontrast[1]), estimate_range("project_star", scontrast[1], TRUE), estimate_range("project_star", scontrast[2]), estimate_range("project_star", scontrast[2], TRUE), round(range(sq["smd", ]), 3)), "Fresh STAR common-fold/split estimates and GPS balance")
  rule("The application grids use the analytic", c(actg_n, 175, star_n, 4000), "Retained frames and checked fit settings")
  rule("The 15 nuisance specifications share", c(15, fold_seeds[1], 20260925:20260927, 20261024, 20261028, 20260725, 2000, 6, range(fold_seeds), 19, 38), "Independent seed/profile checks of every saved fit", "specified_and_checked")
  rule("The recorded fits verify identical", 15, "Independent shared-fold/GPS/match/outcome checks")
  asupport <- support(actg); ssupport <- support(star)
  rule("For ACTG, intersections of arm-specific", c(1, 99, round(asupport[c("ZDV+ddI vs ZDV", "ZDV+zal vs ZDV", "ddI vs ZDV")], 3), round(ssupport[c("Small vs Regular", "Regular + aide vs Regular")], 3)), "Intersection of native OOF coordinate 1st-99th percentile ranges")
  rule("ACTG GBM has", c(aq["unique", "gbm"], actg_n, round(aq["zero", "gbm"], 2), aq["unique", "logit"], sq["unique", "logit"], sq["unique", "gbm"], round(sq["zero", ], 2)), "Native coordinate duplicates and cross-arm zero-distance fractions")
  rule("Changing the reference treatment", unlist(lapply(c(acontrast, "ZDV+zalvZDV+ddI"), ref_range)), "Fresh auxiliary ACTG reference-by-donor effect output")
  rule("Crossing four references", c(donor_order, nrow(full), round(primary_design$maximum_smd_after, 3), round(best$maximum_smd_after, 3), best$match_ratio, .15, unique(restricted$retained_n), actg_n, round(restricted$maximum_smd_after, 3), donor_order), "Fresh auxiliary ACTG design summaries; declared common probability threshold")
  rule("The kindergarten subset excludes", c(kindergarten_n - star_n, kindergarten_n, school_n), "Raw kindergarten assignment and retained STAR school identifiers")
  extract_blocks <- function(text, kind) {
    pattern <- paste0("(?s)\\\\begin\\{", kind, "\\}.*?\\\\end\\{", kind, "\\}")
    regmatches(text, gregexpr(pattern, text, perl = TRUE))[[1L]]
  }
  prose <- lapply(tex, function(text) {
    for (kind in c("CodeChunk", "table")) text <- gsub(paste0("(?s)\\\\begin\\{", kind, "\\}.*?\\\\end\\{", kind, "\\}"), "\n\n", text, perl = TRUE)
    strsplit(text, "\n[[:space:]]*\n", perl = TRUE)[[1L]]
  })
  used <- integer(length(rules))
  for (file in names(prose)) for (paragraph in prose[[file]]) {
    actual <- numbers(paragraph)
    if (!length(actual)) next
    hit <- which(vapply(rules, function(r) grepl(r$anchor, paragraph, fixed = TRUE), logical(1)))
    if (length(hit) != 1L) stop("Unmapped/ambiguous numeric paragraph in ", file, ": ", substr(paragraph, 1, 120))
    r <- rules[[hit]]; used[hit] <- used[hit] + 1L
    add(r$anchor, actual, r$values, r$source, r$kind, file)
  }
  if (any(used != 1L)) stop("A registered numeric paragraph is missing or duplicated: ", paste(vapply(rules[used != 1L], `[[`, character(1), "anchor"), collapse = "; "))

  # Inline table cells are checked in their printed row/column order.
  table_rows <- function(text, label) {
    blocks <- extract_blocks(text, "table"); block <- blocks[grepl(label, blocks, fixed = TRUE)]
    if (length(block) != 1L) stop("Expected one inline table: ", label)
    body <- sub("(?s).*?\\\\midrule(.*?)\\\\bottomrule.*", "\\1", block, perl = TRUE)
    lines <- strsplit(body, "\n", fixed = TRUE)[[1L]]; lines <- lines[grepl("&", lines, fixed = TRUE)]
    lapply(lines, function(line) strsplit(sub("\\\\\\\\.*$", "", line), "&", fixed = TRUE)[[1L]])
  }
  ar <- table_rows(tex$main, "tab:actg-all-pairs")
  fit <- records$actg175$logit_lm$fit
  contrasts <- names(fit$estimate)
  stopifnot(length(ar) == length(contrasts))
  for (i in seq_along(contrasts)) {
    expected <- c(fit$estimate[i], fit$ci_lower[i], fit$ci_upper[i])
    for (method in c("sGPSM", "ANCOVA")) expected <- c(expected, unlist(benchmark("actg175", contrasts[i], method)[c("estimate", "ci_lower", "ci_upper")]))
    add(paste("ACTG table", contrasts[i]), unlist(lapply(ar[[i]][-1], numbers)), round(expected, 2), "Primary fit and same-frame fresh comparator estimates/intervals", location = "main table")
  }
  sr <- table_rows(tex$main, "tab:star-results"); stopifnot(length(sr) == 3L)
  for (i in 1:3) {
    expected <- if (i == 1) records$project_star$logit_lm$fit$estimate[scontrast] else
      vapply(scontrast, function(x) benchmark("project_star", x, c("Mean", "ANCOVA")[i - 1])$estimate, numeric(1))
    add(paste("STAR table row", i), unlist(lapply(sr[[i]][-1], numbers)), round(expected, 3), "Primary fit and same-frame fresh comparators; points only", location = "main table")
  }
  dr <- table_rows(tex$supplement, "tab:actg-design-sensitivity")
  stopifnot(length(dr) == length(contrasts))
  for (i in seq_along(contrasts)) {
    z <- effects[effects$key == canon(contrasts[i]) & effects$support_rule == "Full sample", ]
    expected <- c(z$estimate[z$reference == "ZDV" & z$match_ratio == 1], z$estimate[z$reference == best$reference & z$match_ratio == best$match_ratio])
    add(paste("ACTG design table", contrasts[i]), unlist(lapply(dr[[i]][-1], numbers)), round(expected, 2), "Fresh auxiliary design effects", location = "supplement table")
  }
  # The two main captions and the auxiliary table's header/caption contain only
  # specified confidence level, unit exponent, study identifier and donor counts.
  for (file in names(tex)) for (block in extract_blocks(tex[[file]], "table")) {
    remainder <- sub("(?s)\\\\midrule.*?\\\\bottomrule", "", block, perl = TRUE)
    expected <- if (grepl("tab:actg-all-pairs", block, fixed = TRUE)) c(3, 175, 3, 95) else
      if (grepl("tab:star-results", block, fixed = TRUE)) numeric() else c(1, 4, 175, 3)
    add(paste("table header/caption", file, length(registry)), numbers(remainder), expected, "Specified display and design definitions", "specified_display", file)
  }
  code_outputs <- extract_blocks(tex$main, "CodeOutput")
  stopifnot(length(code_outputs) == 3L)
  kt <- known[known$gps_model == "logit" & known$outcome_model == "lm", ]
  add("Known-truth printed output", numbers(code_outputs[1]), as.vector(t(round(as.matrix(kt[c("estimate", "ci_lower", "ci_upper")]), 3))), "Retained known-truth primary results", location = "CodeOutput")
  add("ACTG printed balance", numbers(code_outputs[2]), round(c(maximum(actg, "After"), maximum(actg, "Before")), 3), "Native fitted-design balance", location = "CodeOutput")
  r <- actg$reuse_summary
  add("ACTG printed reuse", numbers(code_outputs[3]), as.vector(t(cbind(seq_len(nrow(r)), round(r$effective_sample_size, 1), r$maximum_reuse_weight))), "Native fitted-design reuse", location = "CodeOutput")
  # Text-only factual claims whose numeric part is not printed as digits.
  stopifnot(length(frames$actg175$covariates) == 16L,
    length(if (mode == "full") frames$project_star$covariates else frames$project_star$encoded_covariates) == 8L,
    all(aq["unique", c("logit", "gam")] == actg_n), all(aq["zero", c("logit", "gam")] == 0),
    sq["unique", "logit"] == sq["unique", "gam"], nrow(known) == 12L)
  result <- do.call(rbind, registry)
  write.csv(result, file.path(report_dir, "APPLICATION_CLAIM_REGISTRY.csv"), row.names = FALSE)
  write.csv(do.call(rbind, independent), file.path(report_dir, "APPLICATION_SHARED_PREDICTION_CHECKS.csv"), row.names = FALSE)
  write.csv(data.frame(path = inputs, md5 = unname(tools::md5sum(inputs))), file.path(report_dir, "APPLICATION_CLAIM_INPUTS.csv"), row.names = FALSE)
  stopifnot(identical(tex_hash, tools::md5sum(c(main_path, supp_path))))
  writeLines(c(paste0("mode=", mode), paste0("numeric_claim_groups=", nrow(result)),
    paste0("all_passed=", all(result$passed)), "No fits or diagnostic models were run.",
    "CodeInput execution is separately checked by stage_c_check_examples.R; this guard compares every printed CodeOutput with saved results.",
    "Clinical eligibility and approximately-week-20 facts are reviewed documentary claims, with source URLs in the registry.",
    "The known-truth DGP coefficients are specified model constants; n and truth/output summaries are checked against retained artifacts.",
    "Generated supplementary table bodies are produced directly by the presentation builder; all manually entered numeric paragraphs and inline tables are covered here."), file.path(report_dir, "APPLICATION_CLAIM_SCOPE.txt"))
  if (!all(result$passed)) stop("Application manuscript claim mismatch: ", paste(result$id[!result$passed], collapse = "; "), ". See APPLICATION_CLAIM_REGISTRY.csv.")
  invisible(result)
}
