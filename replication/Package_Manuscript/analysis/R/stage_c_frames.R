stage_c_application_frame <- function(dataset, analysis) {
  raw <- readRDS(file.path(analysis, "data", "raw", paste0(dataset, ".rds")))
  if (dataset == "actg175") {
    covariates <- c("age", "wtkg", "race", "gender", "hemo", "homo", "drugs", "karnof",
                    "symptom", "oprior", "z30", "preanti", "str2", "strat", "cd40", "cd80")
    data <- data.frame(treatment = factor(raw$arms, levels = 0:3,
                         labels = c("ZDV", "ZDV+ddI", "ZDV+zal", "ddI")),
                       outcome = raw$cd420 - raw$cd40, raw[, covariates, drop = FALSE], check.names = FALSE)
    data <- droplevels(data[stats::complete.cases(data), , drop = FALSE])
    return(list(data = data, covariates = covariates, reference = "ZDV", covariate_set = "expanded16"))
  }
  stopifnot(dataset == "project_star")
  raw$ethnicity3 <- factor(ifelse(as.character(raw$ethnicity) %in% c("cauc", "afam"),
                                as.character(raw$ethnicity), "other"), levels = c("cauc", "afam", "other"))
  original <- c("gender", "ethnicity3", "birth", "lunchk", "schoolk")
  frame <- data.frame(treatment = factor(as.character(raw$stark),
                       levels = c("regular", "small", "regular+aide"), labels = c("Regular", "Small", "Regular + aide")),
                     raw_score = raw$readk + raw$mathk, raw[, original, drop = FALSE], check.names = FALSE)
  frame$birth <- as.numeric(frame$birth)
  frame <- droplevels(frame[stats::complete.cases(frame), , drop = FALSE])
  frame$treatment <- stats::relevel(frame$treatment, ref = "Regular")
  center <- mean(frame$raw_score); scale <- stats::sd(frame$raw_score)
  frame$outcome <- (frame$raw_score - center) / scale
  x <- stats::model.matrix(stats::reformulate(original), data = frame)
  x <- x[, colnames(x) != "(Intercept)", drop = FALSE]
  colnames(x) <- make.names(colnames(x), unique = TRUE)
  data <- data.frame(treatment = frame$treatment, outcome = frame$outcome, x, check.names = FALSE)
  list(data = data, covariates = colnames(x), encoded_covariates = colnames(x),
       original_covariates = original, score_center = center, score_scale = scale, reference = "Regular")
}
