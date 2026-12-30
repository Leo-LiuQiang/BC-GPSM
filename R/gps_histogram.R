#' Plot overlaid histograms of non-crossfitted diagnostic GPS
#'
#' @param data    Data frame returned by \code{gps_pre_process()} (must contain \code{gps_} columns)
#' @param bins    Number of histogram bins (default = 30)
#' @param palette Character vector of fill colors (recycled if shorter than the number of GPS columns)
#' @param alpha   Fill transparency (0-1, default = 0.4) for overlapping areas
#' @param eps     Small value to truncate probabilities (avoids Inf after logit; default = 1e-6)
#'
#' @return A ggplot object showing overlaid histograms and density curves of GPS distributions
#' @export
#'
#' @importFrom ggplot2 ggsave
#' @importFrom rlang .data
#' @importFrom ggplot2 aes after_stat
#'
#' @examples
#' set.seed(1)
#' n <- 75
#' dat <- data.frame(
#'   trt = factor(rep(c("A", "B", "C"), each = 25)),
#'   x1 = rnorm(n),
#'   x2 = runif(n)
#' )
#'
#' gps_dat <- gps_pre_process(
#'   data = dat,
#'   treatment = 1,
#'   treatment_ref = "A",
#'   covariate = 2:3,
#'   gps_model = "logit"
#' )
#'
#' gps_histogram(gps_dat, bins = 10)
gps_histogram <- function(data,
                          bins    = 30,
                          palette = NULL,
                          alpha   = 0.4,
                          eps     = 1e-6) {

  pkgs <- c("scales", "ggplot2", "rlang", "tibble")
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) stop("gps_histogram() requires: ", paste(miss, collapse=", "))

  gps_cols <- grep("^gps_", names(data), value = TRUE)
  if (length(gps_cols) < 2)
    stop("Need two or more gps_* columns to plot.")

  # Keep all treatment probabilities for each row together, in input order.
  prob <- as.vector(t(as.matrix(data[, gps_cols, drop = FALSE])))
  prob_clip <- pmin(pmax(prob, eps), 1 - eps)
  df_long <- tibble::tibble(
    level = rep(sub("^gps_", "", gps_cols), times = nrow(data)),
    prob = prob, prob_clip = prob_clip, logit_prob = stats::qlogis(prob_clip)
  )

  n_levels <- length(unique(df_long$level))
  if (is.null(palette))
    palette <- scales::hue_pal()(n_levels)
  if (length(palette) < n_levels)
    palette <- rep(palette, length.out = n_levels)

  p <- ggplot2::ggplot(
    df_long,
    ggplot2::aes(x = .data$logit_prob,
                 fill  = .data$level,
                 colour = .data$level)) +

    ggplot2::geom_histogram(
      bins      = bins,
      alpha     = alpha,
      position  = "identity",
      ggplot2::aes(y = ggplot2::after_stat(density))) +

    ggplot2::geom_density(
      fill        = NA,
      linewidth   = 0.9,
      linetype    = "dashed",
      adjust      = 1.2,
      show.legend = FALSE) +

    ggplot2::scale_fill_manual(values = palette, name = "Treatment") +
    ggplot2::scale_colour_manual(values = palette, guide = "none") +
    ggplot2::labs(
      x = "logit(gps)",
      y = "Density",
      title = "Distribution of Propensity Score by Treatments") +
    ggplot2::theme_bw()

  return(p)
}
