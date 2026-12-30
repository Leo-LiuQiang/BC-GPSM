test_that("gps_histogram returns a ggplot object for valid GPS columns", {
  dat <- data.frame(
    gps_A = c(0.20, 0.35, 0.40, 0.25, 0.30),
    gps_B = c(0.50, 0.40, 0.30, 0.45, 0.35),
    gps_C = c(0.30, 0.25, 0.30, 0.30, 0.35)
  )

  plot <- gps_histogram(dat, bins = 5)

  expect_s3_class(plot, "ggplot")
  expect_equal(plot$labels$x, "logit(gps)")
})

test_that("gps_histogram requires at least two GPS columns", {
  expect_error(gps_histogram(data.frame(gps_A = c(0.2, 0.3))), "two or more")
})

test_that("gps_histogram preserves row and treatment order when clipping probabilities", {
  dat <- data.frame(gps_C = c(0, 0.3), id = 2:1, gps_A = c(1, 0.6),
                    gps_B = c(0, 0.1), row.names = c("second", "first"))
  plotted <- gps_histogram(dat, eps = 0.01)$data
  expect_s3_class(plotted, "tbl_df")
  clipped <- c(0.01, 0.99, 0.01, 0.3, 0.6, 0.1)
  expect_identical(plotted$level, rep(c("C", "A", "B"), 2L))
  expect_identical(plotted$prob, c(0, 1, 0, 0.3, 0.6, 0.1))
  expect_identical(plotted$prob_clip, clipped)
  expect_identical(plotted$logit_prob, stats::qlogis(clipped))
})
