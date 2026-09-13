args <- commandArgs(TRUE)
if (length(args)) .libPaths(c(normalizePath(args[1]), .libPaths()))
library(BC.GPSM)
dat <- data.frame(trt = factor(rep(c("A", "B"), each = 3)),
                  y = c(2, 8, 5, 4, 10, 7), loggps_B = c(0, 0, 2, 0, 1, 2))
predictions <- rbind(A = c(1, 3, 2, 4, 0, 2), B = c(0, 2, 4, 1, 5, 3))
fit <- gps_matching(dat, 1, 2, predictions, build_contrast(c("A", "B"), "A"),
                    match_ratio = 3, return_tau = TRUE, return_design = TRUE)
imputed <- rbind(A = c(2, 8, 5, 7, 3, 5), B = c(4, 6, 8, 4, 10, 7))
stopifnot(identical(unname(rowMeans(fit$psi)), c(5, 6.5)),
          identical(unname(rowMeans(imputed)), c(5, 6.5)),
          identical(unname(fit$estimate), 1.5))
print(dat); print(predictions); print(fit$design$matches)
print(imputed); print(fit$psi); print(fit$design$weights)
print(rowMeans(imputed)); print(rowMeans(fit$psi)); print(fit$tau)
cat("Exact conditional multiplier SD:", sqrt(447.5) / 6, "\n")
cat("Own outcomes remain Y=(2,8,5) in arm A and Y=(4,10,7) in arm B, despite M=3 and coordinate ties.\n")
print(sessionInfo())
