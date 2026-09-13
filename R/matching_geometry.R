# Coordinates whose Euclidean distances equal ridge-regularized Mahalanobis
# distances. For row vectors, the upper Cholesky factor must be transposed:
# t(U) %*% U = solve(S), so (x %*% t(U)) has squared norm x %*% solve(S) %*% t(x).
.bcgpsm_mahalanobis_coordinates <- function(x, ridge = 1e-8) {
  x <- as.matrix(x)
  S <- stats::cov(x)
  scale0 <- mean(diag(S))
  if (!is.finite(scale0) || scale0 <= 0) scale0 <- 1
  diag(S) <- diag(S) + ridge * scale0
  transform <- tryCatch(t(chol(solve(S))), error = function(e) NULL)
  if (is.null(transform)) {
    eig <- eigen(S, symmetric = TRUE)
    transform <- eig$vectors %*%
      diag(1 / sqrt(pmax(eig$values, ridge)), nrow = ncol(x)) %*%
      t(eig$vectors)
  }
  x %*% transform
}
