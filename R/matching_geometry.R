# Nearest M donors for each query with a deterministic tie rule: among donors at
# the same computed Euclidean distance, the lowest donor row comes first. This
# matches the "first candidate" convention of the methodological manuscript's
# reference code. RANN supplies a short sorted candidate list for every query;
# queries whose M-th distance is shared by every returned candidate may have
# more tied donors than were returned and are resolved by a full search.
.bcgpsm_nearest_first <- function(donor_coords, query_coords, M, extra = 10L) {
  donor_coords <- as.matrix(donor_coords)
  query_coords <- as.matrix(query_coords)
  n_c <- nrow(donor_coords)
  n_q <- nrow(query_coords)
  if (n_q == 0L) {
    return(list(index = matrix(integer(), 0L, M), distance = matrix(numeric(), 0L, M)))
  }
  k <- min(n_c, M + as.integer(extra))
  nn <- RANN::nn2(data = donor_coords, query = query_coords, k = k,
                  treetype = "kd", searchtype = "standard")
  idx <- matrix(nn$nn.idx, nrow = n_q, ncol = k)
  dst <- matrix(nn$nn.dists, nrow = n_q, ncol = k)

  # Order every row by (distance, donor row) and keep the first M entries.
  row <- rep(seq_len(n_q), times = k)
  ord <- order(row, as.vector(dst), as.vector(idx), method = "radix")
  keep <- matrix(ord, nrow = k)[seq_len(M), , drop = FALSE]
  index <- matrix(as.vector(idx)[keep], nrow = n_q, ncol = M, byrow = TRUE)
  distance <- matrix(as.vector(dst)[keep], nrow = n_q, ncol = M, byrow = TRUE)

  # Ties that may extend beyond the k returned candidates: full search.
  unresolved <- if (k < n_c) which(dst[, M] >= dst[, k]) else integer()
  for (r in unresolved) {
    d <- sqrt(colSums((t(donor_coords) - query_coords[r, ])^2))
    o <- order(d, seq_len(n_c), method = "radix")[seq_len(M)]
    index[r, ] <- o
    distance[r, ] <- d[o]
  }
  list(index = index, distance = distance)
}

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
