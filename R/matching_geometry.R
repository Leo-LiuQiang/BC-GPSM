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

.bcgpsm_coordinate_health <- function(x) {
  sd <- apply(x, 2L, stats::sd)
  magnitude <- apply(abs(x), 2L, max)
  data.frame(coordinate = colnames(x), sd = unname(sd),
             zero_variance = unname(sd == 0),
             near_constant = unname(sd > 0 & sd <= sqrt(.Machine$double.eps) * pmax(1, magnitude)))
}

.bcgpsm_geometry_summary <- function(coordinates, treatment, distances, weights) {
  do.call(rbind, lapply(levels(treatment), function(t) {
    z <- coordinates[treatment == t, , drop = FALSE]
    repeated <- duplicated(z) | duplicated(z, fromLast = TRUE)
    w <- weights[t, treatment == t]
    ess <- sum(w)^2 / sum(w^2)
    duplicate_fraction <- mean(repeated)
    share <- max(w) / sum(w)
    data.frame(target = t, duplicate_donor_coordinate_fraction = duplicate_fraction,
               zero_cross_arm_distance_fraction = mean(distances[[t]][treatment != t, , drop = FALSE] == 0),
               largest_donor_weight_share = share, effective_sample_size_fraction = ess / length(w),
               high_duplicate_coordinates = duplicate_fraction >= 0.25,
               high_concentration = (length(w) >= 10L && share >= 0.50) || ess / length(w) <= 0.10)
  }))
}

# The estimator and the legacy balance plot transform the same input features
# but can use different matching blocks and rules for ties.
.bcgpsm_transform_coordinates <- function(x, standardize, distance = "euclidean", ridge = 1e-8) {
  if (isTRUE(standardize)) {
    x <- scale(x)
    x[is.na(x)] <- 0
  }
  if (distance == "mahalanobis") {
    x <- .bcgpsm_mahalanobis_coordinates(x, ridge = ridge)
  }
  x
}

# Return indices in the full analysis data, even when matching within a fold.
.bcgpsm_find_donors <- function(coordinates, donors, recipients, M, ties) {
  candidates <- coordinates[donors, , drop = FALSE]
  queries <- coordinates[recipients, , drop = FALSE]
  if (ties == "first") {
    nearest <- .bcgpsm_nearest_first(candidates, queries, M)
    index <- nearest$index
    distance <- nearest$distance
  } else {
    nearest <- RANN::nn2(data = candidates, query = queries, k = M,
                         treetype = "kd", searchtype = "priority")
    index <- nearest$nn.idx
    distance <- nearest$nn.dists
  }
  list(index = matrix(donors[as.vector(index)], nrow = length(recipients), ncol = M),
       distance = distance)
}
