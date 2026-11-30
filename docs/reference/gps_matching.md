# GPS- or Covariate-matching ATE estimator (numeric-column interface)

For cross-fitted estimation, use
[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md).
This lower-level function does not construct out-of-fold predictions.
Its stored-contribution bootstrap supplies nominal pointwise intervals;
see
[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
for inference scope.

## Usage

``` r
gps_matching(
  data,
  treatment,
  outcome,
  pred,
  contrast,
  nboot = NULL,
  match_on = c("gps", "covariates"),
  covariate = NULL,
  cov_distance = c("mahalanobis", "euclidean"),
  standardize = FALSE,
  ridge = 1e-08,
  match_ratio = 1L,
  return_tau = FALSE,
  do_boot = FALSE,
  boot_weight = c("exp", "multinom"),
  return_design = FALSE,
  bootstrap_seed = 12345,
  fold_id = NULL,
  coordinates = NULL,
  scale_coordinates = TRUE,
  ties = c("rann", "first")
)
```

## Arguments

- data:

  Data frame

- treatment:

  Column index of the treatment variable (factor)

- outcome:

  Column index of the outcome variable

- pred:

  pred K x n matrix of m_k(X) predictions aligned with rows of data

- contrast:

  C(K, 2) x K contrast matrix from build_contrast()

- nboot:

  Number of bootstrap replications (only used if do_boot=TRUE; can be
  NULL otherwise)

- match_on:

  'gps' (default) or 'covariates'

- covariate:

  Numeric vector of covariate column indices (required if
  match_on='covariates')

- cov_distance:

  'euclidean' or 'mahalanobis' (only for match_on='covariates')

- standardize:

  Logical; standardize covariate features before matching

- ridge:

  Small ridge for covariance in Mahalanobis whitening

- match_ratio:

  Integer \>= 1; number of matches per unit per target group

- return_tau:

  Logical; if TRUE, also return contrast contributions `tau` and
  treatment contributions `psi`.

- do_boot:

  Logical; FALSE by default. TRUE explicitly requests experimental
  nominal pointwise multiplier intervals and emits an inference warning.
  No nuisance model or donor graph is refitted; FALSE leaves ci\_\* as
  NA.

- boot_weight:

  Multiplier scheme: 'exp' (default) or 'multinom'.

- return_design:

  Logical; retain the actual matching coordinates, donor indices,
  distances, cross-arm reuse counts, and donor weights.

- bootstrap_seed:

  Nonnegative integer seed (default 12345); NULL continues the caller's
  stream. Caller RNG state is restored on return or error.

- fold_id:

  Optional integer fold labels, one per row of `data`. When supplied,
  donors are selected only from the recipient's own fold; every fold
  must contain at least `match_ratio` observations of every arm that has
  recipients in that fold. `NULL` (default) matches over the whole
  sample.

- coordinates:

  Optional numeric matrix of GPS matching coordinates with one row per
  row of `data`. `NULL` (default) reads the `loggps_*` columns. Used
  only when `match_on = "gps"`.

- scale_coordinates:

  Logical; standardize GPS coordinates before matching (default `TRUE`,
  the pre-0.2.0 behavior). The within-fold estimator of
  [`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
  uses `FALSE`.

- ties:

  `"rann"` (default) keeps
  [`RANN::nn2()`](https://jefferislab.github.io/RANN/reference/nn2.html)
  ordering among equal distances; `"first"` selects equal-distance
  donors by the lowest row index, which makes the selection independent
  of the search tree.

## Value

A list with `estimate`, `ci_lower`, and `ci_upper`; optionally `tau` and
`psi` when `return_tau = TRUE`, and `design` when
`return_design = TRUE`. The design stores actual coordinates, donor
indices, distances, cross-arm reuse counts, and donor weights. Each
target-arm observation contributes itself once, plus cross-arm reuse
divided by M.

## Details

By default donors come from the whole sample, GPS coordinates are
standardized, and equal-distance donors follow
[`RANN::nn2()`](https://jefferislab.github.io/RANN/reference/nn2.html)
and the supplied row order (the pre-0.2.0 behavior). Supplying `fold_id`
restricts every observation's donors to its own fold, as in the
within-fold estimator of
[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md).
`coordinates` supplies the matching coordinates directly,
`scale_coordinates = FALSE` matches on them unscaled, and
`ties = "first"` resolves equal distances by the lowest row index.

## Examples

``` r
set.seed(1)
n <- 75
dat <- data.frame(
  trt = factor(rep(c("A", "B", "C"), each = 25)),
  x1 = rnorm(n),
  x2 = runif(n)
)
dat$y <- 1 + 0.4 * (dat$trt == "B") + 0.8 * (dat$trt == "C") +
  dat$x1 + rnorm(n, sd = 0.5)

gps_dat <- gps_pre_process(
  dat,
  treatment = 1,
  treatment_ref = "A",
  covariate = 2:3,
  gps_model = "logit"
)
contrast <- build_contrast(levels(gps_dat$trt), ref = "A")
arm_means <- tapply(gps_dat$y, gps_dat$trt, mean)[levels(gps_dat$trt)]
pred <- matrix(rep(as.numeric(arm_means), each = nrow(gps_dat)),
  nrow = length(arm_means),
  byrow = TRUE
)

gps_matching(
  data = gps_dat,
  treatment = 1,
  outcome = 4,
  pred = pred,
  contrast = contrast,
  do_boot = FALSE
)
#> $estimate
#>       BvA       CvA       CvB 
#> 0.3063032 0.8779711 0.5716679 
#> 
#> $ci_lower
#> BvA CvA CvB 
#>  NA  NA  NA 
#> 
#> $ci_upper
#> BvA CvA CvB 
#>  NA  NA  NA 
#> 
```
