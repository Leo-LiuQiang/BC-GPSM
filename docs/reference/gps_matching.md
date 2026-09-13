# GPS- or Covariate-matching ATE estimator (numeric-column interface)

For cross-fitted estimation, use
[`dr_gpsm()`](https://leo-liuqiang.github.io/BC-GPSM/reference/dr_gpsm.md).
This lower-level function does not construct out-of-fold predictions.
Its stored-contribution bootstrap supplies nominal pointwise intervals;
see
[`dr_gpsm()`](https://leo-liuqiang.github.io/BC-GPSM/reference/dr_gpsm.md)
for inference scope. Equal-distance donors follow
[`RANN::nn2()`](https://jefferislab.github.io/RANN/reference/nn2.html)
and the supplied row order; exact ties need not be invariant to row
permutation.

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
  bootstrap_seed = 12345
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

## Value

A list with `estimate`, `ci_lower`, and `ci_upper`; optionally `tau` and
`psi` when `return_tau = TRUE`, and `design` when
`return_design = TRUE`. The design stores actual coordinates, donor
indices, distances, cross-arm reuse counts, and donor weights. Each
target-arm observation contributes itself once, plus cross-arm reuse
divided by M.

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
