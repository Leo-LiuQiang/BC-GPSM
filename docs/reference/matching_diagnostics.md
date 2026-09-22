# Summarize diagnostics from the fitted matching design

Computes overlap, balance, match-distance, and donor-reuse summaries
using
[`matching_design()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_design.md).
It does not refit nuisances or rematch observations.

## Usage

``` r
matching_diagnostics(object)
```

## Arguments

- object:

  A fitted `bcgpsm` object with a retained design.

## Value

A list of data frames: `balance_pairwise`, `balance_max`,
`probability_summary`, `overlap_coordinates`, `match_distance_summary`,
and `reuse_summary`, `target_balance`, `multiplier`,
`coordinate_summary`, and `geometry_summary`. Pairwise balance compares
each pair of treatment-arm covariate means before matching and the two
donor-weighted means after matching. Both use the same pre-match pooled
within-arm standard deviation. Factor covariates are expanded by
[`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html). Zero
pooled variation gives zero SMD when the mean difference is zero, and
infinite SMD otherwise.

## Details

`target_balance` compares each unweighted or donor-weighted treatment
arm with the same unweighted pooled-target mean. All arms and both
stages use the pooled-target sample standard deviation before matching.
This differs from the pairwise within-arm denominator. Normalized
weights do not imply representativeness of the target population.

`multiplier$conditional_sd` is exactly \\\sqrt{\sum_i (g_i-\bar
g)^2}/n\\ for a stored contrast's contributions \\g_i\\, for both
exponential and multinomial centered weights. It is conditional
variation of frozen contributions, not a validated sampling standard
error; it is available without requesting experimental intervals.

A coordinate is flagged near-constant when its positive sample SD is at
most `sqrt(.Machine$double.eps) * max(1, max(abs(x)))`; nonzero scaling
is unchanged. Geometry flags use a duplicate donor-coordinate fraction
of at least 25 percent, a largest donor weight share of at least 50
percent with at least 10 donors, or ESS divided by donor count at most
10 percent. These operational flags are not statistical decision rules.
Coordinate duplication and zero cross-arm distance summaries do not
enumerate every equal-distance tie. RANN's existing row-order-dependent
tie selection is unchanged; a lack of warnings does not establish
permutation stability or sufficient overlap.

Donor weights include each target-arm observation once, plus cross-arm
reuse divided by the donor count. Thus these summaries also apply when
more than one donor is requested. The effective sample size is the
squared sum of weights divided by their squared sum. Balance describes
the donor design; it does not incorporate outcome-model adjustment or
establish causal validity. Practical overlap diagnostics do not verify a
uniform positivity assumption.

## Examples

``` r
set.seed(1)
dat <- data.frame(trt = factor(rep(c("A", "B", "C"), each = 25)),
                  x = rnorm(75), y = rnorm(75))
fit <- BC.GPSM(dat, treatment = 1, treatment_ref = "A", covariate = 2,
               outcome = 3, outcome_model = "lm", boot_weight = "exp",
               nboot = 20)
design <- matching_design(fit)
head(design$fold_id)
#> [1] 5 5 2 5 5 2
matching_diagnostics(fit)$reuse_summary
#>   target donors total_weight maximum_reuse_weight q95_reuse_weight
#> 1      A     25           75                    7              6.8
#> 2      B     25           75                   10              6.6
#> 3      C     25           75                   10              7.0
#>   q99_reuse_weight effective_sample_size top_one_percent_weight_share
#> 1             7.00              18.44262                   0.09333333
#> 2             9.28              16.69139                   0.13333333
#> 3             9.28              16.49560                   0.13333333
matching_diagnostics(fit)$balance_max
#>   covariate sample   abs_smd
#> 1         x  After 0.1772336
#> 2         x Before 0.1629802
```
