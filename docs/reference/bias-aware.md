# Bias-aware intervals for the within-fold estimator

Widen the fold-centered multiplier intervals of
[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
or
[`BC.GPSM.binary()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.binary.md)
by a stated bound on the bias that matching can leave. The
methodological manuscript bounds that bias, for treatment \\u\\ in fold
\\b\\, by the product of a smoothness constant and the observable
average match distance \\H\_{u,b}\\. `bias_distance()` computes the
fold-size-weighted distances; `bias_aware_interval()` adds the radius
\\r\_{t,s} = \Delta D\_{t,s} / h_0^\gamma + 2c\\ to both ends of each interval;
and `bias_aware_grid()` evaluates a grid of \\\Delta\\ and \\c\\
expressed as fractions of the outcome's standard deviation.

## Usage

``` r
bias_distance(object, gamma = 1)

bias_aware_interval(
  object,
  residual_change,
  approximation_error = 0,
  h0 = 1,
  gamma = 1
)

bias_aware_grid(
  object,
  residual_change_sd = c(0, 0.05, 0.1),
  approximation_error_sd = c(0, 0.01, 0.025),
  outcome_scale = NULL,
  h0 = 1,
  gamma = 1
)
```

## Arguments

- object:

  A fitted `bcgpsm` object from
  [`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
  or
  [`BC.GPSM.binary()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.binary.md).

- gamma:

  Exponent \\\gamma \in (0, 1\]\\ of the distance (default 1).

- residual_change:

  Nonnegative bound \\\Delta\\ on the change of the conditional mean
  residual over a log-ratio distance of `h0`.

- approximation_error:

  Nonnegative bound \\c\\ on the error that can remain with exact
  matches (default 0).

- h0:

  Positive distance scale for `residual_change` (default 1).

- residual_change_sd, approximation_error_sd:

  Grid values of \\\Delta\\ and \\c\\ as multiples of `outcome_scale`.

- outcome_scale:

  Outcome scale \\s_Y\\; `NULL` (default) uses the standard deviation of
  the retained outcome.

## Value

`bias_distance()` returns a list with the contrast distances
(`contrast`), arm distances (`arm`), the fold-by-arm distances
(`arm_fold`), the fold weights (`fold_weight`), and `gamma`.
`bias_aware_interval()` returns a data frame with one row per contrast:
the estimate, the multiplier limits (`standard_lower`,
`standard_upper`), `bias_distance`, `radius`, and the widened limits
(`lower`, `upper`). `bias_aware_grid()` stacks these rows for every grid
point, adding the grid values and the actual `residual_change` and
`approximation_error`.

## Details

For each fold \\b\\ and target treatment \\u\\, \\H\_{u,b} = n_b^{-1}
\sum\_{i \in I_b: T_i \ne u} M^{-1} \sum\_{j} \\\hat V_b(X_i) - \hat
V_b(X_j)\\^\gamma\\, the average distance between each recipient and its
matched donors on the unscaled log-ratio coordinates. Observations
already receiving \\u\\ contribute zero. The arm distance is \\\sum_b
(n_b / n) H\_{u,b}\\, and a contrast's distance \\D\_{t,s}\\ adds the
distances of its two arms.

`residual_change` (\\\Delta\\) bounds how much the conditional mean of
the outcome-model residual can change between units whose log-ratio
coordinates are `h0` apart, and `approximation_error` (\\c\\) bounds the
error that can remain even with exact matches. Between units a distance
\\d\\ apart the change is at most \\\Delta (d / h_0)^\gamma\\, so the
smoothness constant is \\\Delta / h_0^\gamma\\. Both bounds are on the
outcome scale (the risk scale for binary outcomes, where the intervals
concern the risk difference). The interval is valid when both bounds
hold; they
are assumptions of a sensitivity analysis, not quantities the data
estimate. With both set to zero the multiplier interval is returned
unchanged. The manuscript's sensitivity grid uses \\\Delta / s_Y \in
\\0, 0.05, 0.10\\\\ and \\c / s_Y \in \\0, 0.01, 0.025\\\\, with \\s_Y\\
the outcome's standard deviation and \\\gamma = h_0 = 1\\; these are the
defaults of `bias_aware_grid()`.

These functions require a fit with `matching_scope = "fold"` and
`match_on = "gps"`, whose distances are measured on the unscaled
log-ratio coordinates. Interval functions also require stored intervals
(`inference = "multiplier"`).

## References

Zhang, M., Liu, Q. and Liu, Y. (2026). Bias-corrected generalized
propensity score matching with multiple treatment groups. Unpublished
manuscript.

## Examples

``` r
set.seed(1)
n <- 150
dat <- data.frame(
  trt = factor(rep(c("A", "B", "C"), each = 50)),
  x1 = rnorm(n),
  x2 = runif(n)
)
dat$y <- 1 + 0.4 * (dat$trt == "B") + 0.8 * (dat$trt == "C") +
  dat$x1 + rnorm(n, sd = 0.5)
fit <- BC.GPSM(dat, treatment = 1, treatment_ref = "A", covariate = 2:3,
               outcome = 4, outcome_model = "lm", nboot = 199)
bias_distance(fit)$contrast
#>       BvA       CvA       CvB 
#> 0.2317695 0.2828371 0.2689066 
bias_aware_interval(fit, residual_change = 0.1 * sd(dat$y))
#>   contrast  estimate standard_lower standard_upper bias_distance     radius
#> 1      BvA 0.4380509     0.14583246      0.7051474     0.2317695 0.02549949
#> 2      CvA 0.7278399     0.46367997      0.9767126     0.2828371 0.03111800
#> 3      CvB 0.2897890     0.06006945      0.5259639     0.2689066 0.02958535
#>       lower     upper
#> 1 0.1203330 0.7306469
#> 2 0.4325620 1.0078306
#> 3 0.0304841 0.5555493
head(bias_aware_grid(fit))
#>   residual_change_sd approximation_error_sd residual_change approximation_error
#> 1               0.00                      0      0.00000000                   0
#> 2               0.00                      0      0.00000000                   0
#> 3               0.00                      0      0.00000000                   0
#> 4               0.05                      0      0.05501047                   0
#> 5               0.05                      0      0.05501047                   0
#> 6               0.05                      0      0.05501047                   0
#>   contrast  estimate standard_lower standard_upper bias_distance     radius
#> 1      BvA 0.4380509     0.14583246      0.7051474     0.2317695 0.00000000
#> 2      CvA 0.7278399     0.46367997      0.9767126     0.2828371 0.00000000
#> 3      CvB 0.2897890     0.06006945      0.5259639     0.2689066 0.00000000
#> 4      BvA 0.4380509     0.14583246      0.7051474     0.2317695 0.01274975
#> 5      CvA 0.7278399     0.46367997      0.9767126     0.2828371 0.01555900
#> 6      CvB 0.2897890     0.06006945      0.5259639     0.2689066 0.01479268
#>        lower     upper
#> 1 0.14583246 0.7051474
#> 2 0.46367997 0.9767126
#> 3 0.06006945 0.5259639
#> 4 0.13308271 0.7178972
#> 5 0.44812097 0.9922716
#> 6 0.04527678 0.5407566
```
