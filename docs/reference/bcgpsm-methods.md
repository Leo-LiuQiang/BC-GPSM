# Methods for BC.GPSM fitted objects

Standard methods for the fitted object returned by
[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md).
The object remains a list with the backward-compatible components
`estimate`, `ci_lower`, and `ci_upper`, while its `bcgpsm` class
supplies concise printing, a structured summary, coefficient and
confidence-interval extraction, and a treatment-contrast forest plot.

## Usage

``` r
# S3 method for class 'bcgpsm'
print(x, digits = max(3L, getOption("digits") - 3L), ...)

# S3 method for class 'bcgpsm'
summary(object, ...)

# S3 method for class 'summary.bcgpsm'
print(x, digits = max(3L, getOption("digits") - 3L), ...)

# S3 method for class 'bcgpsm'
coef(object, ...)

# S3 method for class 'bcgpsm'
confint(object, parm, level = 0.95, ...)

# S3 method for class 'bcgpsm'
nobs(object, ...)

# S3 method for class 'bcgpsm'
as.data.frame(x, row.names = NULL, optional = FALSE, ...)

# S3 method for class 'bcgpsm'
plot(
  x,
  ...,
  xlab = "Estimated pairwise treatment effect",
  main = "BC.GPSM treatment contrasts",
  zero_line = TRUE
)
```

## Arguments

- x, object:

  A fitted `bcgpsm` object.

- digits:

  Number of significant digits used for printing.

- ...:

  Additional arguments. They are currently ignored by these methods.

- parm:

  Optional contrast names or integer positions to retain.

- level:

  Confidence level. Fitted objects store the intervals computed during
  fitting, so `level` must equal the fitted `level` (0.95 by default);
  refit with another `level` to change it.

- row.names, optional:

  Arguments passed by the
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html)
  generic.

- xlab:

  Label for the treatment-effect axis.

- main:

  Plot title.

- zero_line:

  Logical; draw a reference line at zero.

## Value

[`coef()`](https://rdrr.io/r/stats/coef.html) returns the named pairwise
treatment-effect estimates.
[`confint()`](https://rdrr.io/r/stats/confint.html) returns the stored
interval limits, and errors for point-only objects; it never computes
intervals implicitly. Point-only data frames contain only contrast and
estimate columns, and plots contain only points.
[`nobs()`](https://rdrr.io/r/stats/nobs.html) returns the number of
observations retained for analysis.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) returns
one row per contrast. [`summary()`](https://rdrr.io/r/base/summary.html)
returns an object of class `summary.bcgpsm`.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
`ggplot2` object. The print methods return their input invisibly.
Intervals of the within-fold estimator are fold-centered multiplier
intervals; those of pooled matching, and of objects saved before 0.2.0,
are labeled experimental. See
[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
for their scope and
[`bias_aware_interval()`](https://leo-liuqiang.github.io/BC-GPSM/reference/bias-aware.md)
for bias-aware widening.
[`matching_design()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_design.md)
and
[`matching_diagnostics()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_diagnostics.md)
expose the fitted design and its diagnostics.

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

fit <- BC.GPSM(
  data = dat, treatment = 1, treatment_ref = "A",
  covariate = 2:3, outcome = 4, outcome_model = 'lm', nboot = 199
)
fit
#> BC.GPSM fitted object
#> Observations: 75
#> Treatments:  A, B, C
#> Contrast reference: A
#> Log-ratio reference: C
#> Matching: within each of 2 cross-fitting folds
#> 
#> Pairwise treatment contrasts (fold-centered multiplier 95% intervals):
#>  contrast estimate ci_lower ci_upper
#>       BvA   0.5544  0.17892   0.8909
#>       CvA   0.8631  0.56990   1.1636
#>       CvB   0.3088  0.04011   0.6895
#> 
#> Fold-centered multiplier intervals for the within-fold estimator; valid when the remaining matching bias is negligible. bias_aware_interval() widens them for a stated bias bound.
summary(fit)
#> BC.GPSM model summary
#> 
#> Call:
#> BC.GPSM(data = dat, treatment = 1, treatment_ref = "A", covariate = 2:3, 
#>     outcome = 4, outcome_model = "lm", nboot = 199)
#> 
#> Analysis sample:
#>   Observations: 75
#>   Treatment arms: A = 25, B = 25, C = 25
#>   Contrast reference: A
#> 
#> Estimator settings:
#>   GPS / outcome models: logit / lm
#>   Cross-fitting folds: 2 (random)
#>   Matching: gps, ratio = 1, within evaluation folds
#>   Log-ratio reference: C
#>   Fold-centered multiplier bootstrap: 199 exp draws, level 0.95
#> 
#> Pairwise treatment contrasts:
#>  contrast estimate ci_lower ci_upper
#>       BvA   0.5544  0.17892   0.8909
#>       CvA   0.8631  0.56990   1.1636
#>       CvB   0.3088  0.04011   0.6895
#> 
#> Fold-centered multiplier intervals for the within-fold estimator; valid when the remaining matching bias is negligible. bias_aware_interval() widens them for a stated bias bound.
coef(fit)
#>       BvA       CvA       CvB 
#> 0.5543520 0.8631363 0.3087843 
confint(fit)
#>          2.5 %    97.5 %
#> BvA 0.17892198 0.8908971
#> CvA 0.56989696 1.1636334
#> CvB 0.04010944 0.6894601
plot(fit)

```
