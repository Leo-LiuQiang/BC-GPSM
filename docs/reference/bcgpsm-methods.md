# Methods for BC.GPSM fitted objects

Standard methods for the fitted object returned by
[`dr_gpsm()`](https://leo-liuqiang.github.io/BC-GPSM/reference/dr_gpsm.md).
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

  Confidence level. Fitted objects currently store the 95 percent
  intervals computed during fitting, so only `level = 0.95` is
  supported.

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
[`confint()`](https://rdrr.io/r/stats/confint.html) returns a two-column
matrix of confidence limits.
[`nobs()`](https://rdrr.io/r/stats/nobs.html) returns the number of
observations retained for analysis.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) returns
one row per contrast. [`summary()`](https://rdrr.io/r/base/summary.html)
returns an object of class `summary.bcgpsm`.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
`ggplot2` object. The print methods return their input invisibly.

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

fit <- dr_gpsm(
  data = dat, treatment = 1, treatment_ref = "A",
  covariate = 2:3, outcome = 4, folds = 2, nboot = 10
)
fit
#> BC.GPSM fitted object
#> Observations: 75
#> Treatments:  A, B, C
#> GPS reference: A
#>
#> Pairwise treatment contrasts (95% intervals):
#>  contrast estimate ci_lower ci_upper
#>       BvA   0.1633  -0.2285   0.5659
#>       CvA   0.7109   0.4143   1.0142
#>       CvB   0.5476   0.1014   1.0856
summary(fit)
#> BC.GPSM model summary
#>
#> Call:
#> dr_gpsm(data = dat, treatment = 1, treatment_ref = "A", covariate = 2:3,
#>     outcome = 4, folds = 2, nboot = 10)
#>
#> Analysis sample:
#>   Observations: 75
#>   Treatment arms: A = 25, B = 25, C = 25
#>   GPS reference: A
#>
#> Estimator settings:
#>   GPS / outcome models: logit / none
#>   Cross-fitting folds: 2
#>   Matching: gps, ratio = 1
#>   Multiplier bootstrap: 10 multinom draws
#>
#> Pairwise treatment contrasts:
#>  contrast estimate ci_lower ci_upper
#>       BvA   0.1633  -0.2285   0.5659
#>       CvA   0.7109   0.4143   1.0142
#>       CvB   0.5476   0.1014   1.0856
coef(fit)
#>       BvA       CvA       CvB
#> 0.1632776 0.7108803 0.5476027
confint(fit)
#>          2.5 %    97.5 %
#> BvA -0.2285488 0.5658907
#> CvA  0.4143444 1.0141927
#> CvB  0.1013974 1.0856251
plot(fit)

```
