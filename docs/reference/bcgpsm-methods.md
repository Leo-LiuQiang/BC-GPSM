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
[`confint()`](https://rdrr.io/r/stats/confint.html) returns stored
experimental limits, and errors for point-only objects; it never
computes intervals implicitly. Point-only data frames contain only
contrast and estimate columns, and plots contain only points.
[`nobs()`](https://rdrr.io/r/stats/nobs.html) returns the number of
observations retained for analysis.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) returns
one row per contrast. [`summary()`](https://rdrr.io/r/base/summary.html)
returns an object of class `summary.bcgpsm`.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
`ggplot2` object. The print methods return their input invisibly. Legacy
saved objects with intervals remain readable and are labeled
experimental. Methods do not repeat the fit-time opt-in warning.
Intervals are nominal and pointwise; see
[`dr_gpsm()`](https://leo-liuqiang.github.io/BC-GPSM/reference/dr_gpsm.md)
for the unresolved pooled-estimator inference conditions.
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

fit <- dr_gpsm(
  data = dat, treatment = 1, treatment_ref = "A",
  covariate = 2:3, outcome = 4, outcome_model = 'lm'
)
fit
#> BC.GPSM fitted object
#> Observations: 75
#> Treatments:  A, B, C
#> GPS reference: A
#> 
#> Pairwise treatment contrasts (point estimates only):
#>  contrast estimate
#>       BvA   0.5155
#>       CvA   0.8850
#>       CvB   0.3695
#> 
#> Point estimates only; experimental multiplier inference was not requested.
summary(fit)
#> BC.GPSM model summary
#> 
#> Call:
#> dr_gpsm(data = dat, treatment = 1, treatment_ref = "A", covariate = 2:3, 
#>     outcome = 4, outcome_model = "lm")
#> 
#> Analysis sample:
#>   Observations: 75
#>   Treatment arms: A = 25, B = 25, C = 25
#>   GPS reference: A
#> 
#> Estimator settings:
#>   GPS / outcome models: logit / lm
#>   Cross-fitting folds: 5
#>   Matching: gps, ratio = 1
#>   Inference: none (point estimates only)
#> 
#> Pairwise treatment contrasts:
#>  contrast estimate
#>       BvA   0.5155
#>       CvA   0.8850
#>       CvB   0.3695
#> 
#> Point estimates only; experimental multiplier inference was not requested.
coef(fit)
#>       BvA       CvA       CvB 
#> 0.5154682 0.8850127 0.3695445 
# confint(fit) errors because no experimental intervals were requested.
plot(fit)

```
