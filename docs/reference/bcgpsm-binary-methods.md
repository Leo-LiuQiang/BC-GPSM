# Methods for BC.GPSM binary-outcome fits

Methods for objects returned by
[`BC.GPSM.binary()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.binary.md).
These objects also inherit from `bcgpsm`, so
[`nobs()`](https://rdrr.io/r/stats/nobs.html),
[`matching_design()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_design.md),
and
[`matching_diagnostics()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_diagnostics.md)
apply unchanged. The methods below report the treatment-specific
marginal risks and the risk difference (RD), risk ratio (RR), and
marginal odds ratio (OR) for either estimator.

## Usage

``` r
# S3 method for class 'bcgpsm_binary'
coef(object, scale = c("RD", "RR", "OR", "risk"), estimator = NULL, ...)

# S3 method for class 'bcgpsm_binary'
confint(
  object,
  parm,
  level = 0.95,
  scale = c("RD", "RR", "OR", "risk"),
  estimator = NULL,
  ...
)

# S3 method for class 'bcgpsm_binary'
as.data.frame(x, row.names = NULL, optional = FALSE, ...)

# S3 method for class 'bcgpsm_binary'
print(x, digits = max(3L, getOption("digits") - 3L), ...)

# S3 method for class 'bcgpsm_binary'
summary(object, ...)

# S3 method for class 'summary.bcgpsm_binary'
print(x, digits = max(3L, getOption("digits") - 3L), ...)

# S3 method for class 'bcgpsm_binary'
plot(
  x,
  ...,
  scale = c("OR", "RR", "RD", "risk"),
  estimator = NULL,
  xlab = NULL,
  main = "BC.GPSM binary-outcome estimates"
)
```

## Arguments

- scale:

  Effect scale: `"RD"`, `"RR"`, `"OR"`, or `"risk"` (the
  treatment-specific marginal risks).

- estimator:

  `"bias_corrected"` or `"targeted"`; `NULL` (default) uses the primary
  estimator chosen at fitting time. For
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), `NULL` shows
  every available estimator.

- ...:

  Currently ignored.

- parm:

  Optional contrast (or treatment, for `scale = "risk"`) names or
  integer positions to retain.

- level:

  Confidence level. Only the intervals stored at fitting time are
  available, so `level` must equal the fitted `level` (0.95 by default).

- x, object:

  A fitted `bcgpsm_binary` object.

- row.names, optional:

  Arguments passed by the
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html)
  generic.

- digits:

  Number of significant digits used for printing.

- xlab:

  Axis label; `NULL` chooses one from `scale`.

- main:

  Plot title.

## Value

[`coef()`](https://rdrr.io/r/stats/coef.html) returns a named numeric
vector on the requested scale; undefined ratios are `NA`.
[`confint()`](https://rdrr.io/r/stats/confint.html) returns the stored
interval limits and errors when no intervals were requested; it never
computes intervals implicitly. RR and OR limits are exponentiated
log-scale limits.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) returns
one row per estimator, scale and parameter, with estimates, standard
errors (`se`, on the scale given by `se_scale`), interval limits,
boundary status, and, for multiplier intervals, the fraction of draws
for which a log ratio was undefined.
[`summary()`](https://rdrr.io/r/base/summary.html) returns an object of
class `summary.bcgpsm_binary`, including event counts, training-fold
event counts, learner notes, and the fitted fluctuation parameters.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
`ggplot2` forest plot; RR and OR use a logarithmic axis with a reference
line at 1. Print methods return their input invisibly.

## Examples

``` r
set.seed(2)
n <- 120
dat <- data.frame(trt = factor(rep(c("A", "B"), each = 60)),
                  x1 = rnorm(n), x2 = rbinom(n, 1, 0.5))
dat$y <- rbinom(n, 1, plogis(-0.4 + 0.8 * (dat$trt == "B") + 0.6 * dat$x1))
fit <- BC.GPSM.binary(dat, treatment = 1, treatment_ref = "A",
                      covariate = 2:3, outcome = 4,
                      outcome_model = "logit", folds = 2)
summary(fit)
#> BC.GPSM binary-outcome summary
#> 
#> Call:
#> BC.GPSM.binary(data = dat, treatment = 1, treatment_ref = "A", 
#>     covariate = 2:3, outcome = 4, outcome_model = "logit", folds = 2)
#> 
#> Analysis sample:
#>   Observations: 120
#>   Events / arm size: A 21/60, B 33/60
#>   Crude risks: A 0.3500, B 0.5500
#>   Fewest training-fold events / non-events in an arm: 6 / 9
#> 
#> Estimator settings:
#>   GPS / outcome models: logit / logit
#>   Folds: 2 (random); matching: gps, ratio = 1, within evaluation folds
#>   Log-ratio reference: B
#>   Primary estimator: bias_corrected
#>   Inference: multiplier (999 exp draws), level 0.95
#> 
#> Targeted fluctuation (logit-scale intercept per arm):
#>  treatment epsilon    status
#>          A  0.2423 converged
#>          B -0.2240 converged
#> 
#> Estimates:
#>       estimator scale parameter estimate      se  ci_lower ci_upper status
#>  bias_corrected  risk         A   0.3675 0.07260  0.191597   0.4951     ok
#>  bias_corrected  risk         B   0.5644 0.08178  0.410189   0.7230     ok
#>  bias_corrected    RD       BvA   0.1969 0.10519 -0.006225   0.4152     ok
#>  bias_corrected    RR       BvA   1.5358 0.23605  0.893940   2.5010     ok
#>  bias_corrected    OR       BvA   2.2301 0.43884  0.889718   5.4560     ok
#>        targeted  risk         A   0.3666 0.07055  0.204044   0.4973     ok
#>        targeted  risk         B   0.5653 0.08148  0.405927   0.7236     ok
#>        targeted    RD       BvA   0.1987 0.10387 -0.001971   0.4125     ok
#>        targeted    RR       BvA   1.5421 0.23201  0.901795   2.4559     ok
#>        targeted    OR       BvA   2.2470 0.43331  0.876275   5.3837     ok
#> 
#> Standard errors are on the identity scale for risks and RD and on the log scale for RR and OR.
#> Fold-centered multiplier intervals for the within-fold estimator (log scale for RR and OR); valid when the remaining matching bias is negligible.
coef(fit, scale = "RR")
#>      BvA 
#> 1.535829 
as.data.frame(fit)
#>         estimator scale parameter  estimate         se se_scale     ci_lower
#> 1  bias_corrected  risk         A 0.3674850 0.07259952 identity  0.191597093
#> 2  bias_corrected  risk         B 0.5643943 0.08177531 identity  0.410189280
#> 3  bias_corrected    RD       BvA 0.1969092 0.10519442 identity -0.006225037
#> 4  bias_corrected    RR       BvA 1.5358292 0.23605388      log  0.893939515
#> 5  bias_corrected    OR       BvA 2.2300785 0.43883898      log  0.889718082
#> 6        targeted  risk         A 0.3665502 0.07054997 identity  0.204043690
#> 7        targeted  risk         B 0.5652662 0.08148393 identity  0.405927401
#> 8        targeted    RD       BvA 0.1987160 0.10386929 identity -0.001970983
#> 9        targeted    RR       BvA 1.5421249 0.23200806      log  0.901795037
#> 10       targeted    OR       BvA 2.2470273 0.43330964      log  0.876275179
#>     ci_upper status invalid_draw_fraction
#> 1  0.4950953     ok                     0
#> 2  0.7229714     ok                     0
#> 3  0.4152310     ok                     0
#> 4  2.5010105     ok                     0
#> 5  5.4559752     ok                     0
#> 6  0.4973185     ok                     0
#> 7  0.7236123     ok                     0
#> 8  0.4125270     ok                     0
#> 9  2.4559056     ok                     0
#> 10 5.3837480     ok                     0
plot(fit, scale = "OR")
```
