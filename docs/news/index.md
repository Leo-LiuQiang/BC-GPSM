# Changelog

## BC.GPSM (development version)

- [`dr_gpsm()`](https://leo-liuqiang.github.io/BC-GPSM/reference/dr_gpsm.md)
  now returns a backward-compatible fitted object of class `bcgpsm`. The
  original `estimate`, `ci_lower`, and `ci_upper` list components are
  unchanged.
- Added standard [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`nobs()`](https://rdrr.io/r/stats/nobs.html), and
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) methods
  for fitted objects.
- Fitted objects now retain compact analysis metadata, including the
  effective sample size, treatment-arm counts, variable names,
  nuisance-model choices, matching settings, bootstrap settings, and
  random seeds. The fitted object does not retain a copy of the analysis
  data.

## BC.GPSM 0.1.0

### Initial CRAN release

- Implements bias-corrected generalized propensity score matching for
  binary and multi-valued treatments.
- Supports explicit or default reference treatments, nearest-neighbor
  matching with configurable matching ratios, outcome adjustment,
  two-step calibration, and bootstrap confidence intervals.
- Provides generalized propensity-score overlap and covariate-balance
  diagnostics, including publication-ready love plots.
- Provides multinomial logistic GPS estimation and linear outcome
  adjustment as the baseline workflow, with optional GAM, GBM, random
  forest, ranger, and XGBoost learners.
- Treats the ranger and XGBoost integrations as experimental optional
  backends while their statistical behavior is evaluated further.
- Includes a runnable package vignette, pkgdown documentation,
  actionable input diagnostics, and reliability tests across macOS,
  Windows, and Linux.
