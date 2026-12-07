# Package index

## Estimation and fitted objects

Fit BC.GPSM and work with the returned object through standard R
methods.

- [`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
  [`dr_gpsm()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
  : Bias-corrected GPS matching estimator
- [`print(`*`<bcgpsm>`*`)`](https://leo-liuqiang.github.io/BC-GPSM/reference/bcgpsm-methods.md)
  [`summary(`*`<bcgpsm>`*`)`](https://leo-liuqiang.github.io/BC-GPSM/reference/bcgpsm-methods.md)
  [`print(`*`<summary.bcgpsm>`*`)`](https://leo-liuqiang.github.io/BC-GPSM/reference/bcgpsm-methods.md)
  [`coef(`*`<bcgpsm>`*`)`](https://leo-liuqiang.github.io/BC-GPSM/reference/bcgpsm-methods.md)
  [`confint(`*`<bcgpsm>`*`)`](https://leo-liuqiang.github.io/BC-GPSM/reference/bcgpsm-methods.md)
  [`nobs(`*`<bcgpsm>`*`)`](https://leo-liuqiang.github.io/BC-GPSM/reference/bcgpsm-methods.md)
  [`as.data.frame(`*`<bcgpsm>`*`)`](https://leo-liuqiang.github.io/BC-GPSM/reference/bcgpsm-methods.md)
  [`plot(`*`<bcgpsm>`*`)`](https://leo-liuqiang.github.io/BC-GPSM/reference/bcgpsm-methods.md)
  : Methods for BC.GPSM fitted objects

## Bias-aware intervals

Widen the fold-centered multiplier intervals for a stated bound on the
matching bias.

- [`bias_distance()`](https://leo-liuqiang.github.io/BC-GPSM/reference/bias-aware.md)
  [`bias_aware_interval()`](https://leo-liuqiang.github.io/BC-GPSM/reference/bias-aware.md)
  [`bias_aware_grid()`](https://leo-liuqiang.github.io/BC-GPSM/reference/bias-aware.md)
  : Bias-aware intervals for the within-fold estimator

## Binary outcomes

Marginal risks, risk differences, risk ratios and marginal odds ratios
with bias-corrected or targeted matching.

- [`BC.GPSM.binary()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.binary.md)
  : Bias-corrected GPS matching for binary outcomes
- [`coef(`*`<bcgpsm_binary>`*`)`](https://leo-liuqiang.github.io/BC-GPSM/reference/bcgpsm-binary-methods.md)
  [`confint(`*`<bcgpsm_binary>`*`)`](https://leo-liuqiang.github.io/BC-GPSM/reference/bcgpsm-binary-methods.md)
  [`as.data.frame(`*`<bcgpsm_binary>`*`)`](https://leo-liuqiang.github.io/BC-GPSM/reference/bcgpsm-binary-methods.md)
  [`print(`*`<bcgpsm_binary>`*`)`](https://leo-liuqiang.github.io/BC-GPSM/reference/bcgpsm-binary-methods.md)
  [`summary(`*`<bcgpsm_binary>`*`)`](https://leo-liuqiang.github.io/BC-GPSM/reference/bcgpsm-binary-methods.md)
  [`print(`*`<summary.bcgpsm_binary>`*`)`](https://leo-liuqiang.github.io/BC-GPSM/reference/bcgpsm-binary-methods.md)
  [`plot(`*`<bcgpsm_binary>`*`)`](https://leo-liuqiang.github.io/BC-GPSM/reference/bcgpsm-binary-methods.md)
  : Methods for BC.GPSM binary-outcome fits

## Diagnostics

Inspect the retained matching design, overlap, balance, distances, and
donor reuse.

- [`matching_design()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_design.md)
  : Retrieve the design used by a BC.GPSM fit
- [`matching_diagnostics()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_diagnostics.md)
  : Summarize diagnostics from the fitted matching design
- [`gps_pre_process()`](https://leo-liuqiang.github.io/BC-GPSM/reference/gps_pre_process.md)
  : Generalized Propensity Score (GPS) Pre-processing (with optional GPS
  fitting)
- [`gps_histogram()`](https://leo-liuqiang.github.io/BC-GPSM/reference/gps_histogram.md)
  : Plot overlaid histograms of non-crossfitted diagnostic GPS
- [`balance_check_plot()`](https://leo-liuqiang.github.io/BC-GPSM/reference/balance_check_plot.md)
  : Covariate balance check plot

## Matching and contrasts

Lower-level tools used by the main estimator.

- [`gps_matching()`](https://leo-liuqiang.github.io/BC-GPSM/reference/gps_matching.md)
  : GPS- or Covariate-matching ATE estimator (numeric-column interface)
- [`build_contrast()`](https://leo-liuqiang.github.io/BC-GPSM/reference/build_contrast.md)
  : Create all-pairwise contrast matrix

## Propensity-score helpers

Advanced helpers for cross-fitting and GPS log-ratio construction.

- [`pmatch_fit_ps_fold()`](https://leo-liuqiang.github.io/BC-GPSM/reference/pmatch_fit_ps_fold.md)
  : Fit PS model on training fold and predict probabilities on eval fold
- [`pmatch_compute_V()`](https://leo-liuqiang.github.io/BC-GPSM/reference/pmatch_compute_V.md)
  : Compute log-ratio PS index V from multinomial probabilities
