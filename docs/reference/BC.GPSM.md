# Bias-corrected GPS matching estimator

Implements the bias-corrected generalized propensity score (GPS)
matching estimator of the companion methodological manuscript:
cross-fitted nuisance models, nearest-neighbor matching within each
evaluation fold on the estimated log-ratio coordinates of the GPS, bias
correction with out-of-fold outcome models, and fold-centered multiplier
intervals. GPS models include multinomial logistic regression, GBM, GAM,
XGBoost, and ranger. Flexible learners require optional packages.

## Usage

``` r
BC.GPSM(
  data,
  treatment,
  treatment_ref = NULL,
  covariate,
  outcome,
  gps_model = c("logit", "gbm", "gam", "xgboost", "ranger"),
  outcome_model,
  folds = 2,
  fold_seed = 12345,
  nboot = 999,
  boot_weight = c("exp", "normal", "multinom"),
  hist = FALSE,
  hist_path = NULL,
  gps_params = NULL,
  outcome_params = NULL,
  match_on = c("gps", "covariates"),
  cov_distance = c("mahalanobis", "euclidean"),
  standardize = FALSE,
  match_ratio = 1L,
  gps_tune = FALSE,
  gps_tune_control = NULL,
  gps_tune_grids = NULL,
  gps_seed = 12345,
  outcome_tune = FALSE,
  outcome_tune_control = NULL,
  outcome_tune_grids = NULL,
  outcome_seed = 12345,
  two_step_calibration = FALSE,
  calib_shrinkage = 1,
  inference = c("multiplier", "none", "experimental_multiplier"),
  bootstrap_seed = 12345,
  fold_id = NULL,
  matching_scope = c("fold", "pooled"),
  fold_assignment = c("random", "stratified"),
  alr_reference = NULL,
  level = 0.95
)

dr_gpsm(
  data,
  treatment,
  treatment_ref = NULL,
  covariate,
  outcome,
  gps_model = c("logit", "gbm", "gam", "xgboost", "ranger"),
  outcome_model,
  folds = 2,
  fold_seed = 12345,
  nboot = 999,
  boot_weight = c("exp", "normal", "multinom"),
  hist = FALSE,
  hist_path = NULL,
  gps_params = NULL,
  outcome_params = NULL,
  match_on = c("gps", "covariates"),
  cov_distance = c("mahalanobis", "euclidean"),
  standardize = FALSE,
  match_ratio = 1L,
  gps_tune = FALSE,
  gps_tune_control = NULL,
  gps_tune_grids = NULL,
  gps_seed = 12345,
  outcome_tune = FALSE,
  outcome_tune_control = NULL,
  outcome_tune_grids = NULL,
  outcome_seed = 12345,
  two_step_calibration = FALSE,
  calib_shrinkage = 1,
  inference = c("multiplier", "none", "experimental_multiplier"),
  bootstrap_seed = 12345,
  fold_id = NULL,
  matching_scope = c("fold", "pooled"),
  fold_assignment = c("random", "stratified"),
  alr_reference = NULL,
  level = 0.95
)
```

## Arguments

- data:

  Data frame with treatment, covariates, and outcome variables

- treatment:

  Column index of the treatment variable

- treatment_ref:

  Reference treatment level for the reported contrasts. If `NULL`, the
  last observed treatment level is used. It is moved to the first factor
  level internally. With `matching_scope = "pooled"` it is also the
  denominator of the log-ratio coordinates.

- covariate:

  Numeric vector of covariate column indices

- outcome:

  Column index of the outcome variable

- gps_model:

  Choice of GPS model: 'logit', 'gbm', 'gam', 'xgboost', or 'ranger'.
  All choices except 'logit' require optional packages.

- outcome_model:

  Required choice: 'intercept', 'unadjusted', 'lm', 'rf', 'gbm', 'gam',
  'xgboost', or 'ranger'. Deprecated 'none' aliases 'intercept'.

- folds:

  Number of cross-fitting folds (default 2). With within-fold matching
  each donor pool holds about n / `folds` observations, so the matching
  bias grows with `folds`; two is recommended.

- fold_seed:

  Integer seed for fold assignment (default 12345).

- nboot:

  Number of multiplier draws (default 999); ignored when
  `inference = "none"`.

- boot_weight:

  Multiplier scheme: `"exp"` (default, Exp(1) - 1), `"normal"` (N(0,
  1)), or `"multinom"` (centered multinomial counts; pooled matching
  only).

- hist:

  Logical; TRUE to save a diagnostic full-sample GPS histogram

- hist_path:

  File path (pdf/png/jpg) to save histogram if hist = TRUE

- gps_params:

  Optional named list of hyperparameters per GPS model

- outcome_params:

  Optional named list of hyperparameters per outcome model

- match_on:

  'gps' (default) or 'covariates'

- cov_distance:

  For covariate matching: 'euclidean' or 'mahalanobis' (default
  'mahalanobis')

- standardize:

  If TRUE, center/scale covariate features before matching (default
  FALSE)

- match_ratio:

  Integer \>= 1; number of matches per unit per target group (default 1)

- gps_tune:

  Logical; if TRUE, enable optional caret tuning for GPS
  ('logit','gbm').

- gps_tune_control:

  Optional
  [`caret::trainControl()`](https://rdrr.io/pkg/caret/man/trainControl.html)
  for GPS tuning; default is 5-fold CV

- gps_tune_grids:

  Optional named list of GPS tuning grids (e.g.,
  `list(gbm = ..., logit = ...)`)

- gps_seed:

  Integer seed for GPS tuning and fitting (default 12345)

- outcome_tune:

  Logical; if TRUE, enable optional caret tuning for outcome models
  ('rf','gbm').

- outcome_tune_control:

  Optional
  [`caret::trainControl()`](https://rdrr.io/pkg/caret/man/trainControl.html)
  for outcome tuning

- outcome_tune_grids:

  Optional named list of outcome tuning grids (e.g.,
  `list(rf = ..., gbm = ...)`)

- outcome_seed:

  Integer seed for outcome tuning and fitting (default 12345)

- two_step_calibration:

  Logical; if TRUE, apply two-step residual calibration using ridge on
  GPS index V. Available only with `matching_scope = "pooled"`; it is
  not part of the within-fold estimator.

- calib_shrinkage:

  Numeric in `[0,1]`; shrinkage multiplier applied to the calibration
  step size gamma.

- inference:

  `"multiplier"` (default) computes fold-centered multiplier intervals
  at `level`; `"none"` returns point estimates only.
  `"experimental_multiplier"` requests the pre-0.2.0 globally centered
  intervals with pooled matching, and is treated as `"multiplier"` with
  within-fold matching. Intervals for pooled matching carry a warning.

- bootstrap_seed:

  Nonnegative integer multiplier seed (default 12345), or NULL to
  continue the post-learner stream for legacy reproduction.

- fold_id:

  Optional integer fold labels, one per original input row. Labels must
  be consecutive from 1. If supplied, the number of folds is inferred
  unless `folds` is also supplied, in which case they must agree.

- matching_scope:

  `"fold"` (default) matches every observation only within its own
  evaluation fold, on unscaled log-ratio coordinates; `"pooled"`
  reproduces the pre-0.2.0 pooled matching. See Details.

- fold_assignment:

  `"random"` (default) or `"stratified"` (balances every arm across
  folds; the pre-0.2.0 default). Ignored when `fold_id` is supplied.

- alr_reference:

  Treatment level used as the denominator of the log-ratio matching
  coordinates with `matching_scope = "fold"`. `NULL` (default) uses the
  last observed treatment level. It defines the matching distance only;
  contrasts are reported against `treatment_ref`.

- level:

  Confidence level of the intervals (default 0.95).

## Value

An object of class `bcgpsm`. It remains a list with the
backward-compatible components:

- estimate:

  Named numeric vector of bias-corrected ATE estimates for each
  contrast.

- ci_lower:

  Named lower interval bounds at `level`; NULL when
  `inference = "none"`.

- ci_upper:

  Named upper interval bounds at `level`; NULL when
  `inference = "none"`.

The object also records compact analysis metadata as an attribute and
has standard [`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html),
[`plot()`](https://rdrr.io/r/graphics/plot.default.html),
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`confint()`](https://rdrr.io/r/stats/confint.html), and
[`nobs()`](https://rdrr.io/r/stats/nobs.html) methods; see
[bcgpsm-methods](https://leo-liuqiang.github.io/BC-GPSM/reference/bcgpsm-methods.md).
[`matching_design()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_design.md)
retrieves the retained analysis rows, folds, nuisance predictions,
actual donor graph, distances, weights, and contributions.
[`matching_diagnostics()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_diagnostics.md)
summarizes that design without refitting.

## Details

`BC.GPSM()` is the preferred entry point from version 0.1.0.9002.
`dr_gpsm()` is a fully compatible alias: both names refer to the same
function, with identical arguments, defaults, and computational
behavior. Saved fitted objects and calls using the earlier name remain
supported. Explicit calls retain the entry-point name in the stored
call. A function object passed to
[`do.call()`](https://rdrr.io/r/base/do.call.html) does not identify
which alias supplied it; those calls retain the compact legacy label
`dr_gpsm`.

Choose `outcome_model` explicitly. `"intercept"` uses each training
arm's mean separately within each fold; its augmentation need not cancel
across folds. `"unadjusted"` sets all outcome predictions to zero and
gives plain matching on the selected coordinates. `"none"` is a
deprecated alias for `"intercept"`, with a warning. Other choices fit
covariate outcome models.

**Estimator (default, `matching_scope = "fold"`).** The sample is split
at random into `folds` evaluation folds (two by default). For each fold,
the GPS and the treatment-specific outcome models are fitted on the
other folds and applied to the fold. Every observation is then matched
only to observations of the target arm in its own fold, by Euclidean
distance on the estimated log-ratio coordinates \\\log(\hat e_t / \hat
e_r)\\, where \\r\\ is `alr_reference` (the last treatment level by
default). Fitted probabilities are floored at `1e-12` and renormalized;
the coordinates are neither capped nor scaled. Equal distances are
resolved by the lowest row index. The estimate averages the
bias-corrected contributions over all observations, which weights the
fold estimates by fold size. This is the estimator whose double
robustness, multiplier bootstrap and bias-aware interval the
methodological manuscript establishes.

**Inference.** By default (`inference = "multiplier"`), intervals are
basic (reverse-percentile) multiplier intervals at `level`: the
contributions are centered within folds and perturbed with independent
Exp(1) - 1 multipliers (or N(0, 1) with `boot_weight = "normal"`),
holding the fitted models and the matches fixed. They are asymptotically
valid when the remaining matching bias is negligible relative to
sampling error, which requires an accurate outcome model or a small
matching remainder.
[`bias_aware_interval()`](https://leo-liuqiang.github.io/BC-GPSM/reference/bias-aware.md)
widens them for a stated bound on that bias. Clustered and simultaneous
inference are unsupported.

**Pooled matching (`matching_scope = "pooled"`).** This reproduces the
estimator of versions before 0.2.0: one match over the pooled
out-of-fold predictions, probabilities floored at `1e-6`, log-ratios
relative to `treatment_ref` capped at +/-10 and standardized,
[`RANN::nn2()`](https://jefferislab.github.io/RANN/reference/nn2.html)
tie order, and globally centered multipliers labelled experimental. The
methodological manuscript's results do not cover it. Results of earlier
versions are reproduced with `matching_scope = "pooled"`, `folds = 5`,
`fold_assignment = "stratified"` and `inference = "none"` (or
`"experimental_multiplier"` with `nboot = 500` for their intervals).
Residual calibration, multinomial weights, XGBoost, and ranger remain
experimental.

Treatment, covariate, and outcome indices must identify distinct named
columns. Missing outcomes are rejected; rows missing treatment or
covariates are removed. Numeric binary outcomes use 0/1. Recognized
binary factor labels use the event label 1, yes, true, case, event, or
one, paired with 0, no, false, control, non-event, nonevent, or zero
(case insensitive). This mapping is applied before nuisance fitting and
matching, regardless of factor order. Encode other factor outcomes
explicitly as numeric 0/1. Nonfinite outcomes are rejected. Each arm
needs at least `match_ratio` potential donors.

Random folds (the default) assign observations by a seeded permutation
that does not depend on the data, as the methodological manuscript
assumes. Stratified folds balance every arm across folds (the default
before 0.2.0). Generated folds require at least `folds` observations in
every arm, every training split must contain every arm, and with
within-fold matching every fold must contain at least `match_ratio`
observations of every arm that has recipients in it. Supplied folds need
at least one retained evaluation observation per fold. Learners may
impose additional sample-size requirements. Supplied labels refer to the
original input rows.

Caller RNG state is restored on return or error. Fold generation,
nuisance fitting, and multiplier draws use their recorded seeds.
`bootstrap_seed = NULL` explicitly continues the post-learner RNG stream
for legacy reproduction; its multiplier draws can depend on learner
random-number consumption. The default bootstrap seed isolates these
draws. The legacy `hist = TRUE` option fits a separate full-sample GPS
display and emits a warning; use
[`matching_diagnostics()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_diagnostics.md)
to inspect the retained out-of-fold design.

With pooled matching, zero-variance GPS coordinates contribute zero
distance after scaling. Zero or near-constant coordinates, substantial
duplicate donor coordinates, and severe weight concentration produce
operational warnings; see
[`matching_diagnostics()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_diagnostics.md).
Warnings are not statistical decision thresholds, and their absence does
not establish stability or adequate overlap.

## References

Zhang, M., Liu, Q. and Liu, Y. (2026). Bias-corrected generalized
propensity score matching with multiple treatment groups. Unpublished
manuscript.

## See also

[`bias_aware_interval()`](https://leo-liuqiang.github.io/BC-GPSM/reference/bias-aware.md),
[`matching_design()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_design.md),
[`BC.GPSM.binary()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.binary.md)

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
  data = dat,
  treatment = 1,
  treatment_ref = "A",
  covariate = 2:3,
  outcome = 4,
  gps_model = "logit",
  outcome_model = "lm",
  folds = 2,
  nboot = 10
)

fit$estimate
#>       BvA       CvA       CvB 
#> 0.5543520 0.8631363 0.3087843 
```
