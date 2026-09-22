# Bias-corrected GPS matching estimator

Implements pooled generalized propensity score matching with
cross-fitted nuisance predictions. This is a research framework: point
estimation is the default, and stored-contribution multiplier intervals
require explicit experimental opt-in. GPS models include multinomial
logistic regression, GBM, GAM, XGBoost, and ranger. Flexible learners
require optional packages.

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
  folds = 5,
  fold_seed = 12345,
  nboot = 500,
  boot_weight = c("exp", "multinom"),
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
  inference = c("none", "experimental_multiplier"),
  bootstrap_seed = 12345,
  fold_id = NULL
)

dr_gpsm(
  data,
  treatment,
  treatment_ref = NULL,
  covariate,
  outcome,
  gps_model = c("logit", "gbm", "gam", "xgboost", "ranger"),
  outcome_model,
  folds = 5,
  fold_seed = 12345,
  nboot = 500,
  boot_weight = c("exp", "multinom"),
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
  inference = c("none", "experimental_multiplier"),
  bootstrap_seed = 12345,
  fold_id = NULL
)
```

## Arguments

- data:

  Data frame with treatment, covariates, and outcome variables

- treatment:

  Column index of the treatment variable

- treatment_ref:

  Reference treatment level. If `NULL`, the last observed treatment
  level is used. The selected reference is moved to the first factor
  level internally for GPS log-ratio construction.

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

  Number of folds for cross-fitting (default = 5)

- fold_seed:

  Integer seed for fold assignment (default 12345).

- nboot:

  Number of experimental multiplier draws (default = 500); ignored when
  inference is none

- boot_weight:

  Multiplier scheme: 'exp' (default) or 'multinom'.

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
  GPS index V.

- calib_shrinkage:

  Numeric in `[0,1]`; shrinkage multiplier applied to the calibration
  step size gamma.

- inference:

  'none' (default) or 'experimental_multiplier'. Only the latter
  computes experimental nominal pointwise intervals, with a warning.

- bootstrap_seed:

  Nonnegative integer multiplier seed (default 12345), or NULL to
  continue the post-learner stream for legacy reproduction.

- fold_id:

  Optional integer fold labels, one per original input row. Labels must
  be consecutive from 1. If supplied, the number of folds is inferred
  unless `folds` is also supplied, in which case they must agree.

## Value

An object of class `bcgpsm`. It remains a list with the
backward-compatible components:

- estimate:

  Named numeric vector of bias-corrected ATE estimates for each
  contrast.

- ci_lower:

  NULL by default; named experimental lower 95% bounds after inference
  opt-in.

- ci_upper:

  NULL by default; named experimental upper 95% bounds after inference
  opt-in.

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

The unpublished methodological manuscript permits full-sample matching
under explicit stability conditions. Those conditions, including the
stronger requirements for inference, have not been verified for this
implementation's pooled fold-specific predictions. General variance and
bootstrap validity remain unestablished.
`inference = "experimental_multiplier"` emits a warning and computes
nominal pointwise 95 percent intervals from centered multipliers on
frozen contributions. An exact donor-reallocation identity, conditional
multiplier variance, or bias control alone does not establish sampling
validity. Clustered and simultaneous inference are unsupported; residual
calibration, multinomial weights, XGBoost, and ranger are experimental.

Treatment, covariate, and outcome indices must identify distinct named
columns. Missing outcomes are rejected; rows missing treatment or
covariates are removed. Numeric binary outcomes use 0/1. Recognized
binary factor labels use the event label 1, yes, true, case, event, or
one, paired with 0, no, false, control, non-event, nonevent, or zero
(case insensitive). This mapping is applied before nuisance fitting and
matching, regardless of factor order. Encode other factor outcomes
explicitly as numeric 0/1. Nonfinite outcomes are rejected. Each arm
needs at least `match_ratio` potential donors.

Generated folds are stratified and require at least `folds` observations
in every arm. Supplied folds need at least one retained evaluation
observation per fold and at least one training observation per arm in
every split; evaluation folds need not contain every arm. Learners may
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

Zero-variance GPS coordinates contribute zero distance. Nonzero
coordinate scaling and
[`RANN::nn2()`](https://jefferislab.github.io/RANN/reference/nn2.html)
equal-distance ordering are retained. Zero or near-constant coordinates,
substantial duplicate donor coordinates, and severe weight concentration
produce operational warnings; see
[`matching_diagnostics()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_diagnostics.md).
Warnings are not statistical decision thresholds, and their absence does
not establish stability or adequate overlap.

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
#> 0.5887164 0.9360901 0.3473737 
```
