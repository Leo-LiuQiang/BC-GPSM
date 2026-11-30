# Bias Corrected Generalized Propensity Score Matching

**BC-GPSM** implements bias-corrected generalized propensity score
matching for observational studies with binary or multi-valued
treatments, with cross-fitted outcome adjustment. The main estimator
returns a standard fitted object with methods for printing, summarizing,
extracting, tabulating, and plotting pairwise treatment contrasts.

From version 0.2.0 the default is the estimator of the companion
methodological manuscript (Zhang, Liu and Liu, 2026): two random
cross-fitting folds, nearest-neighbor matching within each evaluation
fold on the unscaled log-ratio coordinates of the generalized propensity
score, bias correction with out-of-fold outcome models, and
fold-centered multiplier intervals.
[`bias_aware_interval()`](https://leo-liuqiang.github.io/BC-GPSM/reference/bias-aware.md)
widens those intervals for a stated bound on the bias that inexact
matches can leave. The pooled matching of earlier versions remains
available with `matching_scope = "pooled"`. Clustered and simultaneous
inference are unsupported.

[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
is the preferred entry point from version 0.1.0.9002. The earlier
[`dr_gpsm()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
name remains a fully compatible alias with the same arguments, defaults
and calculations. Existing scripts and saved fitted objects remain
supported. The frozen replication archives retain their original
producing versions (0.1.0.9000 and 0.1.0.9001) and function name.
Results of versions before 0.2.0 are reproduced with
`matching_scope = "pooled"`, `folds = 5`,
`fold_assignment = "stratified"` and `inference = "none"`.

## Installation

``` r

# install.packages("devtools")
devtools::install_github("Leo-LiuQiang/BC-GPSM")
```

The baseline `gps_model = "logit"` and `outcome_model = "lm"` workflow
is available without installing the optional modeling stack. Install
only the extensions needed for a planned analysis:

``` r

install.packages(c(
  "gbm", "mgcv", "VGAM", "randomForest", "glmnet",
  "caret", "ModelMetrics", "pROC", "foreach"
))

# Experimental backends; install only when testing these model choices.
install.packages(c("xgboost", "ranger"))
```

Flexible learners and tuning integrations are optional. The XGBoost and
ranger GPS and outcome backends are still in testing development and
should currently be treated as experimental sensitivity analyses, not
default specifications.

## Quick Start

``` r

library(BC.GPSM)

set.seed(123)
n <- 300
z1 <- rnorm(n)
z2 <- rnorm(n)
age <- 50 + 8 * z1
biomarker <- 0.6 * z2 + rnorm(n, sd = 0.5)
severity <- 0.35 * z1 - 0.25 * z2 + rnorm(n, sd = 0.9)
distance <- runif(n, -1, 1)
prior_tx <- rbinom(n, 1, plogis(0.1 * z1 - 0.1 * z2))
clinic <- factor(rbinom(n, 1, 0.45), labels = c("Rural", "Urban"))

score <- cbind(
  A = 0,
  B = 0.35 * (0.05 * (age - 50) - 0.20 * biomarker +
    0.18 * severity + 0.20 * prior_tx),
  C = 0.35 * (-0.02 * (age - 50) + 0.25 * biomarker -
    0.18 * distance + 0.18 * (clinic == "Urban"))
)
prob <- exp(score) / rowSums(exp(score))
trt <- apply(prob, 1, function(p) sample(c("A", "B", "C"), 1, prob = p))

dat <- data.frame(
  trt = factor(trt, levels = c("A", "B", "C")),
  age = age,
  biomarker = biomarker,
  severity = severity,
  distance = distance,
  prior_tx = prior_tx,
  clinic = clinic
)
dat$y <- 1 + 0.5 * (dat$trt == "B") + 1.0 * (dat$trt == "C") +
  0.03 * age - 0.4 * biomarker + 0.25 * severity - 0.2 * distance +
  0.3 * prior_tx + 0.2 * (clinic == "Urban") + rnorm(n)

fit <- BC.GPSM(
  data = dat,
  treatment = 1,
  treatment_ref = "A",
  covariate = 2:7,
  outcome = 8,
  gps_model = "logit",
  outcome_model = "lm"
)

fit
summary(fit)
coef(fit)
confint(fit)
nobs(fit)
as.data.frame(fit)
plot(fit)
```

The fitted-object output and all supported methods are demonstrated with
evaluated results in the [fitted-object
workflow](https://leo-liuqiang.github.io/BC-GPSM/articles/drgpsm-workflow.html).

For a first real analysis, start with `gps_model = "logit"` and
`outcome_model = "lm"`, then compare with optional flexible nuisance
models such as `gbm`, `gam`, or `rf` if the sample size supports them.
XGBoost and ranger remain experimental. The example uses the default 999
multiplier draws; 2,000–4,000 draws reduce Monte Carlo error in final
interval endpoints.

## Inference and Reproducible Randomness

By default
[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
returns fold-centered multiplier intervals at `level` (0.95 unless
changed). The methodological manuscript shows that they are
asymptotically valid when the remaining matching bias is negligible
relative to sampling error, which needs an accurate outcome model or
close matches. For a sensitivity analysis, widen them by a stated bound
on that bias:

``` r

bias_aware_interval(fit, residual_change = 0.1 * sd(dat$y))
bias_aware_grid(fit)  # the manuscript's grid of bias bounds
```

`inference = "none"` returns point estimates only, and
[`confint()`](https://rdrr.io/r/stats/confint.html) never computes
intervals implicitly. With `matching_scope = "pooled"`, intervals are
the pre-0.2.0 experimental ones and carry a warning.

`fold_seed`, `gps_seed`, `outcome_seed` and `bootstrap_seed` control
separate stages, and fitting restores the caller’s RNG state even after
an error. Use `fold_id` to supply consecutive integer labels for all
original input rows; complete-case filtering subsets these labels. Every
retained evaluation fold must be nonempty and every training split must
contain all treatments. With within-fold matching, every fold must also
contain at least `match_ratio` observations of each treatment that has
recipients in it. Explicit `folds` must agree with the labels.
`bootstrap_seed = NULL` deliberately continues the post-learner RNG
stream for legacy reproduction and makes draws sensitive to learner RNG
consumption.

Binary numeric outcomes use 0/1. Recognized factor event labels are `1`,
`yes`, `true`, `case`, `event` or `one`, with corresponding negative
labels `0`, `no`, `false`, `control`, `non-event`, `nonevent` or `zero`,
ignoring case. Factor order does not change the event; the same numeric
mapping is used before both nuisance fitting and matching. Other factor
labels require explicit numeric 0/1 encoding.

## Inspect the Fitted Design

The design accessors in the revised development source retain the actual
out-of-fold predictions and donor graph. They compute diagnostics
without refitting or making a new set of matches:

``` r

design <- matching_design(fit)
head(design$row_index)       # original input rows retained after filtering
head(design$fold_id)         # evaluation folds
head(design$matches$B)       # donor indices in the retained data
diagnostics <- matching_diagnostics(fit)
diagnostics$balance_max
diagnostics$probability_summary
diagnostics$match_distance_summary
diagnostics$reuse_summary
diagnostics$target_balance
diagnostics$multiplier
diagnostics$coordinate_summary
diagnostics$geometry_summary
```

The fitted object stores the retained treatment, covariates, outcome,
nuisance predictions, distances, reuse weights, and observation-level
contributions. Saving the object also saves those analysis variables.
Balance uses the actual donor weights, including each target-arm
observation once for any donor count. Practical overlap and balance do
not establish causal identification or interval validity. Within-fold
matching resolves equal distances by the lowest row index; pooled
matching follows `RANN` and the input row order.

## GPS Overlap Diagnostic

The following helper fits a separate full-sample score model. Use
`matching_diagnostics(fit)$overlap_coordinates` to inspect the score
coordinates that actually entered a cross-fitted estimate.

``` r

gps_dat <- gps_pre_process(
  data = dat,
  treatment = 1,
  treatment_ref = "A",
  covariate = 2:7,
  gps_model = "logit"
)

gps_histogram(gps_dat)
```

You can also ask
[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
to save this diagnostic plot:

``` r

BC.GPSM(
  data = dat,
  treatment = 1,
  treatment_ref = "A",
  covariate = 2:7,
  outcome = 8,
  gps_model = "logit",
  outcome_model = "lm",
  boot_weight = "exp",
  hist = TRUE,
  hist_path = tempfile(fileext = ".pdf"),
  nboot = 20
)
```

## Balance Diagnostic

Use
[`balance_check_plot()`](https://leo-liuqiang.github.io/BC-GPSM/reference/balance_check_plot.md)
to compare pairwise covariate balance before and after nearest-neighbor
matching. The function reports absolute standardized mean differences
and returns a `ggplot2` object. The example standardizes covariates
before matching so that variables on different scales contribute
comparably to the matching distance. This helper constructs
pair-specific matches; it does not summarize the stored multi-treatment
design from `fit`. For that purpose, use
`matching_diagnostics(fit)$balance_pairwise` or `$balance_max`.

``` r

balance_check_plot(
  data = dat,
  treatment = 1,
  treatment_ref = "A",
  covariate = 2:7,
  match_on = "covariates",
  standardize = TRUE,
  style = "love"
)
```

## Choosing Common Options

| Argument | Practical guidance |
|----|----|
| `treatment_ref` | Reference treatment for contrast labels. If omitted, the default is the last treatment level. Set it explicitly when a particular control group should be the reference. With pooled matching it is also the GPS log-ratio reference. |
| `alr_reference` | Log-ratio reference for within-fold matching (default: the last treatment level). It changes the matching distance, not the reported contrasts. |
| `gps_model` | Use `"logit"` as the transparent baseline. `"gbm"` and `"gam"` are optional flexible learners; `"xgboost"` and `"ranger"` are optional experimental backends. |
| `outcome_model` | Use `"lm"` for baseline covariate adjustment. `"intercept"` uses fold-specific training-arm means; `"unadjusted"` sets augmentation to zero. Deprecated `"none"` aliases `"intercept"` with a warning. `"rf"`, `"gbm"`, and `"gam"` are optional flexible learners; `"xgboost"` and `"ranger"` are experimental. |
| `folds` | Number of cross-fitting folds (default 2). Each within-fold donor pool holds about n / `folds` observations, so more folds mean longer matches and more matching bias. Keep two unless there is a specific reason. |
| `matching_scope` | `"fold"` (default) matches within evaluation folds, as the methodological manuscript does; `"pooled"` reproduces the pre-0.2.0 estimator. |
| `nboot` | Number of multiplier draws for the intervals (default 999). Small values are useful for examples only. |
| `level` | Confidence level of the intervals (default 0.95). |
| `boot_weight` | `"exp"` (Exp(1) - 1, default) or `"normal"`; `"multinom"` is available only with pooled matching. |
| `match_on` | `"gps"` matches on the GPS log-ratio index. `"covariates"` matches directly on the supplied covariates. |

## Interpreting Output

[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
returns a fitted object of class `bcgpsm`. Standard methods provide the
most common views:

``` r

print(fit)       # estimates with fold-centered multiplier intervals
summary(fit)     # sample, model, matching, and bootstrap settings
coef(fit)        # named pairwise estimates
confint(fit)     # stored interval limits at the fitted level
nobs(fit)        # observations retained after design complete-case filtering
as.data.frame(fit)
plot(fit)        # treatment-contrast forest plot
```

For backward compatibility, the object remains a list with:

- `estimate`: estimated pairwise average treatment effects;
- `ci_lower`: lower confidence limits;
- `ci_upper`: upper confidence limits.

Contrast names use the form `BvA`, meaning the estimated mean potential
outcome under treatment `B` minus the estimated mean potential outcome
under treatment `A`.

## Main Functions

| Function | Purpose |
|----|----|
| [`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md) | Main estimator: cross-fitted GPS matching within evaluation folds with optional outcome adjustment. |
| [`BC.GPSM.binary()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.binary.md) | Binary outcomes: marginal risks, risk differences, risk ratios, and marginal odds ratios. |
| [`bias_aware_interval()`](https://leo-liuqiang.github.io/BC-GPSM/reference/bias-aware.md), [`bias_aware_grid()`](https://leo-liuqiang.github.io/BC-GPSM/reference/bias-aware.md), [`bias_distance()`](https://leo-liuqiang.github.io/BC-GPSM/reference/bias-aware.md) | Bias-aware intervals for a stated bound on the matching bias. |
| [`print()`](https://rdrr.io/r/base/print.html), [`summary()`](https://rdrr.io/r/base/summary.html) | Concise and detailed reporting for a fitted `bcgpsm` object. |
| [`coef()`](https://rdrr.io/r/stats/coef.html), [`confint()`](https://rdrr.io/r/stats/confint.html), [`nobs()`](https://rdrr.io/r/stats/nobs.html) | Standard numerical extractors for estimates, intervals, and sample size. |
| [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) | One-row-per-contrast table for downstream reporting. |
| [`plot()`](https://rdrr.io/r/graphics/plot.default.html) | Treatment-contrast forest plot with the stored intervals. |
| [`matching_design()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_design.md) | Actual analysis rows, folds, OOF predictions, donor graph, distances, weights, and contributions. |
| [`matching_diagnostics()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_diagnostics.md) | Overlap, balance, distance, and reuse summaries from the retained fit. |
| [`gps_pre_process()`](https://leo-liuqiang.github.io/BC-GPSM/reference/gps_pre_process.md) | Builds treatment factors, GPS columns, and log-GPS columns. |
| [`gps_matching()`](https://leo-liuqiang.github.io/BC-GPSM/reference/gps_matching.md) | Lower-level matching engine used by [`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md). |
| [`build_contrast()`](https://leo-liuqiang.github.io/BC-GPSM/reference/build_contrast.md) | Creates all pairwise treatment-contrast matrices. |
| [`gps_histogram()`](https://leo-liuqiang.github.io/BC-GPSM/reference/gps_histogram.md) | Plots GPS distributions to inspect overlap. |
| [`balance_check_plot()`](https://leo-liuqiang.github.io/BC-GPSM/reference/balance_check_plot.md) | Creates Love plots for covariate balance before and after matching. |

## Method in Brief

The workflow has four main steps:

1.  Split the sample at random into evaluation folds (two by default)
    and, for each fold, fit the generalized propensity score and the
    outcome models on the other folds.
2.  Convert the GPS to log-ratio coordinates relative to a reference
    treatment.
3.  Match every observation to the nearest observations of each other
    treatment in its own fold.
4.  Estimate pairwise treatment effects from outcome predictions and
    donor residuals, then perturb the fold-centered contributions with
    multiplier weights.

The methodological manuscript proves that the point estimator is doubly
robust, that the fold-centered multiplier bootstrap is valid when the
remaining matching bias is negligible, and that the bias-aware interval
covers under stated bias bounds. With three or more treatments the
matching bias can be of the same order as the standard error, so an
accurate outcome model matters, and the bias-aware interval is the
recommended sensitivity analysis. These results do not cover
`matching_scope = "pooled"`.

## Troubleshooting

Common input errors are reported before model fitting:

| Message mentions | What to do |
|:---|:---|
| Missing values in `outcome` | Remove or impute missing outcomes before fitting. Missing-outcome models are not currently implemented. |
| Too few observations for `folds` | Reduce `folds`, combine or remove a rare treatment arm, or use more data. |
| Too few donors for `match_ratio` | Reduce `match_ratio` or increase the size of the affected treatment arm. |
| A fold has too few observations in an arm | Within-fold matching needs at least `match_ratio` donors of every arm in every fold. Use `fold_assignment = "stratified"`, fewer folds, or more data. |
| An unrecognized factor outcome | Encode the intended event explicitly as numeric 0/1. Recognized binary labels use the same mapping for every outcome model. |
| An optional package is required | Install the package named in the error, then rerun the same call. |

Additional diagnostic guidance:

- If GPS diagnostics show poor overlap, interpret the affected contrasts
  with caution.
- Optional learners are checked only when selected. If one is
  unavailable, the error message names the package and its installation
  command.
- The `xgboost` and `ranger` backends are under active testing; keep
  them out of primary analyses until their behavior is better validated.
- If flexible models are slow, begin with `gps_model = "logit"` and
  `outcome_model = "lm"` before adding tuning or machine-learning
  models.
- If a treatment should be the control group in labels such as `BvA`,
  set `treatment_ref` explicitly.

## Reading Design Diagnostics

Pairwise balance compares donor-weighted arms with a fixed,
pair-specific pre-match pooled within-arm SD. `target_balance`
separately compares every arm with the unweighted pooled-target mean,
using the unweighted pooled-target sample SD for all arms and both
before/after stages. Weights summing to the target sample size do not
establish representativeness. Zero denominators give zero SMD for zero
differences and infinite SMD otherwise.

`multiplier$conditional_sd` is exactly `sqrt(sum((g - mean(g))^2)) / n`
for each stored contrast contribution vector. For within-fold fits
`mean(g)` is the mean of each observation’s own fold, which gives the
multiplier standard error of the estimator; for pooled fits it is the
overall mean, which describes frozen contributions rather than a
validated sampling standard error. It is available even when no
intervals are requested.

With pooled matching, zero-variance GPS coordinates contribute zero
distance after scaling, and ties follow RANN; within-fold matching uses
unscaled coordinates and the lowest row index. Nearconstant coordinates
are flagged when their positive SD is at most
`sqrt(.Machine$double.eps) * max(1, max(abs(x)))`. Additional
operational flags identify duplicate donor-coordinate fractions of at
least 25%, a largest donor weight share of at least 50% with at least 10
donors, or ESS/donor count at most 10%. These thresholds are prompts for
inspection, not statistical acceptance rules. Duplicate-coordinate and
zero-distance summaries do not count every possible equal-distance tie.
Exact ties can change selected donors and point estimates under
input-row permutations; inspect this sensitivity with scores,
predictions and folds held fixed. Absence of warnings does not establish
stability or overlap.

`hist = TRUE` and
[`balance_check_plot()`](https://leo-liuqiang.github.io/BC-GPSM/reference/balance_check_plot.md)
are legacy, separately reconstructed diagnostics. They do not retrieve
the fitted donor graph. Use `matching_design(fit)` and
`matching_diagnostics(fit)` for that graph.
