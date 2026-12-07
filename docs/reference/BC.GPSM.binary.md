# Bias-corrected GPS matching for binary outcomes

Binary-outcome companion to
[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md).
It uses the same cross-fitted generalized propensity score (GPS)
matching estimator, by default matching within each evaluation fold, but
the treatment-specific outcome models are probability models, and
results are reported as treatment-specific marginal risks with three
pairwise effect scales: the risk difference (RD), the risk ratio (RR),
and the marginal odds ratio (OR).

## Usage

``` r
BC.GPSM.binary(
  data,
  treatment,
  treatment_ref = NULL,
  covariate,
  outcome,
  gps_model = c("logit", "gbm", "gam", "xgboost", "ranger"),
  outcome_model,
  gps_formula = NULL,
  outcome_formula = NULL,
  estimator = c("bias_corrected", "targeted"),
  folds = 2,
  fold_seed = 12345,
  fold_id = NULL,
  match_on = c("gps", "covariates"),
  cov_distance = c("mahalanobis", "euclidean"),
  standardize = FALSE,
  match_ratio = 1L,
  gps_params = NULL,
  outcome_params = NULL,
  gps_tune = FALSE,
  gps_tune_control = NULL,
  gps_tune_grids = NULL,
  gps_seed = 12345,
  outcome_tune = FALSE,
  outcome_tune_control = NULL,
  outcome_tune_grids = NULL,
  outcome_seed = 12345,
  probability_bound = 1e-06,
  inference = c("multiplier", "wald", "none", "experimental_multiplier",
    "experimental_wald"),
  nboot = 999,
  boot_weight = c("exp", "normal", "multinom"),
  bootstrap_seed = 12345,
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

  Required choice: `"logit"`, `"gam"`, `"rf"`, `"gbm"`, `"xgboost"`,
  `"ranger"`, `"intercept"`, or `"unadjusted"`.

- gps_formula:

  Optional one-sided formula for `gps_model = "logit"`, for example
  `~ x1 + x2 + x1:x2`. `NULL` uses all covariates as main effects, as in
  [`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md).

- outcome_formula:

  Optional one-sided formula for `outcome_model = "logit"`. `NULL` uses
  all covariates as main effects.

- estimator:

  Primary estimator: `"bias_corrected"` (default) or `"targeted"`. Both
  are computed when an outcome model is fitted.

- folds:

  Number of cross-fitting folds (default 2). With within-fold matching
  each donor pool holds about n / `folds` observations, so the matching
  bias grows with `folds`; two is recommended.

- fold_seed:

  Integer seed for fold assignment (default 12345).

- fold_id:

  Optional integer fold labels, one per original input row. Labels must
  be consecutive from 1. If supplied, the number of folds is inferred
  unless `folds` is also supplied, in which case they must agree.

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

- gps_params:

  Optional named list of hyperparameters per GPS model

- outcome_params:

  Optional named list of learner settings, keyed by outcome model, for
  example `list(logit = list(maxit = 50), rf = list(ntree = 500))`.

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

  Logical; optional caret log-loss tuning for `outcome_model = "rf"` or
  `"gbm"`.

- outcome_tune_control:

  Optional
  [`caret::trainControl()`](https://rdrr.io/pkg/caret/man/trainControl.html)
  for outcome tuning; the default is 5-fold cross-validated log loss.

- outcome_tune_grids:

  Optional named list of tuning grids, for example
  `list(rf = data.frame(mtry = 1:3))`.

- outcome_seed:

  Integer seed for outcome tuning and fitting (default 12345)

- probability_bound:

  Small positive number. Outcome probabilities are bounded to
  `[probability_bound, 1 - probability_bound]` only inside the logit
  offset of the targeted update (default `1e-6`).

- inference:

  `"multiplier"` (default), `"wald"`, or `"none"`. See Details.
  `"experimental_multiplier"` and `"experimental_wald"` request the
  pre-0.2.0 globally centered intervals with pooled matching, and are
  treated as `"multiplier"` and `"wald"` with within-fold matching.

- nboot:

  Number of multiplier draws (default 999); used only when
  `inference = "multiplier"`.

- boot_weight:

  Multiplier scheme: `"exp"` (default, Exp(1) - 1), `"normal"` (N(0,
  1)), or `"multinom"` (centered multinomial counts; pooled matching
  only).

- bootstrap_seed:

  Nonnegative integer multiplier seed (default 12345), or NULL to
  continue the post-learner stream for legacy reproduction.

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

An object of class `c("bcgpsm_binary", "bcgpsm", "list")`. It is a valid
`bcgpsm` object whose `estimate`, `ci_lower`, and `ci_upper` components
hold the primary estimator's risk differences (`NULL` bounds when
`inference = "none"`). The full binary results are stored in the
`"binary"` attribute and are available through the methods in
[bcgpsm-binary-methods](https://leo-liuqiang.github.io/BC-GPSM/reference/bcgpsm-binary-methods.md):
`coef(fit, scale = "OR")`, `confint(fit, scale = "RR")`,
`as.data.frame(fit)` (all estimators, scales, standard errors, intervals
and statuses), [`summary()`](https://rdrr.io/r/base/summary.html), and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html). The retained
design additionally stores both sets of contributions
(`psi_bias_corrected`, `psi_targeted`), the targeted predictions, and
the fitted fluctuation parameters.

## Details

**Estimands.** For treatment \\t\\ the marginal risk is \\\mu_t =
P\\Y(t) = 1\\\\ in the full analysis population. For the contrast named
`"avb"`, RD is \\\mu_a - \mu_b\\, RR is \\\mu_a / \mu_b\\, and the
marginal OR is \\\\\mu_a / (1 - \mu_a)\\ / \\\mu_b / (1 - \mu_b)\\\\.
Ratios are always formed from marginal risks; individual conditional
odds ratios are never averaged. Contrast names and directions follow
[`build_contrast()`](https://leo-liuqiang.github.io/BC-GPSM/reference/build_contrast.md),
exactly as in
[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md).

The RD is the ATE of
[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
on the probability scale. With the same folds, seeds, GPS model, outcome
predictions and matching options, the two functions return identical RD
estimates; for example `outcome_model = "gam"`, `"intercept"`, or
`"unadjusted"` in both.

**Estimators.** `"bias_corrected"` is the linear bias-corrected matching
estimator of
[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
applied to out-of-fold outcome probabilities: \\\hat\mu_t = n^{-1}
\sum_i \hat\psi\_{t,i}\\ with \\\hat\psi\_{t,i} = \hat m_t(X_i) + 1(T_i
= t)(1 + K\_{t,i}/M) \\Y_i - \hat m_t(X_i)\\\\, where \\K\_{t,i}\\
counts how often unit \\i\\ serves as a donor for units in other arms
and \\M\\ is `match_ratio`. These risks need not lie in \\\[0, 1\]\\.

`"targeted"` is a bounded, TMLE-style substitution variant. For each
arm, the out-of-fold predictions are updated on the logit scale,
\\\mathrm{logit}\\\tilde m_t = \mathrm{logit}\\\hat m_t +
\hat\epsilon_t\\, where \\\hat\epsilon_t\\ solves the matching-weighted
score equation \\\sum\_{i: T_i = t} (1 + K\_{t,i}/M) \\Y_i - \tilde
m_t(X_i)\\ = 0\\. The augmentation term of the bias-corrected estimator
then vanishes, so \\\tilde\mu_t = n^{-1} \sum_i \tilde m_t(X_i)\\ lies
in \\\[0, 1\]\\. The matching weights \\1 + K\_{t,i}/M\\ take the role
of the inverse propensity weights in a weighted-intercept TMLE
fluctuation. Both variants are computed whenever an outcome model is
fitted; `estimator` selects the one used for `estimate`,
[`coef()`](https://rdrr.io/r/stats/coef.html), and
[`confint()`](https://rdrr.io/r/stats/confint.html) defaults.

**Boundaries.** Every row of the results carries a status: `"ok"`,
`"boundary_risk"` (a risk equals 0 or 1, so a log ratio is undefined),
or `"risk_outside_unit_interval"` (a bias-corrected risk left \\\[0,
1\]\\). Undefined ratios are returned as `NA`; risks are never clipped
silently.

**Inference.** By default (`inference = "multiplier"`) all stored arm
contributions are centered within folds and perturbed jointly with the
same independent multipliers, as in
[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md);
every draw is mapped through the risk, RD, log RR, and log OR
transformations, and basic (reverse-percentile) intervals at `level` are
reported, with RR and OR intervals exponentiated from the log scale. For
the bias-corrected RD these are the intervals of
[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
for the same contributions and `bootstrap_seed`. `inference = "wald"`
applies the first-order delta method to the same fold-centered
contributions, using the standard deviation \\\sqrt{\sum_i (g_i - \bar
g\_{b(i)})^2} / n\\, with log-scale intervals for RR and OR; this
mirrors influence-curve intervals for TMLE. The methodological
manuscript establishes the multiplier bootstrap for real-valued
outcomes, which covers the RD; the RR and OR intervals add the usual
delta-method step. With pooled matching (`matching_scope = "pooled"`)
the contributions are centered over the whole sample, and both interval
types are labeled experimental, as before 0.2.0.

**Models.** `outcome_model` is required. `"logit"` fits a logistic
regression separately in each training arm, by default with all
covariates as main effects; `outcome_formula` supplies another
right-hand side, such as `~ x1 + x2 + x1:x2`. `"gam"` fits binomial GAMs
as in
[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md).
`"rf"`, `"gbm"`, `"xgboost"`, and `"ranger"` return predicted event
probabilities, never class labels. `"intercept"` uses each training
arm's event rate, and `"unadjusted"` gives plain matching with zero
augmentation (no targeted variant). `gps_formula` supplies a right-hand
side for the `"logit"` GPS model, for example to add interactions.
Formulas may use only covariate columns. If a training arm contains only
events or only non-events, its predictions fall back to that arm's event
rate and the fold is recorded in the diagnostics with a warning.
Logistic-regression warnings (for example, fitted probabilities of 0
or 1) are collected and summarized.

Data handling, folds, matching scope and geometry, probability flooring,
the log-ratio reference and RNG restoration follow
[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md);
results of versions before 0.2.0 are reproduced with
`matching_scope = "pooled"`, `folds = 5`,
`fold_assignment = "stratified"` and `inference = "none"` (or
`"experimental_multiplier"` with `nboot = 500`). The outcome must be
numeric 0/1 or a factor with recognized binary labels (see
[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)),
with both values observed. The returned object also inherits from
`bcgpsm`, so
[`matching_design()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_design.md),
[`matching_diagnostics()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_diagnostics.md),
and [`nobs()`](https://rdrr.io/r/stats/nobs.html) work directly.

## See also

[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md),
[bcgpsm-binary-methods](https://leo-liuqiang.github.io/BC-GPSM/reference/bcgpsm-binary-methods.md),
[`matching_design()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_design.md)

## Examples

``` r
set.seed(1)
n <- 120
dat <- data.frame(
  trt = factor(rep(c("A", "B", "C"), each = 40)),
  x1 = rnorm(n),
  x2 = runif(n)
)
risk <- plogis(-0.6 + 0.5 * (dat$trt == "B") + 0.9 * (dat$trt == "C") +
  0.7 * dat$x1 - 0.4 * dat$x2)
dat$y <- rbinom(n, 1, risk)

fit <- BC.GPSM.binary(
  data = dat,
  treatment = 1,
  treatment_ref = "A",
  covariate = 2:3,
  outcome = 4,
  gps_model = "logit",
  outcome_model = "logit",
  folds = 2
)

fit
#> BC.GPSM binary-outcome fitted object
#> Observations: 120
#> Treatments:   A, B, C
#> References:   contrast A, log-ratio C
#> Events/arm:   A 14/40, B 13/40, C 25/40
#> Models:       GPS logit, outcome logit; 2 folds; match ratio 1
#> Primary:      bias_corrected
#> 
#> Marginal risks:
#>  treatment bias_corrected targeted
#>          A         0.3394   0.3379
#>          B         0.3195   0.3199
#>          C         0.7048   0.7053
#> 
#> Pairwise contrasts (bias_corrected):
#>  contrast scale estimate ci_lower ci_upper
#>       BvA    RD -0.01992  -0.3518   0.2707
#>       BvA    RR  0.94132   0.3219   2.8922
#>       BvA    OR  0.91377   0.1789   4.3659
#>       CvA    RD  0.36542   0.1084   0.6427
#>       CvA    RR  2.07673   0.8996   3.6680
#>       CvA    OR  4.64736   1.0284  14.7855
#>       CvB    RD  0.38533   0.1071   0.6907
#>       CvB    RR  2.20619   0.8152   4.2374
#>       CvB    OR  5.08592   0.8775  18.1864
#> 
#> Pairwise contrasts (targeted):
#>  contrast scale estimate ci_lower ci_upper
#>       BvA    RD  -0.0180  -0.3457   0.2803
#>       BvA    RR   0.9467   0.3010   3.0617
#>       BvA    OR   0.9216   0.1705   4.3008
#>       CvA    RD   0.3674   0.1172   0.6204
#>       CvA    RR   2.0875   0.8153   3.5772
#>       CvA    OR   4.6903   1.0302  13.5305
#>       CvB    RD   0.3854   0.1222   0.6727
#>       CvB    RR   2.2051   0.7523   4.1892
#>       CvB    OR   5.0890   0.9705  16.6692
#> 
#> Fold-centered multiplier intervals for the within-fold estimator (log scale for RR and OR); valid when the remaining matching bias is negligible.
coef(fit, scale = "risk")
#>         A         B         C 
#> 0.3393766 0.3194608 0.7047925 
coef(fit, scale = "OR")
#>       BvA       CvA       CvB 
#> 0.9137692 4.6473564 5.0859191 
coef(fit, scale = "OR", estimator = "targeted")
#>       BvA       CvA       CvB 
#> 0.9216498 4.6903138 5.0890411 
```
