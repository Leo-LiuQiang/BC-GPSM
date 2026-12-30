# Changelog

## BC.GPSM 0.2.0

### The within-fold estimator is now the default

- [`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
  and
  [`BC.GPSM.binary()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.binary.md)
  now fit the estimator of the companion methodological manuscript
  (Zhang, Liu and Liu, 2026) by default:
  - two cross-fitting folds (`folds = 2`), assigned at random
    (`fold_assignment = "random"`);
  - every observation matched only to observations in its own evaluation
    fold (`matching_scope = "fold"`);
  - matching on the unscaled, uncapped log-ratio coordinates of the GPS,
    with probabilities floored at `1e-12`;
  - a log-ratio reference `alr_reference` (default: the last treatment
    level), separate from the contrast reference `treatment_ref`;
  - equal distances resolved by the lowest row index.
- Given the same folds and nuisance predictions, the default reproduces
  the manuscript’s reference implementation exactly, including its
  multiplier intervals for the same seed.
- Intervals are now computed by default (`inference = "multiplier"`).
  They are basic multiplier intervals from contributions centered within
  folds, with Exp(1) - 1 multipliers (or N(0, 1),
  `boot_weight = "normal"`), 999 draws by default (`nboot = 999`), and a
  new `level` argument.
  [`BC.GPSM.binary()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.binary.md)
  also offers fold-centered delta-method intervals
  (`inference = "wald"`). `inference = "none"` returns point estimates
  only.
- New
  [`bias_aware_interval()`](https://leo-liuqiang.github.io/BC-GPSM/reference/bias-aware.md),
  [`bias_aware_grid()`](https://leo-liuqiang.github.io/BC-GPSM/reference/bias-aware.md)
  and
  [`bias_distance()`](https://leo-liuqiang.github.io/BC-GPSM/reference/bias-aware.md)
  widen the multiplier intervals for a stated bound on the matching
  bias, following the manuscript’s bias-aware interval.
- The bias-aware radius divides `residual_change` by `h0^gamma`, as the
  manuscript’s smoothness bound requires. Earlier snapshots of 0.2.0 on
  GitHub divided by `h0`, which gives the same radius only when
  `gamma = 1` or `h0 = 1` (the defaults).
- Within-fold matching needs at least `match_ratio` observations of
  every arm in every fold; an informative error says so.

### Reproducing earlier results

- `matching_scope = "pooled"` keeps the previous estimator: one match
  over the pooled out-of-fold predictions, a `1e-6` probability floor,
  log-ratios relative to `treatment_ref` capped at +/-10 and
  standardized, RANN tie order, and globally centered multipliers
  labeled experimental.
- Results of 0.1.0.9003 and earlier are reproduced exactly with
  `matching_scope = "pooled"`, `folds = 5`,
  `fold_assignment = "stratified"` and `inference = "none"`, or
  `inference = "experimental_multiplier"` with `nboot = 500` for their
  intervals. `two_step_calibration` and multinomial weights remain
  available only with pooled matching.

### Other changes

- Both estimators now pass matching coordinates separately from the
  input data. In pooled matching, a generated name such as `loggps_B`
  could overwrite an outcome or covariate with that name and change the
  estimates.

- Untuned logit GPS fits now accept an explicit `trace` setting in
  `gps_params$logit` without passing the argument twice.

- The estimators share fold assignment, score transformation, matching
  and design construction. Histogram data retain their tibble format
  with fewer package dependencies.

- [`gps_matching()`](https://leo-liuqiang.github.io/BC-GPSM/reference/gps_matching.md)
  gains `fold_id`, `coordinates`, `scale_coordinates` and `ties`; its
  defaults are unchanged.

- [`confint()`](https://rdrr.io/r/stats/confint.html) returns the
  intervals at the fitted level. Print and summary methods report the
  matching scope, fold assignment and log-ratio reference.
  [`matching_diagnostics()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_diagnostics.md)
  reports the fold-centered multiplier standard deviation for
  within-fold fits.

- The documentation now describes the methodological manuscript of 26
  November 2026, which analyses the within-fold estimator. The earlier
  statement that it permits full-sample matching under stability
  conditions has been removed.

- [`print()`](https://rdrr.io/r/base/print.html) of a
  [`BC.GPSM.binary()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.binary.md)
  fit now shows the contrast reference and the log-ratio reference; it
  previously called the contrast reference the GPS reference.

### Parallel computing

- `BC.GPSM(outcome_model = "gbm")` now passes `n.cores = 1` to gbm by
  default, as the GBM score model and
  [`BC.GPSM.binary()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.binary.md)
  already did. With gbm’s own default (`n.cores = NULL`), every arm and
  fold started a cluster of all detected cores, which made fits much
  slower; on a shared node
  [`parallel::detectCores()`](https://rdrr.io/r/parallel/detectCores.html)
  counts the whole node, not the job’s allocation. GBM-outcome estimates
  change slightly, because serial cross-validation uses the
  random-number stream differently; they remain reproducible. Like the
  other GBM fits, gbm now prints a `CV: k` line for each
  cross-validation fold. Set
  `outcome_params = list(gbm = list(n.cores = ...))` to run the
  cross-validation in parallel.
- [`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
  and
  [`BC.GPSM.binary()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.binary.md)
  no longer call
  [`foreach::registerDoSEQ()`](https://rdrr.io/pkg/foreach/man/registerDoSEQ.html),
  which replaced any parallel backend the caller had registered and
  never restored it. Tuning with the package’s default `trainControl()`
  settings stays serial (`allowParallel = FALSE`), so estimates do not
  change. A `trainControl()` you supply is used as given: with caret’s
  default `allowParallel = TRUE`, caret runs its resampling on the
  backend you registered.

### Binary outcomes and an xgboost fix

- Fix `gps_model = "xgboost"` with xgboost 3.x. Its
  [`predict()`](https://rdrr.io/r/stats/predict.html) already returns
  the multiclass probabilities as an n x K matrix, which the GPS backend
  reshaped a second time, scrambling the rows: the fitted GPS was
  unrelated to the covariates (rank correlation with the true GPS about
  0 in simulations), and row renormalization hid it. Both
  [`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
  and
  [`BC.GPSM.binary()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.binary.md)
  were affected. Results with xgboost \< 3, and with every other GPS
  model, are unchanged. A new test checks the GPS against the truth.

- Add
  [`BC.GPSM.binary()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.binary.md)
  for binary outcomes. It uses the same cross-fitted GPS matching as
  [`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
  with probability outcome models (logistic regression with optional
  `outcome_formula`, GAM, random forest, GBM, XGBoost, ranger) and
  reports treatment-specific marginal risks, risk differences, risk
  ratios and marginal odds ratios. The bias-corrected risk difference
  equals the
  [`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
  ATE for identical settings. A bounded, TMLE-style targeted variant
  (matching-weighted logistic fluctuation) is computed alongside.
  Boundary cases are flagged rather than clipped. Intervals follow
  [`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
  (fold-centered multiplier intervals by default, or delta-method
  intervals with `inference = "wald"`), on the log scale for ratios.
  Fitted objects inherit from `bcgpsm`, so
  [`matching_design()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_design.md),
  [`matching_diagnostics()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_diagnostics.md)
  and the bias-aware functions apply.

## BC.GPSM 0.1.0.9002

- Introduce
  [`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
  as the preferred entry point.
  [`dr_gpsm()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
  remains a fully compatible exported alias of the same function, with
  unchanged arguments, defaults, numerical calculations, warnings and
  RNG behavior.
- Preserve the chosen entry-point name in explicit and
  namespace-qualified stored calls. Function-object
  [`do.call()`](https://rdrr.io/r/base/do.call.html) calls keep the
  compact legacy `dr_gpsm` label because the original alias cannot be
  recovered.
- Update current examples and reference documentation to the preferred
  name. Frozen replication archives continue to use their producing
  versions (0.1.0.9000 and 0.1.0.9001) and the original
  [`dr_gpsm()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
  interface.

## BC.GPSM 0.1.0.9001

Research revision: pooled matching with point estimation by default and
experimental multiplier inference available only by explicit opt-in.

- Require an explicit outcome model. `intercept` names the previous
  training-arm mean adjustment; `unadjusted` sets augmentation to zero.
  `none` remains a deprecated alias for `intercept`, with a warning.
- Default to five folds and exponential weights. Point-only inference is
  now the default: the three list names remain, with NULL interval
  bounds. `inference = "experimental_multiplier"` is an explicit
  experimental opt-in. Printing, summaries, plots and confidence-limit
  extraction distinguish these states without computing intervals
  implicitly.
- Add original-row `fold_id` and independent `bootstrap_seed`; restore
  caller RNG state. Explicit `bootstrap_seed = NULL` retains
  post-learner continuation for reproducing legacy records. Apply one
  binary event mapping before both nuisance fitting and matching.
- Add pooled-target balance and exact conditional multiplier SD, with
  explicit denominator and interpretation. Warn about zero/near-constant
  coordinates, duplicate coordinates and severe concentration; existing
  RANN ties and all nonzero coordinate scaling remain unchanged. Label
  legacy diagnostics.
- Test own-arm retention for multiple donors and ties,
  recipient/reallocation identities, original-row folds, RNG isolation,
  serialization, binary coding, point-only methods and independent
  diagnostic formulas.

## BC.GPSM 0.1.0.9000

Historical development behavior below is superseded where noted in
0.1.0.9001.

- Corrected the Cholesky orientation for Mahalanobis matching in both
  exported matching paths. Independent distance and donor tests cover
  the correction; GPS matching behavior is unchanged.
- Fixed default logit preprocessing for binary treatments and either
  reference.
- Fixed multiclass logit predictions for a single evaluation observation
  in
  [`pmatch_fit_ps_fold()`](https://leo-liuqiang.github.io/BC-GPSM/reference/pmatch_fit_ps_fold.md);
  binary and ordinary multi-row predictions are unchanged.
- Added
  [`matching_design()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_design.md)
  and
  [`matching_diagnostics()`](https://leo-liuqiang.github.io/BC-GPSM/reference/matching_diagnostics.md)
  to expose actual folds, predictions, donors, distances, reuse weights,
  and contribution vectors. Fitted objects now retain the analysis
  variables as well as the design. Multi-donor diagnostic weights
  include self contribution once.
- Documented intercept-only `outcome_model = "none"`, experimental
  multinomial weights, equal-distance donor behavior, and unresolved
  general validity of the pooled estimator’s nominal pointwise
  intervals. Fit displays expose that inference scope. Numerical
  defaults are unchanged.
- [`dr_gpsm()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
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
  random seeds.

## BC.GPSM 0.1.0

### Initial development version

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
