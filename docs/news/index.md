# Changelog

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
  explicit denominator and interpretation. Warn about zero/nearconstant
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
