# Retrieve the design used by a BC.GPSM fit

Returns the actual out-of-fold predictions and donor graph retained
during fitting. No model or match is recomputed. The original three
result-list components are preserved; the design is stored as an
attribute.

## Usage

``` r
matching_design(object)
```

## Arguments

- object:

  A fitted `bcgpsm` object returned by
  [`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md).

## Value

A list with retained input `row_index`, `treatment`, `outcome`, and
`covariates`; evaluation `fold_id`; `probabilities_raw` and
`probabilities` (observations by treatments); `loggps_raw` and `loggps`
(observations by log-ratio coordinates, labelled in `coordinate_labels`
against `coordinate_reference`; `loggps` is capped only for pooled
matching); `outcome_predictions` (treatments by observations);
`matching_scope`; and the actual matching `coordinates` (unscaled for
within-fold matching, scaled or whitened for pooled matching). `matches`
and `distances` are lists by target treatment, each an observations by
donors matrix. Indices refer to retained rows; use `row_index` to map
them to the input. Target-arm observations store their own index and
distance zero in the first column, with remaining entries missing.
`reuse_counts` and `weights` are treatments by observations. Counts
exclude self use; target-arm weights are
`1 + reuse_counts / match_ratio`, and other weights are zero. Each
treatment's weights sum to the retained sample size. `psi` and `tau`
retain the treatment and contrast contributions, respectively.
`clipping` identifies the estimator's probability-floor and
coordinate-cap operations. `probabilities_raw` are the inputs returned
by
[`pmatch_fit_ps_fold()`](https://leo-liuqiang.github.io/BC-GPSM/reference/pmatch_fit_ps_fold.md);
learner-specific clamping may already have occurred. `bootstrap` records
the inference mode, multiplier scheme, actual draw count, level, seed
and starting RNG state (NULL if no intervals were requested). Coordinate
and geometry summaries record operational warning flags.

## Details

Saving the fitted object also saves its retained analysis variables and
observation-level design. Older objects without a stored design must be
refitted to use this accessor. Within-fold matching selects every donor
from the recipient's own fold and resolves equal distances by the lowest
row index. Pooled matching follows
[`RANN::nn2()`](https://jefferislab.github.io/RANN/reference/nn2.html)
on the supplied row order, so its exact ties need not be invariant to
reordering. Inspect the stored graph when ties matter.
