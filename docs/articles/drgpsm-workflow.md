# BC.GPSM Fitted-Object Workflow

This article shows an end-to-end workflow for `BC.GPSM` (`BC-GPSM`),
including the standard R methods available for its fitted objects. The
example uses simulated data with three treatment groups, six baseline
covariates, and a continuous outcome.

[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
is the preferred entry point in version 0.1.0.9002. The earlier
[`dr_gpsm()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
name remains an alias of the same function, so existing calls continue
to work. Historical replication archives keep their producing package
versions and original entry-point name.

``` r

library(BC.GPSM)
```

## Simulate Example Data

``` r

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

head(dat)
#>   trt      age   biomarker    severity   distance prior_tx clinic        y
#> 1   C 45.51619  0.10786082 -0.93005868  0.4646435        1  Rural 2.007534
#> 2   C 48.15858 -0.46528686 -0.60457237  0.2194214        0  Urban 2.981276
#> 3   B 62.46967 -0.57978839  1.04981690 -0.5512557        1  Rural 4.221387
#> 4   A 50.56407 -1.38954178  1.76295297  0.8323420        0  Urban 4.803756
#> 5   C 51.03430  0.13289695  1.13069590  0.6055220        1  Rural 5.526894
#> 6   A 63.72052  0.09334041 -0.04463277 -0.3751828        0  Urban 3.457639
```

## Fit the Main Estimator

Use
[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
for the cross-fitted estimator. In this example, treatment `A` is used
as the reference group, so contrast labels such as `BvA` mean the
estimated mean potential outcome under `B` minus the estimated mean
potential outcome under `A`.

``` r

fit <- BC.GPSM(
  data = dat,
  treatment = 1,
  treatment_ref = "A",
  covariate = 2:7,
  outcome = 8,
  gps_model = "logit",
  outcome_model = "lm",
  folds = 5,
  inference = "none"
)

fit
#> BC.GPSM fitted object
#> Observations: 300
#> Treatments:  A, B, C
#> GPS reference: A
#> 
#> Pairwise treatment contrasts (point estimates only):
#>  contrast estimate
#>       BvA   0.4166
#>       CvA   1.1543
#>       CvB   0.7377
#> 
#> Point estimates only; experimental multiplier inference was not requested.
summary(fit)
#> BC.GPSM model summary
#> 
#> Call:
#> BC.GPSM(data = dat, treatment = 1, treatment_ref = "A", covariate = 2:7, 
#>     outcome = 8, gps_model = "logit", outcome_model = "lm", folds = 5, 
#>     inference = "none")
#> 
#> Analysis sample:
#>   Observations: 300
#>   Treatment arms: A = 113, B = 86, C = 101
#>   GPS reference: A
#> 
#> Estimator settings:
#>   GPS / outcome models: logit / lm
#>   Cross-fitting folds: 5
#>   Matching: gps, ratio = 1
#>   Inference: none (point estimates only)
#> 
#> Pairwise treatment contrasts:
#>  contrast estimate
#>       BvA   0.4166
#>       CvA   1.1543
#>       CvB   0.7377
#> 
#> Point estimates only; experimental multiplier inference was not requested.
```

The concise print method is intended for interactive work, while
[`summary()`](https://rdrr.io/r/base/summary.html) records the retained
sample size, treatment-arm counts, nuisance models, matching
specification, and multiplier-bootstrap settings. The three list names
remain available; `fit$ci_lower` and `fit$ci_upper` are NULL unless
experimental inference was explicitly requested.

## Experimental Inference and Reproducible Randomness

Point estimates are the default.
[`confint()`](https://rdrr.io/r/stats/confint.html) never computes
intervals implicitly. To study the stored-contribution multiplier
procedure, explicitly opt in:

``` r

experimental_fit <- BC.GPSM(
  dat, treatment = 1, treatment_ref = "A", covariate = 2:7, outcome = 8,
  outcome_model = "lm", folds = 5,
  inference = "experimental_multiplier", nboot = 50,
  boot_weight = "exp", bootstrap_seed = 12345
)
#> Warning: Experimental nominal pointwise intervals: general bootstrap validity
#> for pooled matching remains unestablished.
confint(experimental_fit)
#>         2.5 %    97.5 %
#> BvA 0.1782816 0.7080546
#> CvA 0.8016098 1.4384901
#> CvB 0.3313897 1.0988185
```

This call warns that general bootstrap validity for pooled matching
remains unestablished. The small draw count illustrates the interface.
More draws reduce Monte Carlo error in conditional quantiles; they do
not validate inference. Print, summary and plot methods label requested
intervals as experimental.

`fold_seed`, `gps_seed`, `outcome_seed` and `bootstrap_seed` control
separate stages, and fitting restores the caller’s RNG state even after
an error. Use `fold_id` to supply consecutive integer labels for all
original input rows; complete-case filtering subsets these labels. Every
retained evaluation fold must be nonempty and every training split must
contain all treatments. A held-out fold need not contain all treatments.
Explicit `folds` must agree with the labels. `bootstrap_seed = NULL`
deliberately continues the post-learner RNG stream for legacy
reproduction and makes draws sensitive to learner RNG consumption.

Binary numeric outcomes use 0/1. Recognized factor event labels are `1`,
`yes`, `true`, `case`, `event` or `one`, with corresponding negative
labels `0`, `no`, `false`, `control`, `non-event`, `nonevent` or `zero`,
ignoring case. Factor order does not change the event; the same numeric
mapping is used before both nuisance fitting and matching. Other factor
labels require explicit numeric 0/1 encoding.

## Work with the Fitted Object

[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
returns an object with class `bcgpsm`. Standard R generics provide
stable interfaces for extracting, reporting, and plotting the results:

| Operation | Result |
|:---|:---|
| `print(fit)` | Pairwise estimates, with experimental limits only if requested |
| `summary(fit)` | Analysis sample, treatment arms, nuisance models, matching, and bootstrap settings |
| `coef(fit)` | Named pairwise treatment-effect estimates |
| `confint(fit)` | Stored experimental limits after opt-in; errors for point-only fits |
| `nobs(fit)` | Number of observations retained for analysis |
| `as.data.frame(fit)` | Tidy one-row-per-contrast result table |
| `plot(fit)` | Treatment-contrast forest plot |

``` r

class(fit)
#> [1] "bcgpsm" "list"
coef(fit)
#>       BvA       CvA       CvB 
#> 0.4165774 1.1542516 0.7376742
# No confidence limits are present in this point-only fit.
nobs(fit)
#> [1] 300
as.data.frame(fit)
#>   contrast  estimate
#> 1      BvA 0.4165774
#> 2      CvA 1.1542516
#> 3      CvB 0.7376742
```

The fitted object retains metadata and the observation-level matching
design, including the analysis variables. Its structured summary can be
inspected programmatically:

``` r

fit_summary <- summary(fit)
fit_summary$arm_counts
#> 
#>   A   B   C 
#> 113  86 101
fit_summary$settings
#> $gps_model
#> [1] "logit"
#> 
#> $outcome_model
#> [1] "lm"
#> 
#> $folds
#> [1] 5
#> 
#> $fold_seed
#> [1] 12345
#> 
#> $fold_id_supplied
#> [1] FALSE
#> 
#> $match_on
#> [1] "gps"
#> 
#> $cov_distance
#> [1] "mahalanobis"
#> 
#> $standardize
#> [1] FALSE
#> 
#> $match_ratio
#> [1] 1
#> 
#> $nboot
#> [1] 0
#> 
#> $inference
#> [1] "none"
#> 
#> $bootstrap_seed
#> [1] 12345
#> 
#> $boot_weight
#> [1] "exp"
#> 
#> $gps_tune
#> [1] FALSE
#> 
#> $gps_seed
#> [1] 12345
#> 
#> $outcome_tune
#> [1] FALSE
#> 
#> $outcome_seed
#> [1] 12345
#> 
#> $gps_params
#> NULL
#> 
#> $outcome_params
#> NULL
#> 
#> $two_step_calibration
#> [1] FALSE
#> 
#> $calib_shrinkage
#> [1] 1
```

Existing estimate extraction remains available. Scripts that require
interval bounds must now request experimental inference explicitly. For
example, the standard coefficient extractor and the legacy estimate
component contain the same named vector:

``` r

identical(coef(fit), fit$estimate)
#> [1] TRUE
```

## Plot Treatment Contrasts

``` r

plot(fit)
```

![Point estimates of the three pairwise treatment contrasts and a
vertical reference line at
zero.](drgpsm-workflow_files/figure-html/plot-treatment-contrasts-1.png)

The smaller bootstrap count above keeps the example quick to run. The
primary manuscript applications use five folds and 4,000 exponential
draws. Larger counts reduce Monte Carlo error in interval endpoints;
they do not establish statistical validity. The intervals are nominal
and pointwise. General variance and bootstrap validity for the
implemented pooled estimator remain unestablished, and causal coverage
requires a valid sampling approximation as well as negligible remaining
bias. The unpublished methodological manuscript permits full-sample
matching under explicit stability conditions. Those conditions,
including the stronger requirements for inference, have not been
verified for the package’s pooled fold-specific predictions. Clustered
and simultaneous inference are unsupported.

## Inspect the Actual Matching Design

The revised development source retains the predictions and donors from
the fit. These accessors use those stored quantities without fitting
models or selecting matches again:

``` r

design <- matching_design(fit)
head(design$row_index)
#> [1] 1 2 3 4 5 6
head(design$fold_id)
#> [1] 5 5 1 4 3 2
head(design$matches$B)
#>      [,1]
#> [1,]   11
#> [2,]  235
#> [3,]    3
#> [4,]  235
#> [5,]  103
#> [6,]  102
diagnostics <- matching_diagnostics(fit)
diagnostics$balance_max
#>      covariate sample    abs_smd
#> 1          age  After 0.21304311
#> 2    biomarker  After 0.17487335
#> 3  clinicRural  After 0.30813975
#> 4  clinicUrban  After 0.30813975
#> 5     distance  After 0.12699241
#> 6     prior_tx  After 0.14698885
#> 7     severity  After 0.05059252
#> 8          age Before 0.18465670
#> 9    biomarker Before 0.21700342
#> 10 clinicRural Before 0.25683598
#> 11 clinicUrban Before 0.25683598
#> 12    distance Before 0.22634630
#> 13    prior_tx Before 0.22023213
#> 14    severity Before 0.13573839
diagnostics$probability_summary
#>   treatment   minimum       q01       q05    median proportion_below_0_05
#> 1         A 0.1748560 0.2145578 0.2412966 0.3727147                     0
#> 2         B 0.1156732 0.1598228 0.1908970 0.2906836                     0
#> 3         C 0.1500536 0.1828240 0.2154516 0.3308469                     0
#>   proportion_at_clip proportion_floor_applied
#> 1                  0                        0
#> 2                  0                        0
#> 3                  0                        0
diagnostics$match_distance_summary
#>   target     minimum        q25    median       q75       q95       q99
#> 1      A 0.018649977 0.08768917 0.1421730 0.2306022 0.5255651 0.6745991
#> 2      B 0.004442082 0.09952911 0.1582764 0.2398393 0.5499483 0.7190065
#> 3      C 0.004442082 0.08473579 0.1441486 0.2417211 0.5676332 0.8750414
#>     maximum
#> 1 0.9841406
#> 2 1.1940994
#> 3 1.3907888
diagnostics$reuse_summary
#>   target donors total_weight maximum_reuse_weight q95_reuse_weight
#> 1      A    113          300                    9             6.00
#> 2      B     86          300                   11             7.75
#> 3      C    101          300                    9             6.00
#>   q99_reuse_weight effective_sample_size top_one_percent_weight_share
#> 1             6.88              85.71429                   0.05333333
#> 2            10.15              60.48387                   0.03666667
#> 3             8.00              74.25743                   0.05666667
diagnostics$target_balance
#>    treatment   covariate sample         mean target_mean denominator
#> 1          A         age Before 50.425734777 50.27553126   7.5662381
#> 2          A   biomarker Before -0.046977153  0.01376880   0.7711092
#> 3          A    severity Before  0.100259197  0.03424884   0.9905006
#> 4          A    distance Before -0.082047313 -0.02328150   0.5725686
#> 5          A    prior_tx Before  0.575221239  0.52333333   0.5002898
#> 6          A clinicRural Before  0.592920354  0.53666667   0.4994869
#> 7          A clinicUrban Before  0.407079646  0.46333333   0.4994869
#> 8          A         age  After 49.889825167 50.27553126   7.5662381
#> 9          A   biomarker  After  0.041297134  0.01376880   0.7711092
#> 10         A    severity  After  0.017401255  0.03424884   0.9905006
#> 11         A    distance  After -0.080869493 -0.02328150   0.5725686
#> 12         A    prior_tx  After  0.583333333  0.52333333   0.5002898
#> 13         A clinicRural  After  0.563333333  0.53666667   0.4994869
#> 14         A clinicUrban  After  0.436666667  0.46333333   0.4994869
#> 15         B         age Before 50.911120783 50.27553126   7.5662381
#> 16         B   biomarker Before -0.021641253  0.01376880   0.7711092
#> 17         B    severity Before  0.029196768  0.03424884   0.9905006
#> 18         B    distance Before -0.028579350 -0.02328150   0.5725686
#> 19         B    prior_tx Before  0.523255814  0.52333333   0.5002898
#> 20         B clinicRural Before  0.465116279  0.53666667   0.4994869
#> 21         B clinicUrban Before  0.534883721  0.46333333   0.4994869
#> 22         B         age  After 50.944755242 50.27553126   7.5662381
#> 23         B   biomarker  After -0.020551231  0.01376880   0.7711092
#> 24         B    severity  After  0.067691982  0.03424884   0.9905006
#> 25         B    distance  After -0.047505427 -0.02328150   0.5725686
#> 26         B    prior_tx  After  0.550000000  0.52333333   0.5002898
#> 27         B clinicRural  After  0.410000000  0.53666667   0.4994869
#> 28         B clinicUrban  After  0.590000000  0.46333333   0.4994869
#> 29         C         age Before 49.566286726 50.27553126   7.5662381
#> 30         C   biomarker Before  0.111883224  0.01376880   0.7711092
#> 31         C    severity Before -0.035302575  0.03424884   0.9905006
#> 32         C    distance Before  0.046977440 -0.02328150   0.5725686
#> 33         C    prior_tx Before  0.465346535  0.52333333   0.5002898
#> 34         C clinicRural Before  0.534653465  0.53666667   0.4994869
#> 35         C clinicUrban Before  0.465346535  0.46333333   0.4994869
#> 36         C         age  After 49.393186195 50.27553126   7.5662381
#> 37         C   biomarker  After  0.119523213  0.01376880   0.7711092
#> 38         C    severity  After  0.067927947  0.03424884   0.9905006
#> 39         C    distance  After -0.008479691 -0.02328150   0.5725686
#> 40         C    prior_tx  After  0.510000000  0.52333333   0.5002898
#> 41         C clinicRural  After  0.530000000  0.53666667   0.4994869
#> 42         C clinicUrban  After  0.470000000  0.46333333   0.4994869
#>             smd     abs_smd
#> 1   0.019851810 0.019851810
#> 2  -0.078777364 0.078777364
#> 3   0.066643433 0.066643433
#> 4  -0.102635407 0.102635407
#> 5   0.103715704 0.103715704
#> 6   0.112622945 0.112622945
#> 7  -0.112622945 0.112622945
#> 8  -0.050977260 0.050977260
#> 9   0.035699659 0.035699659
#> 10 -0.017009159 0.017009159
#> 11 -0.100578326 0.100578326
#> 12  0.119930495 0.119930495
#> 13  0.053388118 0.053388118
#> 14 -0.053388118 0.053388118
#> 15  0.084003374 0.084003374
#> 16 -0.045920929 0.045920929
#> 17 -0.005100522 0.005100522
#> 18 -0.009252783 0.009252783
#> 19 -0.000154949 0.000154949
#> 20 -0.143247771 0.143247771
#> 21  0.143247771 0.143247771
#> 22  0.088448709 0.088448709
#> 23 -0.044507352 0.044507352
#> 24  0.033763881 0.033763881
#> 25 -0.042307469 0.042307469
#> 26  0.053302442 0.053302442
#> 27 -0.253593563 0.253593563
#> 28  0.253593563 0.253593563
#> 29 -0.093738067 0.093738067
#> 30  0.127238040 0.127238040
#> 31 -0.070218446 0.070218446
#> 32  0.122708320 0.122708320
#> 33 -0.115906425 0.115906425
#> 34 -0.004030539 0.004030539
#> 35  0.004030539 0.004030539
#> 36 -0.116616085 0.116616085
#> 37  0.137145830 0.137145830
#> 38  0.034002110 0.034002110
#> 39  0.025851583 0.025851583
#> 40 -0.026651221 0.026651221
#> 41 -0.013347030 0.013347030
#> 42  0.013347030 0.013347030
diagnostics$multiplier
#>   contrast conditional_sd    distribution
#> 1      BvA      0.1681643 exp or multinom
#> 2      CvA      0.1790137 exp or multinom
#> 3      CvB      0.2026443 exp or multinom
#>                                                                                           scope
#> 1 Exact conditional variation of frozen contributions; not a validated sampling standard error.
#> 2 Exact conditional variation of frozen contributions; not a validated sampling standard error.
#> 3 Exact conditional variation of frozen contributions; not a validated sampling standard error.
diagnostics$coordinate_summary
#>   coordinate        sd zero_variance near_constant
#> 1   loggps_B 0.3766828         FALSE         FALSE
#> 2   loggps_C 0.4540120         FALSE         FALSE
diagnostics$geometry_summary
#>   target duplicate_donor_coordinate_fraction zero_cross_arm_distance_fraction
#> 1      A                                   0                                0
#> 2      B                                   0                                0
#> 3      C                                   0                                0
#>   largest_donor_weight_share effective_sample_size_fraction
#> 1                 0.03000000                      0.7585335
#> 2                 0.03666667                      0.7033008
#> 3                 0.03000000                      0.7352220
#>   high_duplicate_coordinates high_concentration
#> 1                      FALSE              FALSE
#> 2                      FALSE              FALSE
#> 3                      FALSE              FALSE
```

Donor indices refer to the retained data; `design$row_index` maps them
back to input rows. An observation’s weight in its own treatment arm is
one plus its cross-arm reuse count divided by the number of donors. The
weights for each target arm sum to the analysis sample size, including
when `match_ratio > 1`. Balance compares the corresponding weighted
covariate means using fixed pre-match pooled standard deviations. It
describes the matching design, not outcome-regression adjustment or
identification. Equal-distance donors follow the `RANN` implementation
and input row order.

``` r

ggplot2::ggplot(diagnostics$balance_max,
                ggplot2::aes(x = abs_smd, y = covariate, shape = sample)) +
  ggplot2::geom_point() +
  ggplot2::labs(x = "Maximum pairwise absolute SMD", y = NULL, shape = NULL) +
  ggplot2::theme_minimal()
```

![Maximum pairwise absolute standardized mean differences before
matching and under the actual retained donor
weights.](drgpsm-workflow_files/figure-html/retained-balance-1.png)

## Inspect GPS Overlap

[`gps_pre_process()`](https://leo-liuqiang.github.io/BC-GPSM/reference/gps_pre_process.md)
can fit a full-sample diagnostic GPS model and add `gps_` and `loggps_`
columns. These diagnostic scores are useful for visualizing overlap;
[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
uses cross-fitted GPS values internally. To inspect the actual fitted
coordinates, use `diagnostics$overlap_coordinates` above.

``` r

gps_dat <- gps_pre_process(
  data = dat,
  treatment = 1,
  treatment_ref = "A",
  covariate = 2:7,
  gps_model = "logit"
)

gps_histogram(gps_dat, bins = 20)
```

![Overlaid generalized propensity score histograms for treatment groups
A, B, and C.](drgpsm-workflow_files/figure-html/gps-diagnostic-1.png)

## Check Covariate Balance

Use
[`balance_check_plot()`](https://leo-liuqiang.github.io/BC-GPSM/reference/balance_check_plot.md)
to compare pairwise covariate balance before and after nearest-neighbor
matching. The plot reports absolute standardized mean differences;
smaller values indicate better balance. The example standardizes
covariates before matching so that variables on different scales
contribute comparably to the matching distance. This helper constructs
separate pair-specific matches. Use
`matching_diagnostics(fit)$balance_pairwise` for balance in the actual
retained multi-treatment design.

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

![Love plot comparing absolute standardized mean differences before and
after covariate
matching.](drgpsm-workflow_files/figure-html/balance-check-1.png)

The same function can also use existing `loggps_*` columns. For example,
after creating `gps_dat` above:

``` r

balance_check_plot(
  data = gps_dat,
  treatment = 1,
  treatment_ref = "A",
  covariate = 2:7,
  match_on = "gps",
  fit_gps = FALSE
)
```

## Choosing Options

Start with transparent models:

- `gps_model = "logit"` for multinomial logistic GPS estimation;
- `outcome_model = "lm"` for a simple outcome-regression adjustment;
- `treatment_ref` set explicitly when a natural control group exists;
- `boot_weight = "exp"` for the empirically evaluated multiplier
  procedure.

`outcome_model` is required. `"intercept"` uses training-arm means
separately within folds; this adjustment need not cancel across folds.
`"unadjusted"` sets augmentation to zero. The deprecated `"none"` alias
selects `"intercept"` with a warning. Five folds, exponential weights
and point-only inference are the defaults. Multinomial weights remain
experimental.

Then compare sensitivity to more flexible nuisance models such as `gbm`,
`rf`, or `gam` when the sample size is large enough to support them.

## Optional Learners and Tuning

The baseline `logit + lm` workflow does not require the optional
modeling stack. Install only the packages needed by the selected model
or tuning path:

``` r

install.packages(c(
  "gbm", "mgcv", "VGAM", "randomForest", "glmnet",
  "caret", "ModelMetrics", "pROC", "foreach"
))
```

`xgboost` and `ranger` provide additional GPS and outcome-model
backends:

``` r

install.packages(c("xgboost", "ranger"))
```

These two backends are experimental and remain under active testing. For
now, use them as sensitivity analyses and report their package versions
and model settings whenever results are shared.

## Common Input Errors

[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
validates common problems before fitting the nuisance models:

| Message mentions | Resolution |
|:---|:---|
| Missing values in `outcome` | Remove or impute missing outcomes before fitting. |
| Too few observations for `folds` | Reduce `folds`, combine or remove the rare treatment arm, or use more data. |
| Too few donors for `match_ratio` | Reduce `match_ratio` or increase the affected treatment arm. |
| A nonnumeric outcome with `outcome_model = "lm"` | Encode binary outcomes as numeric 0/1, or select a model that supports factor outcomes. |
| A required optional package | Install the package named in the error and rerun the call. |

These checks concern whether the software can fit the requested
analysis. They do not replace overlap, balance, or model-adequacy
diagnostics.

## Reading Design Diagnostics

Pairwise balance compares donor-weighted arms with a fixed,
pair-specific pre-match pooled within-arm SD. `target_balance`
separately compares every arm with the unweighted pooled-target mean,
using the unweighted pooled-target sample SD for all arms and both
before/after stages. Weights summing to the target sample size do not
establish representativeness. Zero denominators give zero SMD for zero
differences and infinite SMD otherwise.

`multiplier$conditional_sd` is exactly `sqrt(sum((g - mean(g))^2)) / n`
for each stored contrast contribution vector, for both exponential and
multinomial centered weights. This is conditional variation of frozen
contributions, not a validated sampling standard error. It is available
even when no intervals are requested.

Zero-variance GPS coordinates contribute zero distance; nonzero scaling
and RANN’s existing tie selection are unchanged. Nearconstant
coordinates are flagged when their positive SD is at most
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
