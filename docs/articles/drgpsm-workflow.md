# BC.GPSM Fitted-Object Workflow

This article shows an end-to-end workflow for `BC.GPSM` (`BC-GPSM`),
including the standard R methods available for its fitted objects. The
example uses simulated data with three treatment groups, six baseline
covariates, and a continuous outcome.

From version 0.2.0,
[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
fits the estimator of the companion methodological manuscript (Zhang,
Liu and Liu, 2026) by default: two random cross-fitting folds, matching
within each evaluation fold on the unscaled log-ratio coordinates of the
generalized propensity score, bias correction with out-of-fold outcome
models, and fold-centered multiplier intervals. The earlier
[`dr_gpsm()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
name remains an alias of the same function. Historical replication
archives keep their producing package versions and original entry-point
name.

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
  outcome_model = "lm"
)

fit
#> BC.GPSM fitted object
#> Observations: 300
#> Treatments:  A, B, C
#> Contrast reference: A
#> Log-ratio reference: C
#> Matching: within each of 2 cross-fitting folds
#> 
#> Pairwise treatment contrasts (fold-centered multiplier 95% intervals):
#>  contrast estimate ci_lower ci_upper
#>       BvA   0.4216  0.08745   0.7836
#>       CvA   1.0080  0.66995   1.3647
#>       CvB   0.5864  0.22708   0.9844
#> 
#> Fold-centered multiplier intervals for the within-fold estimator; valid when the remaining matching bias is negligible. bias_aware_interval() widens them for a stated bias bound.
summary(fit)
#> BC.GPSM model summary
#> 
#> Call:
#> BC.GPSM(data = dat, treatment = 1, treatment_ref = "A", covariate = 2:7, 
#>     outcome = 8, gps_model = "logit", outcome_model = "lm")
#> 
#> Analysis sample:
#>   Observations: 300
#>   Treatment arms: A = 113, B = 86, C = 101
#>   Contrast reference: A
#> 
#> Estimator settings:
#>   GPS / outcome models: logit / lm
#>   Cross-fitting folds: 2 (random)
#>   Matching: gps, ratio = 1, within evaluation folds
#>   Log-ratio reference: C
#>   Fold-centered multiplier bootstrap: 999 exp draws, level 0.95
#> 
#> Pairwise treatment contrasts:
#>  contrast estimate ci_lower ci_upper
#>       BvA   0.4216  0.08745   0.7836
#>       CvA   1.0080  0.66995   1.3647
#>       CvB   0.5864  0.22708   0.9844
#> 
#> Fold-centered multiplier intervals for the within-fold estimator; valid when the remaining matching bias is negligible. bias_aware_interval() widens them for a stated bias bound.
```

The concise print method is intended for interactive work, while
[`summary()`](https://rdrr.io/r/base/summary.html) records the retained
sample size, treatment-arm counts, nuisance models, matching
specification, and multiplier-bootstrap settings. The three list names
remain available; `fit$ci_lower` and `fit$ci_upper` hold the
fold-centered multiplier intervals, and are NULL when
`inference = "none"`.

## Intervals and Bias-Aware Sensitivity

The intervals are basic multiplier intervals at `level` (0.95 by
default): the contributions are centered within folds and perturbed with
independent Exp(1) - 1 multipliers, holding the fitted models and
matches fixed. The methodological manuscript shows that they are
asymptotically valid when the remaining matching bias is negligible
relative to sampling error. With three or more treatments that bias can
be of the same order as the standard error unless the outcome model is
accurate, so the manuscript pairs the interval with a bias-aware
version.
[`bias_aware_interval()`](https://leo-liuqiang.github.io/BC-GPSM/reference/bias-aware.md)
widens each interval by $`\Delta D / h_0^\gamma + 2c`$, where $`D`$ is
the observed average match distance of the two arms (each distance
raised to the power $`\gamma`$, 1 by default), $`\Delta`$ bounds how
much the conditional mean residual can change over a log-ratio distance
of $`h_0`$, and $`c`$ bounds the error that can remain with exact
matches.
[`bias_aware_grid()`](https://leo-liuqiang.github.io/BC-GPSM/reference/bias-aware.md)
evaluates the manuscript’s grid, with $`\Delta`$ and $`c`$ as fractions
of the outcome standard deviation:

``` r

confint(fit)
#>          2.5 %    97.5 %
#> BvA 0.08744855 0.7836162
#> CvA 0.66995287 1.3646658
#> CvB 0.22707575 0.9843963
bias_aware_interval(fit, residual_change = 0.1 * sd(dat$y))
#>   contrast  estimate standard_lower standard_upper bias_distance     radius
#> 1      BvA 0.4215900     0.08744855      0.7836162     0.1493166 0.01854867
#> 2      CvA 1.0079596     0.66995287      1.3646658     0.1448932 0.01799917
#> 3      CvB 0.5863697     0.22707575      0.9843963     0.1546170 0.01920710
#>        lower     upper
#> 1 0.06889988 0.8021649
#> 2 0.65195369 1.3826650
#> 3 0.20786865 1.0036034
grid <- bias_aware_grid(fit)
grid[grid$contrast == "CvA", c("residual_change_sd", "approximation_error_sd",
                               "radius", "lower", "upper")]
#>    residual_change_sd approximation_error_sd      radius     lower    upper
#> 2                0.00                  0.000 0.000000000 0.6699529 1.364666
#> 5                0.05                  0.000 0.008999586 0.6609533 1.373665
#> 8                0.10                  0.000 0.017999172 0.6519537 1.382665
#> 11               0.00                  0.010 0.024844741 0.6451081 1.389511
#> 14               0.05                  0.010 0.033844327 0.6361085 1.398510
#> 17               0.10                  0.010 0.042843913 0.6271090 1.407510
#> 20               0.00                  0.025 0.062111853 0.6078410 1.426778
#> 23               0.05                  0.025 0.071111439 0.5988414 1.435777
#> 26               0.10                  0.025 0.080111025 0.5898418 1.444777
```

These bounds are assumptions of a sensitivity analysis, not quantities
the data estimate. `inference = "none"` returns point estimates only,
and [`confint()`](https://rdrr.io/r/stats/confint.html) never computes
intervals implicitly.

The pooled matching of versions before 0.2.0 remains available. The
following call reproduces those versions’ estimates; its intervals, if
requested, carry a warning because the manuscript’s results do not cover
pooled matching:

``` r

pooled_fit <- BC.GPSM(
  dat, treatment = 1, treatment_ref = "A", covariate = 2:7, outcome = 8,
  outcome_model = "lm", matching_scope = "pooled", folds = 5,
  fold_assignment = "stratified", inference = "none"
)
rbind(within_fold = coef(fit), pooled = coef(pooled_fit))
#>                   BvA      CvA       CvB
#> within_fold 0.4215900 1.007960 0.5863697
#> pooled      0.4165774 1.154252 0.7376742
```

## Reproducible Randomness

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

## Work with the Fitted Object

[`BC.GPSM()`](https://leo-liuqiang.github.io/BC-GPSM/reference/BC.GPSM.md)
returns an object with class `bcgpsm`. Standard R generics provide
stable interfaces for extracting, reporting, and plotting the results:

| Operation | Result |
|:---|:---|
| `print(fit)` | Pairwise estimates with their fold-centered multiplier intervals |
| `summary(fit)` | Analysis sample, treatment arms, nuisance models, matching, and bootstrap settings |
| `coef(fit)` | Named pairwise treatment-effect estimates |
| `confint(fit)` | Stored interval limits at the fitted level; errors for point-only fits |
| `nobs(fit)` | Number of observations retained for analysis |
| `as.data.frame(fit)` | Tidy one-row-per-contrast result table |
| `plot(fit)` | Treatment-contrast forest plot |

``` r

class(fit)
#> [1] "bcgpsm" "list"
coef(fit)
#>       BvA       CvA       CvB 
#> 0.4215900 1.0079596 0.5863697
confint(fit)
#>          2.5 %    97.5 %
#> BvA 0.08744855 0.7836162
#> CvA 0.66995287 1.3646658
#> CvB 0.22707575 0.9843963
nobs(fit)
#> [1] 300
as.data.frame(fit)
#>   contrast  estimate   ci_lower  ci_upper
#> 1      BvA 0.4215900 0.08744855 0.7836162
#> 2      CvA 1.0079596 0.66995287 1.3646658
#> 3      CvB 0.5863697 0.22707575 0.9843963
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
#> [1] 2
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
#> [1] 999
#> 
#> $inference
#> [1] "multiplier"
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
#> 
#> $matching_scope
#> [1] "fold"
#> 
#> $fold_assignment
#> [1] "random"
#> 
#> $alr_reference
#> [1] "C"
#> 
#> $level
#> [1] 0.95
```

Existing estimate extraction remains available. For example, the
standard coefficient extractor and the legacy estimate component contain
the same named vector:

``` r

identical(coef(fit), fit$estimate)
#> [1] TRUE
```

## Plot Treatment Contrasts

``` r

plot(fit)
```

![Point estimates and fold-centered multiplier intervals of the three
pairwise treatment contrasts, with a vertical reference line at
zero.](drgpsm-workflow_files/figure-html/plot-treatment-contrasts-1.png)

The example uses the default 999 multiplier draws; 2,000 to 4,000 draws
reduce Monte Carlo error in final interval endpoints. The intervals are
pointwise, and causal coverage requires negligible remaining bias as
well as the sampling approximation; the bias-aware interval above
addresses the former. Clustered and simultaneous inference are
unsupported.

## Inspect the Actual Matching Design

The revised development source retains the predictions and donors from
the fit. These accessors use those stored quantities without fitting
models or selecting matches again:

``` r

design <- matching_design(fit)
head(design$row_index)
#> [1] 1 2 3 4 5 6
head(design$fold_id)
#> [1] 2 1 2 2 2 2
head(design$matches$B)
#>      [,1]
#> [1,]   55
#> [2,]  279
#> [3,]    3
#> [4,]  107
#> [5,]   55
#> [6,]   61
diagnostics <- matching_diagnostics(fit)
diagnostics$balance_max
#>      covariate sample    abs_smd
#> 1          age  After 0.13905799
#> 2    biomarker  After 0.10036877
#> 3  clinicRural  After 0.10634840
#> 4  clinicUrban  After 0.10634840
#> 5     distance  After 0.07139003
#> 6     prior_tx  After 0.16035147
#> 7     severity  After 0.11730951
#> 8          age Before 0.18465670
#> 9    biomarker Before 0.21700342
#> 10 clinicRural Before 0.25683598
#> 11 clinicUrban Before 0.25683598
#> 12    distance Before 0.22634630
#> 13    prior_tx Before 0.22023213
#> 14    severity Before 0.13573839
diagnostics$probability_summary
#>   treatment    minimum       q01       q05    median proportion_below_0_05
#> 1         A 0.16300531 0.2108762 0.2364740 0.3733098                     0
#> 2         B 0.08519015 0.1271780 0.1480317 0.2929648                     0
#> 3         C 0.13945140 0.1612832 0.1880934 0.3242675                     0
#>   proportion_at_clip proportion_floor_applied
#> 1                  0                        0
#> 2                  0                        0
#> 3                  0                        0
diagnostics$match_distance_summary
#>   target     minimum        q25     median       q75       q95       q99
#> 1      A 0.002020764 0.05289560 0.09036629 0.1372460 0.2460560 0.5502179
#> 2      B 0.008185345 0.06657998 0.09828703 0.1392282 0.2594679 0.4508334
#> 3      C 0.002020764 0.05358615 0.09124708 0.1560498 0.2717869 0.3749778
#>     maximum
#> 1 0.8266918
#> 2 0.5178788
#> 3 0.6463573
diagnostics$reuse_summary
#>   target donors total_weight maximum_reuse_weight q95_reuse_weight
#> 1      A    113          300                   11                6
#> 2      B     86          300                   10                7
#> 3      C    101          300                    8                7
#>   q99_reuse_weight effective_sample_size top_one_percent_weight_share
#> 1             8.76              79.36508                   0.06666667
#> 2            10.00              64.65517                   0.03333333
#> 3             8.00              73.17073                   0.05333333
diagnostics$target_balance
#>    treatment   covariate sample         mean target_mean denominator
#> 1          A         age Before 50.425734777 50.27553126   7.5662381
#> 2          A   biomarker Before -0.046977153  0.01376880   0.7711092
#> 3          A    severity Before  0.100259197  0.03424884   0.9905006
#> 4          A    distance Before -0.082047313 -0.02328150   0.5725686
#> 5          A    prior_tx Before  0.575221239  0.52333333   0.5002898
#> 6          A clinicRural Before  0.592920354  0.53666667   0.4994869
#> 7          A clinicUrban Before  0.407079646  0.46333333   0.4994869
#> 8          A         age  After 50.248783419 50.27553126   7.5662381
#> 9          A   biomarker  After -0.025241942  0.01376880   0.7711092
#> 10         A    severity  After  0.096560466  0.03424884   0.9905006
#> 11         A    distance  After -0.023016296 -0.02328150   0.5725686
#> 12         A    prior_tx  After  0.546666667  0.52333333   0.5002898
#> 13         A clinicRural  After  0.526666667  0.53666667   0.4994869
#> 14         A clinicUrban  After  0.473333333  0.46333333   0.4994869
#> 15         B         age Before 50.911120783 50.27553126   7.5662381
#> 16         B   biomarker Before -0.021641253  0.01376880   0.7711092
#> 17         B    severity Before  0.029196768  0.03424884   0.9905006
#> 18         B    distance Before -0.028579350 -0.02328150   0.5725686
#> 19         B    prior_tx Before  0.523255814  0.52333333   0.5002898
#> 20         B clinicRural Before  0.465116279  0.53666667   0.4994869
#> 21         B clinicUrban Before  0.534883721  0.46333333   0.4994869
#> 22         B         age  After 50.543554532 50.27553126   7.5662381
#> 23         B   biomarker  After -0.049188398  0.01376880   0.7711092
#> 24         B    severity  After  0.095853018  0.03424884   0.9905006
#> 25         B    distance  After -0.000939643 -0.02328150   0.5725686
#> 26         B    prior_tx  After  0.513333333  0.52333333   0.5002898
#> 27         B clinicRural  After  0.506666667  0.53666667   0.4994869
#> 28         B clinicUrban  After  0.493333333  0.46333333   0.4994869
#> 29         C         age Before 49.566286726 50.27553126   7.5662381
#> 30         C   biomarker Before  0.111883224  0.01376880   0.7711092
#> 31         C    severity Before -0.035302575  0.03424884   0.9905006
#> 32         C    distance Before  0.046977440 -0.02328150   0.5725686
#> 33         C    prior_tx Before  0.465346535  0.52333333   0.5002898
#> 34         C clinicRural Before  0.534653465  0.53666667   0.4994869
#> 35         C clinicUrban Before  0.465346535  0.46333333   0.4994869
#> 36         C         age  After 49.530810786 50.27553126   7.5662381
#> 37         C   biomarker  After  0.031207493  0.01376880   0.7711092
#> 38         C    severity  After -0.018070088  0.03424884   0.9905006
#> 39         C    distance  After  0.017678342 -0.02328150   0.5725686
#> 40         C    prior_tx  After  0.466666667  0.52333333   0.5002898
#> 41         C clinicRural  After  0.560000000  0.53666667   0.4994869
#> 42         C clinicUrban  After  0.440000000  0.46333333   0.4994869
#>              smd      abs_smd
#> 1   0.0198518102 0.0198518102
#> 2  -0.0787773642 0.0787773642
#> 3   0.0666434325 0.0666434325
#> 4  -0.1026354070 0.1026354070
#> 5   0.1037157036 0.1037157036
#> 6   0.1126229446 0.1126229446
#> 7  -0.1126229446 0.1126229446
#> 8  -0.0035351565 0.0035351565
#> 9  -0.0505904210 0.0505904210
#> 10  0.0629092291 0.0629092291
#> 11  0.0004631766 0.0004631766
#> 12  0.0466396370 0.0466396370
#> 13 -0.0200205444 0.0200205444
#> 14  0.0200205444 0.0200205444
#> 15  0.0840033742 0.0840033742
#> 16 -0.0459209290 0.0459209290
#> 17 -0.0051005215 0.0051005215
#> 18 -0.0092527831 0.0092527831
#> 19 -0.0001549490 0.0001549490
#> 20 -0.1432477714 0.1432477714
#> 21  0.1432477714 0.1432477714
#> 22  0.0354235849 0.0354235849
#> 23 -0.0816449793 0.0816449793
#> 24  0.0621949959 0.0621949959
#> 25  0.0390203933 0.0390203933
#> 26 -0.0199884159 0.0199884159
#> 27 -0.0600616333 0.0600616333
#> 28  0.0600616333 0.0600616333
#> 29 -0.0937380667 0.0937380667
#> 30  0.1272380401 0.1272380401
#> 31 -0.0702184458 0.0702184458
#> 32  0.1227083202 0.1227083202
#> 33 -0.1159064247 0.1159064247
#> 34 -0.0040305386 0.0040305386
#> 35  0.0040305386 0.0040305386
#> 36 -0.0984267824 0.0984267824
#> 37  0.0226150770 0.0226150770
#> 38 -0.0528206904 0.0528206904
#> 39  0.0715369928 0.0715369928
#> 40 -0.1132676899 0.1132676899
#> 41  0.0467146037 0.0467146037
#> 42 -0.0467146037 0.0467146037
diagnostics$multiplier
#>   contrast conditional_sd  distribution
#> 1      BvA      0.1786188 exp or normal
#> 2      CvA      0.1749431 exp or normal
#> 3      CvB      0.1908766 exp or normal
#>                                                                                                             scope
#> 1 Conditional SD of the fold-centered contributions (the multiplier standard error of the within-fold estimator).
#> 2 Conditional SD of the fold-centered contributions (the multiplier standard error of the within-fold estimator).
#> 3 Conditional SD of the fold-centered contributions (the multiplier standard error of the within-fold estimator).
diagnostics$coordinate_summary
#>   coordinate        sd zero_variance near_constant
#> 1   loggps_A 0.5305566         FALSE         FALSE
#> 2   loggps_B 0.5374317         FALSE         FALSE
diagnostics$geometry_summary
#>   target duplicate_donor_coordinate_fraction zero_cross_arm_distance_fraction
#> 1      A                                   0                                0
#> 2      B                                   0                                0
#> 3      C                                   0                                0
#>   largest_donor_weight_share effective_sample_size_fraction
#> 1                 0.03666667                      0.7023458
#> 2                 0.03333333                      0.7518043
#> 3                 0.02666667                      0.7244627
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
identification. Within-fold matching resolves equal distances by the
lowest row index.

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
- `folds = 2` and within-fold matching (the defaults), as in the
  methodological manuscript;
- `boot_weight = "exp"` for Exp(1) - 1 multipliers.

`outcome_model` is required. `"intercept"` uses training-arm means
separately within folds; this adjustment need not cancel across folds.
`"unadjusted"` sets augmentation to zero. The deprecated `"none"` alias
selects `"intercept"` with a warning. Two random folds, within-fold
matching, exponential multipliers and fold-centered intervals are the
defaults. Each within-fold donor pool holds about n / `folds`
observations, so more folds lengthen the matches and increase the
matching bias. Multinomial weights are available only with pooled
matching.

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
| A fold has too few observations in an arm | Within-fold matching needs at least `match_ratio` donors of every arm in every fold; use `fold_assignment = "stratified"`, fewer folds, or more data. |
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
for each stored contrast contribution vector. For within-fold fits
`mean(g)` is the mean of each observation’s own fold, which gives the
multiplier standard error of the estimator; for pooled fits it is the
overall mean. It is available even when no intervals are requested.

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
