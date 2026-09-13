# Prespecified simulation protocol

Protocol version 1.0, 2026-08-12

This protocol governs the next publication-grade validation of BC.GPSM. It was
written before the full Monte Carlo run. Pilot outputs are used only to verify
software execution, numerical feasibility, restart behavior, and runtime.

## 1. Objectives

The study will assess:

1. repeated-sampling bias and RMSE of pairwise superpopulation ATE estimates;
2. calibration and width of the package's 95% multiplier-bootstrap intervals;
3. sensitivity to nuisance-model misspecification;
4. sensitivity to overlap, treatment-arm imbalance, effect heterogeneity, and
   sample size;
5. numerical failures, warnings, and computational cost.

The primary estimator is `logit_lm`. The `logit_none` specification isolates
the contribution of outcome augmentation, and `gam_gam` is a prespecified
flexible-model sensitivity analysis.

## 2. Estimands

Treatments are A, B, and C. The target is the superpopulation average treatment
effect, not an effect restricted to the matched sample:

```text
theta_BvA = E{Y(B) - Y(A)} = 0.5
theta_CvA = E{Y(C) - Y(A)} = 1.0
theta_CvB = E{Y(C) - Y(B)} = 0.5
```

All three contrasts refer to the same target population. Empirical bias and
coverage are evaluated against these fixed truths. The generated-sample ATE is
also stored for diagnostic decomposition but is not substituted for the
prespecified superpopulation truth.

## 3. Covariates

The first three covariates are jointly normal with mean zero and covariance

```text
        X1    X2    X3
X1     1.0   0.3   0.2
X2     0.3   1.0  -0.1
X3     0.2  -0.1   1.0
```

The remaining covariates are mutually generated as

```text
X4 ~ Uniform(-sqrt(3), sqrt(3))
X5 = {ChiSquare(2) - 2} / 2
X6 ~ Bernoulli(0.5), with X6c = X6 - 0.5.
```

Thus X1 through X5 have mean zero and variance one, while X6c has mean zero.

## 4. Treatment assignment

Treatment probabilities are the row-wise softmax of `(0, eta_B, eta_C)`. Let
`s` be 0.45, 0.80, or 1.20 for good, moderate, or poor overlap. The linear
components are

```text
eta_B = alpha_B + s( 0.45 X1 - 0.35 X2 + 0.25 X3 + 0.20 X4 + 0.25 X6c )
eta_C = alpha_C + s(-0.35 X1 + 0.40 X2 + 0.20 X3 - 0.25 X4 + 0.20 X5  ).
```

Balanced allocation uses `(alpha_B, alpha_C) = (0, 0)`. The rare-C stress uses
`(0.15, -1.00)`. In nonlinear-GPS scenarios, the following terms are added:

```text
eta_B += s{ 0.35(X1^2 - 1) + 0.25 sin(X2) + 0.20(X1 X3 - 0.2) }
eta_C += s{-0.30(X2^2 - 1) + 0.25 sin(X4) - 0.20(X1 X2 - 0.3) }.
```

Consequently, multinomial logit with the six main effects is correctly
specified exactly when `gps_form = linear`.

## 5. Potential outcomes

The linear baseline response is

```text
m(X) = 1 + 0.60 X1 - 0.35 X2 + 0.25 X3
         + 0.20 X4 + 0.20 X5 - 0.25 X6c.
```

For nonlinear-outcome scenarios, add

```text
0.60(X1^2 - 1) + 0.45 sin(X2)
  + 0.35(X1 X3 - 0.2) + 0.20(X4^2 - 1).
```

Potential conditional means are

```text
mu_A(X) = m(X)
mu_B(X) = m(X) + tau_B(X)
mu_C(X) = m(X) + tau_C(X).
```

Constant-effect scenarios use `tau_B = 0.5` and `tau_C = 1.0`.
Heterogeneous-effect scenarios use

```text
tau_B(X) = 0.5 + 0.35 X1 + 0.20 X6c
tau_C(X) = 1.0 - 0.30 X2 + 0.25 X4.
```

Every added term has expectation zero under the covariate distribution, which
proves the three analytical ATEs in Section 2. The observed response is the
conditional mean for the assigned treatment plus an independent standard
normal error.

## 6. Scenario grid

The core grid crosses:

- sample size: 500 and 1,500;
- GPS form: linear and nonlinear;
- outcome form: linear and nonlinear;
- overlap: moderate and poor;
- balanced allocation and constant effects.

This produces 16 core cells. Six prespecified stress cells add, at both sample
sizes:

- rare treatment C with otherwise linear mechanisms;
- heterogeneous effects with otherwise linear mechanisms;
- the combined nonlinear, poor-overlap, rare-C, heterogeneous setting.

The full configuration therefore contains 22 cells. The six-row pilot
configuration separately covers all mechanism switches, including good
overlap, without duplicating the full factorial.

## 7. Estimator settings

All package methods use:

- five stratified cross-fitting folds in the full study;
- GPS matching with one donor per target treatment arm;
- exponential multiplier weights;
- 999 multiplier draws per fitted dataset;
- explicit and recorded data, fold, GPS, and outcome seeds;
- local committed BC.GPSM source, with its content fingerprint recorded.

The three prespecified methods are:

```text
logit_none  multinomial-logit GPS; no outcome augmentation
logit_lm    multinomial-logit GPS; within-arm linear outcome models
gam_gam     additive GAM GPS; within-arm additive GAM outcome models
```

In the four core nuisance cells, `logit_lm` has both working models correct,
only the outcome model correct, only the GPS model correct, or neither model
correct. GAM is not designated an oracle: the nonlinear mechanisms include
interactions that an additive GAM need not represent exactly.

## 8. Replications and precision

The full study requests 1,000 attempted scenario replications. At nominal
coverage 0.95, the binomial Monte Carlo standard error is approximately
0.0069. The framework reports plug-in Monte Carlo standard errors for coverage
and bias in every method-by-scenario-by-contrast cell.

The pilot uses two replications, two folds, and 49 multiplier draws. Its
coverage MCSE is approximately 0.154 and therefore cannot support performance
claims.

## 9. Performance measures

For each method, scenario, and contrast, the report contains:

- number attempted, successful, and failed;
- mean estimate and bias;
- empirical standard deviation;
- RMSE;
- mean interval-equivalent standard error and its ratio to empirical SD;
- empirical 95% interval coverage;
- mean and median interval width;
- Monte Carlo standard errors for bias and coverage;
- mean fitting time and warning count.

Scenario diagnostics include minimum treatment-arm sizes, mean minimum true
propensity, the proportions of all and observed true propensities below 0.05,
and normalized treatment-assignment entropy.

## 10. Failures and quality gates

Errors are retained as results and are never discarded silently. The
publication-readiness flag requires:

- all 22,000 expected replication checkpoints;
- no invalid checkpoints or duplicated result rows;
- all three prespecified methods and all 22 scenarios;
- at least 1,000 replications, 999 multiplier draws, and five folds;
- no captured warnings requiring review;
- no more than a 5% failure rate in any method-by-scenario cell;
- a committed, clean package source with a recorded Git commit;
- successful structural validation of every method-by-contrast result.

A cell exceeding the failure threshold will be reported with its error
distribution. It will not be removed or replaced post hoc. Any scientifically
necessary estimator change initiates a new package checkpoint and a new run.

## 11. Change control

The full run must use a new `run_id`. Once it starts, changes to the DGM,
scenario CSV, method CSV, package source, simulation code, R version, or
nuisance-package versions produce a different run signature and cannot reuse
the existing directory. Protocol amendments must be documented before a
replacement full run. No pilot estimate is eligible for a manuscript table or
figure.
