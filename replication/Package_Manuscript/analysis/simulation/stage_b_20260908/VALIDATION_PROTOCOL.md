# Stage B targeted validation protocol

Version 1.0; fixed 2026-09-08 before full simulation. This concrete protocol was fixed for the targeted study. Pilot results assess execution and runtime only; their distinct seeds and output directory exclude them from the full study.

## Question and scope

Evaluate the existing pooled out-of-fold, fixed-one-donor estimator in higher-dimensional score settings when exactly one working nuisance model is correct. This is a targeted extension of the manuscript's existing studies, not a claim of general variance/bootstrap validity. Neither the estimator, its `none` semantics, defaults, nor calibration implementation is changed. All package fits use logit GPS, linear outcome regression, five stratified folds, `match_ratio=1`, `two_step_calibration=FALSE`, and 999 exponential multiplier draws.

The 10 prespecified cells are the cross of K=4/5, n=500/1500, and the two correctness routes under independent standard-normal covariates (8 cells), plus K=5, n=500/1500, GPS-correct/outcome-misspecified bounded-support controls (2 cells). Each has 500 attempted replications. The controls check a mechanism whose true representation needs no clipping; estimated clipping is measured and not assumed absent. No cell is removed, replaced, or enlarged because of its results.

## Data-generating mechanisms and analytical truth

Six covariates are independent. Core cells use X_j ~ N(0,1). Bounded controls use X_j ~ Uniform(-sqrt(3),sqrt(3)). Both distributions have E[X_j]=0, E[X_j^2]=1, E[sin(X_j)]=0, and E[X_1 X_3]=0. The reference treatment is A; arms are the first K capital letters.

Use the existing higher-arm coefficient bank, taking its first K-1 rows:

```
 B:  0.50 -0.30  0.20  0.15  0.00  0.20
 C: -0.35  0.45  0.15 -0.20  0.20  0.00
 D:  0.20  0.15 -0.45  0.30 -0.15  0.10
 E: -0.25 -0.20  0.35  0.15  0.25 -0.10
```

Linear assignment uses eta_A=0, eta_t=0.8 beta_t X, and the row-wise softmax. Nonlinear assignment adds c_t g(X), where c=(1,-1,0.75,-0.75) for B through E and

```
g(X) = 0.35 (X1^2 - 1) + 0.25 sin(X2) + 0.20 X1 X3.
```

The base outcome is

```
m0(X) = 1 + 0.60 X1 - 0.35 X2 + 0.25 X3
          + 0.20 X4 + 0.20 X5 - 0.25 X6.
```

Linear outcomes have m_t(X)=m0(X)+0.5(t-1). Nonlinear outcomes add q_t h(X), using the first K entries of q=(-0.5,0.5,1,-1,1.5), where

```
h(X) = 0.60 (X1^2 - 1) + 0.40 sin(X2)
       + 0.35 X1 X3 + 0.20 (X4^2 - 1).
```

The observed outcome is m_T(X) plus an independent N(0,1) error. The nonlinear adjustment differs across arms, introducing centered nonlinear treatment-effect heterogeneity rather than a common surface that can cancel from contrasts. Because E[h(X)]=0 under both covariate distributions, every superpopulation contrast has the exact truth tau_(t,s)=0.5(t-s). Generated-sample contrasts are retained separately and never substituted for the superpopulation truth.

The two correctness routes are linear assignment/nonlinear outcome and nonlinear assignment/linear outcome. Logit and linear outcome fits include all six main effects. Thus exactly the stated working nuisance model is correctly specified. There are no oracle claims for estimated fits.

### Positivity and clipping control

The largest coefficient-row absolute sum is 1.35. In bounded linear-assignment controls, every nonreference true logit is bounded in absolute value by L=0.8 sqrt(3) x 1.35, approximately 1.871. Consequently every true probability is at least exp(-L)/[1+(K-1)exp(L)] (a conservative common bound including the reference arm). The true ALR indices relative to A lie within [-L,L], well inside the package's cap of 10; this bound also places true probabilities above its numerical floor. Normal-covariate cells have positive probabilities pointwise but do not satisfy a uniform lower bound.

Estimated probabilities may still activate numerical safeguards. `probabilities_raw` means the probabilities returned by the fold learner before the top-level probability floor; learner-specific clamping may already have occurred. Diagnostics report the exact top-level floor/cap indicators retained by the accessor, and separately show stage-entry probability summaries. They do not call these unclamped learner predictions.

## Paired point comparator

Compute a standard augmented inverse-probability weighted (AIPW) point estimate from the exact same out-of-fold outcome predictions and top-level normalized probabilities used by each package fit. Its arm contribution is a_t,i + I(T_i=t)[Y_i-a_t,i]/e_t,i. Use the same full study population, treatment coding, and contrasts, without trimming. No additional nuisance fitting or random fold split is introduced. This comparator reports bias, empirical SD, and RMSE; it has no reported confidence interval or coverage claim. Single-correct-model settings do not justify generic inference from an unadjusted plug-in influence-function variance.

## Precision, failures, and outputs

At nominal coverage 0.95, 500 replications give Monte Carlo SE sqrt(0.95 x 0.05 / 500)=0.00975. Report per-contrast bias, sqrt(n) times bias, bias MCSE, empirical SD, RMSE, BC.GPSM mean interval width, interval-equivalent SE/empirical-SD ratio, empirical coverage and MCSE, and Wilson coverage intervals. Report both coverage among valid returned intervals and the number covered divided by all attempted replications, counting computational failures as uncovered for that operational metric. These are labeled distinctly. Warned fits remain included if finite; report warning and failure counts and messages. Do not silently discard failures or nonfinite results. All metrics explicitly state their denominators.

Retain per-arm observed sizes, mean/minimum true probabilities, low-probability proportions, stage-entry/normalized fitted probabilities, floor/cap counts, donor reuse, donor-weight effective sample size and concentration, and cross-arm distance summaries. The strict completion check requires all 5,000 checkpoints, expected contrast sets, no duplicate keys, correct source/run signature, and consistent success/failure denominators; it reports failures rather than pretending computation guarantees scientific validity.

## Execution and source control

Use the retained R 4.4.2 runtime, one worker, fixed scenario seeds in `stage_b_scenarios.csv`, and disjoint pilot data seeds offset by 50,000. Full replications use scenario_seed+replication. Fold and nuisance seeds are deterministic offsets of that data seed. BC.GPSM and AIPW share data and fitted nuisances exactly. A main manifest records R, dependency versions, package version/commit/dirty flag, hashes of DESCRIPTION and all R source, and all validation scripts/configuration/protocol. Changes to these inputs require a new run signature and cannot reuse existing checkpoints.

Full runs begin only after the package accessor pilot and the parent's additive numerical-equivalence check pass. The 20-fit pilot (2 replications per cell) estimates runtime and checks diagnostics; the measured estimate is reported before the full run. Outputs are confined to `analysis/output/stage_B_20260908/validation/`, with separate `pilot` and `full` directories. Existing main simulation code and `analysis/output/final/` are untouched.
