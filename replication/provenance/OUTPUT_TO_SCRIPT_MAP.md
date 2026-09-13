# Public output-to-script map

The JSON maps all 47 displayed tables, figures and CodeOutput blocks by stable label. Conceptual/software tables are distinguished from fitted results. The public renderer regenerates selected validation displays; the supplied numerical and application-presentation scripts expose the other calculations without including journal manuscript files.

| Display | Label | Family |
|---|---|---|
| main table 1 | `tab:statistical-scope` | `scope` |
| main table 2 | `tab:function-overview` | `api` |
| main table 3 | `tab:actg-all-pairs` | `primary_actg` |
| main table 4 | `tab:star-results` | `primary_star` |
| main table 5 | `tab:targeted-validation` | `higher` |
| main table 6 | `tab:oracle-diagnostics` | `paired` |
| main table 7 | `tab:software` | `software` |
| main figure 1 | `fig:applications-design` | `app_design` |
| main figure 2 | `fig:applications-sensitivity` | `app_grid` |
| main figure 3 | `fig:order-sensitivity` | `audit_fixed` |
| main figure 4 | `fig:targeted-main` | `original_mcse` |
| main CodeOutput 1 | `main:CodeOutput:1` | `worked` |
| main CodeOutput 2 | `main:CodeOutput:2` | `current_accessor` |
| main CodeOutput 3 | `main:CodeOutput:3` | `current_accessor` |
| main CodeOutput 4 | `main:CodeOutput:4` | `audit_fixed` |
| supplement table S1 | `tab:targeted-overlap` | `higher` |
| supplement table S2 | `tab:targeted-aipw` | `higher` |
| supplement table S3 | `tab:simulation-design` | `main_design` |
| supplement table S4 | `tab:full-route-validation` | `main_sim` |
| supplement table S5 | `tab:full-method-validation` | `main_sim` |
| supplement table S6 | `tab:km-validation` | `km` |
| supplement table S7 | `tab:paired-point-aggregate` | `paired` |
| supplement table S8 | `tab:paired-point-evd` | `paired` |
| supplement table S9 | `tab:zero-intercept` | `paired` |
| supplement table S10 | `tab:matched-cell-coverage` | `paired` |
| supplement table S11 | `tab:original-coverage-mcse` | `original_mcse` |
| supplement table S12 | `tab:supp-applications_grid_actg_reference` | `app_grid` |
| supplement table S13 | `tab:supp-applications_grid_actg_active` | `app_grid` |
| supplement table S14 | `tab:supp-applications_grid_star` | `app_grid` |
| supplement table S15 | `tab:supp-applications-ranges` | `app_grid` |
| supplement table S16 | `tab:supp-applications-quality` | `app_design` |
| supplement table S17 | `tab:supp-applications-reuse` | `app_design` |
| supplement table S18 | `tab:supp-applications-outcome-quality` | `app_design` |
| supplement table S19 | `tab:actg-design-sensitivity` | `app_reference` |
| supplement table S20 | `tab:reviewer-target` | `audit_fixed` |
| supplement table S21 | `tab:reviewer-order` | `audit_fixed` |
| supplement table S22 | `tab:reviewer-prediction` | `audit_fixed` |
| supplement table S23 | `tab:reviewer-geometry` | `audit_fixed` |
| supplement table S24 | `tab:reviewer-trace` | `audit_fixed` |
| supplement table S25 | `tab:reviewer-comparator` | `audit_comparator` |
| supplement table S26 | `tab:reviewer-scaling` | `audit_scaling` |
| supplement table S27 | `tab:hand-reallocation` | `hand` |
| supplement table S28 | `tab:scaling-benchmark` | `old_scaling` |
| supplement figure S1 | `fig:targeted-coverage` | `higher` |
| supplement figure S2 | `fig:oracle-displacement` | `paired` |
| supplement figure S3 | `fig:supp-applications-overlap` | `app_design` |
| supplement figure S4 | `fig:simulated-example` | `worked` |

## scope

Producing versions: conceptual table.

Authored conceptual/software table; no fitted numerical result. The pinned BC.GPSM source archives document the software API. No unpublished theory text is distributed.

## api

Producing versions: BC.GPSM 0.1.0.9001, R 4.4.2.

Authored conceptual/software table; no fitted numerical result. The pinned BC.GPSM source archives document the software API. No unpublished theory text is distributed.

## software

Producing versions: conceptual table.

Authored conceptual/software table; no fitted numerical result. The pinned BC.GPSM source archives document the software API. No unpublished theory text is distributed.

## higher

Producing versions: BC.GPSM 0.1.0.9000, R 4.4.2.

Public source and numeric inputs are identified here. Historical and current producing versions remain distinct.

Numerical scripts:
- `Package_Manuscript/analysis/R/stage_c_higher_worker.R`
- `Package_Manuscript/analysis/R/stage_c_simulations.R`
- `Package_Manuscript/analysis/simulation/stage_b_framework.R`

Presentation scripts:
- `Package_Manuscript/analysis/stage_c_validation_presentation.R`

Numerical inputs:
- `Package_Manuscript/analysis/output/stage_C_20260908/full/higher_arm/performance_by_contrast.csv`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/higher_arm/replication_diagnostics.csv`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/higher_arm/replication_results.csv`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/higher_arm/scenario_summary.csv`

Protocols:
- `Package_Manuscript/analysis/simulation/stage_b_scenarios.csv`

## original_mcse

Producing versions: BC.GPSM 0.1.0.9000, R 4.4.2.

Public source and numeric inputs are identified here. Historical and current producing versions remain distinct.

Numerical scripts:
- `Package_Manuscript/analysis/R/stage_c_simulations.R`
- `Package_Manuscript/analysis/simulation/stage_b_framework.R`

Presentation scripts:
- `Package_Manuscript/analysis/reviewer_20260910/statistical_diagnostics.R`
- `Package_Manuscript/analysis/reviewer_20260910/statistical_presentation.R`

Numerical inputs:
- `Package_Manuscript/analysis/output/stage_C_20260908/full/higher_arm/replication_results.csv`

## main_sim

Producing versions: BC.GPSM 0.1.0.9000, R 4.4.2.

Public source and numeric inputs are identified here. Historical and current producing versions remain distinct.

Numerical scripts:
- `Package_Manuscript/analysis/R/stage_c_simulations.R`
- `Package_Manuscript/analysis/simulation/R/framework.R`
- `Package_Manuscript/analysis/simulation/R/summarize.R`

Presentation scripts:
- `Package_Manuscript/analysis/stage_c_legacy_validation_presentation.R`

Numerical inputs:
- `Package_Manuscript/analysis/output/stage_C_20260908/full/main_simulation/tables/performance_by_contrast.csv`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/main_simulation/tables/replication_results.csv`

Protocols:
- `Package_Manuscript/analysis/simulation/config/full_scenarios.csv`
- `Package_Manuscript/analysis/simulation/config/methods.csv`

## main_design

Producing versions: BC.GPSM 0.1.0.9000, R 4.4.2.

Public source and numeric inputs are identified here. Historical and current producing versions remain distinct.

Numerical scripts:
- `Package_Manuscript/analysis/simulation/R/framework.R`

Protocols:
- `Package_Manuscript/analysis/simulation/config/full_scenarios.csv`
- `Package_Manuscript/analysis/simulation/config/methods.csv`

## km

Producing versions: BC.GPSM 0.1.0.9000, R 4.4.2.

Public source and numeric inputs are identified here. Historical and current producing versions remain distinct.

Numerical scripts:
- `Package_Manuscript/analysis/R/08_priority1_revisions.R`
- `Package_Manuscript/analysis/R/stage_c_auxiliary.R`

Presentation scripts:
- `Package_Manuscript/analysis/stage_c_legacy_validation_presentation.R`

Numerical inputs:
- `Package_Manuscript/analysis/output/stage_C_20260908/full/auxiliary/km/tables/km_robustness_results.csv`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/auxiliary/km/tables/km_robustness_summary.csv`

## paired

Producing versions: BC.GPSM 0.1.0.9001, R 4.4.2.

Public source and numeric inputs are identified here. Historical and current producing versions remain distinct.

Numerical scripts:
- `Package_Manuscript/analysis/reviewer_20260910/reviewer_worker.R`
- `Package_Manuscript/analysis/reviewer_20260910/statistical_diagnostics.R`

Presentation scripts:
- `Package_Manuscript/analysis/reviewer_20260910/statistical_presentation.R`
- `Package_Manuscript/analysis/reviewer_20260910/statistical_supplement.R`

Numerical inputs:
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/fresh/statistical/mean_coverage_mcse.csv`
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/fresh/statistical/paired_performance.csv`
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/fresh/statistical/performance_by_contrast.csv`
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/fresh/statistical/replication_results.csv`

Protocols:
- `Package_Manuscript/analysis/reviewer_20260910/STATISTICAL_PROTOCOL.md`
- `Package_Manuscript/analysis/reviewer_20260910/STATISTICAL_PROTOCOL_CANDIDATE.md`

## app_grid

Producing versions: BC.GPSM 0.1.0.9000, R 4.4.2.

Public source and numeric inputs are identified here. Historical and current producing versions remain distinct.

Numerical scripts:
- `Package_Manuscript/analysis/R/stage_c_applications.R`
- `Package_Manuscript/analysis/R/stage_c_frames.R`

Presentation scripts:
- `Package_Manuscript/analysis/stage_c_application_presentation.R`

Numerical inputs:
- `Package_Manuscript/analysis/output/stage_C_20260908/full/applications/actg175/paired_grid_results.csv`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/applications/actg175/split_sensitivity_results.csv`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/applications/project_star/paired_grid_results.csv`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/applications/project_star/split_sensitivity_results.csv`

Protocols:
- `Package_Manuscript/analysis/data/raw/actg175.rds`
- `Package_Manuscript/analysis/data/raw/project_star.rds`

## app_design

Producing versions: BC.GPSM 0.1.0.9000, R 4.4.2.

Public source and numeric inputs are identified here. Historical and current producing versions remain distinct.

Numerical scripts:
- `Package_Manuscript/analysis/R/stage_c_applications.R`
- `Package_Manuscript/analysis/R/stage_c_frames.R`

Presentation scripts:
- `Package_Manuscript/analysis/stage_c_application_presentation.R`

Numerical inputs:
- `Package_Manuscript/analysis/output/stage_C_20260908/full/applications/actg175/fits/gam_lm.rds`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/applications/actg175/fits/gbm_lm.rds`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/applications/actg175/fits/logit_lm.rds`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/applications/project_star/fits/gam_lm.rds`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/applications/project_star/fits/gbm_lm.rds`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/applications/project_star/fits/logit_lm.rds`

Protocols:
- `Package_Manuscript/analysis/data/raw/actg175.rds`
- `Package_Manuscript/analysis/data/raw/project_star.rds`

## app_reference

Producing versions: BC.GPSM 0.1.0.9000, R 4.4.2.

Public source and numeric inputs are identified here. Historical and current producing versions remain distinct.

Numerical scripts:
- `Package_Manuscript/analysis/R/08_priority1_revisions.R`
- `Package_Manuscript/analysis/R/stage_c_auxiliary.R`

Presentation scripts:
- `Package_Manuscript/analysis/stage_c_application_claims.R`

Numerical inputs:
- `Package_Manuscript/analysis/output/stage_C_20260908/full/auxiliary/design/tables/actg175_design_sensitivity.csv`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/auxiliary/design/tables/actg175_design_sensitivity_balance.csv`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/auxiliary/design/tables/actg175_design_sensitivity_effects.csv`

Protocols:
- `Package_Manuscript/analysis/data/raw/actg175.rds`

## primary_actg

Producing versions: BC.GPSM 0.1.0.9001, R 4.4.2, multilevelMatching 1.0.0; R 4.4.2, historical ANCOVA/HC3 benchmark from Stage C.

Public source and numeric inputs are identified here. Historical and current producing versions remain distinct.

Numerical scripts:
- `Package_Manuscript/analysis/R/_benchmarks.R`
- `Package_Manuscript/analysis/R/stage_c_frames.R`
- `Package_Manuscript/analysis/reviewer_20260910/application_comparator.R`
- `Package_Manuscript/analysis/reviewer_20260910/reviewer_worker.R`

Numerical inputs:
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/application_audit/comparator/comparator_results.csv`
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/fresh/primary_applications.csv`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/applications/actg175/benchmark_results.csv`

Protocols:
- `Package_Manuscript/analysis/data/raw/actg175.rds`

## primary_star

Producing versions: BC.GPSM 0.1.0.9001, R 4.4.2, historical mean-difference/ANCOVA point benchmarks from Stage C.

Public source and numeric inputs are identified here. Historical and current producing versions remain distinct.

Numerical scripts:
- `Package_Manuscript/analysis/R/_benchmarks.R`
- `Package_Manuscript/analysis/R/stage_c_frames.R`
- `Package_Manuscript/analysis/reviewer_20260910/reviewer_worker.R`

Numerical inputs:
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/fresh/primary_applications.csv`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/applications/project_star/benchmark_results.csv`

Protocols:
- `Package_Manuscript/analysis/data/raw/project_star.rds`

## worked

Producing versions: BC.GPSM 0.1.0.9001, R 4.4.2.

Public source and numeric inputs are identified here. Historical and current producing versions remain distinct.

Numerical scripts:
- `Package_Manuscript/analysis/reviewer_20260910/reviewer_worker.R`

Numerical inputs:
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/fresh/worked_example.csv`
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/fresh/worked_example.rds`

## current_accessor

Producing versions: BC.GPSM 0.1.0.9001, R 4.4.2.

Public source and numeric inputs are identified here. Historical and current producing versions remain distinct.

Numerical scripts:
- `Package_Manuscript/analysis/reviewer_20260910/reviewer_worker.R`

Numerical inputs:
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/fresh/applications/actg175/balance_max.csv`
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/fresh/applications/actg175/primary.rds`
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/fresh/applications/actg175/reuse_summary.csv`

Protocols:
- `Package_Manuscript/analysis/data/raw/actg175.rds`

## audit_fixed

Producing versions: BC.GPSM 0.1.0.9000, R 4.4.2, new reviewer diagnostics applied to retained historical fits.

Public source and numeric inputs are identified here. Historical and current producing versions remain distinct.

Numerical scripts:
- `Package_Manuscript/analysis/reviewer_20260910/application_diagnostics.R`
- `Package_Manuscript/analysis/reviewer_20260910/application_suite.R`

Presentation scripts:
- `Package_Manuscript/analysis/reviewer_20260910/application_presentation.R`
- `Package_Manuscript/analysis/reviewer_20260910/application_report.py`

Numerical inputs:
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/application_audit/fixed_design/actg175_gbm_donor_trace.csv`
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/application_audit/fixed_design/arm_target_balance.csv`
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/application_audit/fixed_design/descriptive_design_flags.csv`
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/application_audit/fixed_design/fixed_probability_reference_points.csv`
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/application_audit/fixed_design/permutation_design_all.csv`
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/application_audit/fixed_design/permutation_summary.csv`
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/application_audit/fixed_design/prediction_benchmarks.csv`
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/application_audit/presentation/donor_assignment_changes.csv`
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/application_audit/presentation/fixed_probability_reference_summary.csv`

Protocols:
- `Package_Manuscript/analysis/output/stage_C_20260908/full/applications/actg175/fits/gam_lm.rds`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/applications/actg175/fits/gbm_lm.rds`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/applications/actg175/fits/logit_lm.rds`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/applications/project_star/fits/gam_lm.rds`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/applications/project_star/fits/gbm_lm.rds`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/applications/project_star/fits/logit_lm.rds`

## audit_comparator

Producing versions: multilevelMatching 1.0.0, R 4.4.2, suite BC.GPSM namespace pinned to 0.1.0.9000.

Public source and numeric inputs are identified here. Historical and current producing versions remain distinct.

Numerical scripts:
- `Package_Manuscript/analysis/reviewer_20260910/application_comparator.R`
- `Package_Manuscript/analysis/reviewer_20260910/application_suite.R`

Presentation scripts:
- `Package_Manuscript/analysis/reviewer_20260910/application_report.py`

Numerical inputs:
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/application_audit/comparator/comparator_operations.csv`
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/application_audit/comparator/comparator_results.csv`
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/application_audit/comparator/comparison_to_frozen.csv`

Protocols:
- `Package_Manuscript/analysis/output/stage_C_20260908/full/applications/actg175/benchmark_results.csv`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/applications/actg175/frames.rds`

## audit_scaling

Producing versions: BC.GPSM 0.1.0.9000, R 4.4.2.

Public source and numeric inputs are identified here. Historical and current producing versions remain distinct.

Numerical scripts:
- `Package_Manuscript/analysis/reviewer_20260910/application_benchmarks.R`
- `Package_Manuscript/analysis/reviewer_20260910/run_application_operations.R`

Presentation scripts:
- `Package_Manuscript/analysis/reviewer_20260910/application_report.py`

Numerical inputs:
- `Package_Manuscript/analysis/output/reviewer_20260910/full_verified/application_audit/benchmarks/benchmark_results.csv`

## old_scaling

Producing versions: BC.GPSM 0.1.0.9000, R 4.4.2.

Public source and numeric inputs are identified here. Historical and current producing versions remain distinct.

Numerical scripts:
- `Package_Manuscript/analysis/R/07_scaling_benchmark.R`
- `Package_Manuscript/analysis/R/stage_c_auxiliary.R`

Presentation scripts:
- `Package_Manuscript/analysis/stage_c_presentation.R`

Numerical inputs:
- `Package_Manuscript/analysis/output/stage_C_20260908/full/auxiliary/scaling/tables/scaling_benchmark_runs.csv`
- `Package_Manuscript/analysis/output/stage_C_20260908/full/auxiliary/scaling/tables/scaling_benchmark_summary.csv`

## hand

Producing versions: BC.GPSM 0.1.0.9001, R 4.4.2.

Public source and numeric inputs are identified here. Historical and current producing versions remain distinct.

The deterministic hand example is executable as `examples/hand_reallocation.R`; it declares all six observations and predictions directly. Use the pinned0.1.0.9001 library created by the reviewer run.
