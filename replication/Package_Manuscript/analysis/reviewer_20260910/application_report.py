from pathlib import Path
import csv,json,hashlib,datetime,argparse
parser=argparse.ArgumentParser(); parser.add_argument('--input-root',required=True); parser.add_argument('--output-root',required=True); args=parser.parse_args()
p=Path(args.input_root).resolve(); report=Path(args.output_root).resolve(); report.mkdir(parents=True,exist_ok=True);t=report/'tables';t.mkdir(exist_ok=True)
def read(f): return list(csv.DictReader((p/f).open()))
def num(r,k):return float(r[k])
def tex(x):
 return str(x).replace('&',r'\&').replace('_',r'\_').replace('%',r'\%')
def table(name,caption,label,columns,rows,align):
 text='\\begin{table}[tbp]\n\\centering\n\\small\n\\begin{tabular}{'+align+'}\n\\toprule\n'+' & '.join(columns)+r' \\'+'\n\\midrule\n'
 text+='\n'.join(' & '.join(map(str,r))+r' \\' for r in rows)+'\n\\bottomrule\n\\end{tabular}\n\\caption{'+caption+'}\n\\label{'+label+'}\n\\end{table}\n'
 (t/name).write_text(text)
flags=read('fixed_design/descriptive_design_flags.csv');target=read('fixed_design/arm_target_balance.csv');perm=read('fixed_design/permutation_summary.csv');changed=read('presentation/donor_assignment_changes.csv');geo=read('presentation/fixed_probability_reference_summary.csv');loss=read('fixed_design/prediction_benchmarks.csv');trace=read('fixed_design/actg175_gbm_donor_trace.csv');bench=read('benchmarks/benchmark_results.csv');cmp=read('comparator/comparator_operations.csv')
mdl={'logit':'Logit','gam':'GAM','gbm':'GBM'};ds={'actg175':'ACTG','project_star':'STAR'}
rows=[]
for r in flags:
 before=max(num(z,'abs_smd') for z in target if z['dataset']==r['dataset'] and z['model']==r['model'] and z['sample']=='Before')
 rows.append([ds[r['dataset']],mdl[r['model']],f'{before:.3f}',f'{num(r,"max_target_abs_smd"):.3f}',f'{num(r,"max_pair_abs_smd"):.3f}',f'{num(r,"min_ESS"):.1f}',f'{100*num(r,"min_ESS_fraction"):.1f}',f'{100*num(r,"max_weight_share"):.2f}'])
table('reviewer_target_balance.tex','Matching-component diagnostics of the six retained application designs. Target SMD uses the unweighted pooled-target sample standard deviation, fixed before matching. Before and after columns give the largest absolute arm--target SMD; pairwise gives the largest post-match absolute pairwise SMD. ESS percentages use each observed arm size; the final column uses the common target size. These diagnostics do not establish validity of the adjusted estimator.','tab:reviewer-target',['Data','GPS','Before','After','Pairwise','Min ESS','Min ESS (\\%)','Max weight (\\%)'],rows,'llrrrrrr')
rows=[]
for r in flags:
 con='ZDV+ddIvZDV' if r['dataset']=='actg175' else 'SmallvRegular'
 z=next(z for z in perm if z['dataset']==r['dataset'] and z['model']==r['model'] and z['contrast']==con)
 c=next(z for z in changed if z['dataset']==r['dataset'] and z['model']==r['model'])
 rows.append([ds[r['dataset']],mdl[r['model']],f'{num(z,"baseline"):.3f}',f'{num(z,"minimum"):.3f}--{num(z,"maximum"):.3f}',f'{100*num(c,"min_changed_fraction"):.1f}--{100*num(c,"max_changed_fraction"):.1f}'])
table('reviewer_order_sensitivity.tex','Fixed-design sensitivity across 100 row permutations. ACTG reports ZDV + ddI versus ZDV in CD4 change; STAR reports Small versus Regular in descriptive standard-deviation units. Changed donors is the percentage of cross-arm donor assignments that differ from the original order. The ranges are order sensitivity, not confidence intervals or population-uncertainty estimates. All contrasts are supplied electronically.','tab:reviewer-order',['Data','GPS','Original','Point range','Changed donors (\\%)'],rows,'llrrr')
rows=[]
for r in loss:
 if r['dataset']=='actg175':rows.append([mdl[r['model']],f'{num(r,"log_loss"):.6f}',f'{num(r,"Brier"):.6f}'])
rows.append(['Uniform assignment',f'{num(loss[0],"uniform_log_loss"):.6f}',f'{num(loss[0],"uniform_Brier"):.6f}'])
table('reviewer_assignment_prediction.tex','Observed-treatment out-of-fold prediction losses for ACTG, compared with uniform four-arm assignment. The summed multiclass Brier score is used. All three specifications have the same fixed linear outcome predictions, with observed-arm root mean squared error 114.193.','tab:reviewer-prediction',['GPS','Log loss','Brier loss'],rows,'lrr')
rows=[]
for dataset in ['actg175','project_star']:
 for model in ['logit','gbm']:
  z=[z for z in geo if z['dataset']==dataset and z['model']==model]
  rows.append([ds[dataset],mdl[model],f'{max(num(z,"max_abs_delta") for z in z):.3f}'])
table('reviewer_fixed_geometry.tex','Maximum absolute point change across all contrasts and ALR references of one fixed normalized probability matrix. Probabilities, outcome predictions and fold memberships remain fixed; only the capped, standardized ALR geometry changes. Original-reference reconstruction differs from stored points by less than $1.3\\times10^{-13}$. ACTG units are CD4 change; STAR units are descriptive standard deviations. This differs from refitting nuisance models under each reference.','tab:reviewer-geometry',['Data','GPS','Maximum change'],rows,'llr')
rows=[]
for r in trace[:3]:rows.append([r['donor_retained_id'],r['recipient_retained_id'],tex(r['recipient_treatment']),f'{num(r,"recipient_prediction"):.3f}',f'{num(r,"correction"):.3f}',f'{num(r,"imputed_outcome"):.3f}'])
table('reviewer_donor_trace.tex','Three recipients of ACTG GBM donor 272 (ZDV + ddI). Donor and recipients are in evaluation fold 1 and have zero matching distance. The donor outcome is 170 and its out-of-fold ZDV + ddI prediction is 70.954. Correction is recipient prediction minus donor prediction; the imputed outcome is donor outcome plus correction. IDs refer to retained analytic rows. The complete trace contains 201 cross-arm recipients.','tab:reviewer-trace',['Donor','Recipient','Observed arm','Prediction','Correction','Imputed'],rows,'rrlrrr')
rows=[]
for n in [6000,12000]:
 for b in [500,4000]:
  z=[r for r in bench if int(r['n'])==n and int(r['nboot'])==b]
  def ran(k,d=3):return f'{min(num(r,k) for r in z):.{d}f}--{max(num(r,k) for r in z):.{d}f}'
  rows.append([n,b,ran('full_elapsed_seconds'),ran('score_helper_seconds'),ran('matching_seconds'),ran('multiplier_replay_seconds'),ran('diagnostic_seconds'),f'{num(z[0],"fit_object_bytes")/1e6:.2f}'])
table('reviewer_application_scaling.tex','Application-scale operational timings in seconds, with ranges over two generated data sets per cell. Each cell runs in an isolated R 4.4.2 process using pinned BC.GPSM 0.1.0.9000, three arms, eight covariates, five folds, logit scores, linear outcomes, one donor and exponential multipliers. Replay is an independently timed exact repeat of the stored multiplier calculation, not an additive component of total time. The final column is the retained fit object size in decimal MB.','tab:reviewer-scaling',['$n$','$B$','Total','GPS','Match','Replay','Diagnostics','MB'],rows,'rrrrrrrr')
comparison=read('comparator/comparison_to_frozen.csv')
rows=[]
for r in cmp:
 delta=max(abs(num(z,'delta')) for z in comparison if z['run']==r['run'])
 rows.append([r['reference'],f"{num(r,'elapsed_seconds'):.3f}",f"{delta:.6g}",f"{num(r,'object_bytes')/1e6:.2f}",f"{num(r,'compressed_RDS_bytes')/1e6:.2f}",r['convergence']])
table('reviewer_operational_comparator.tex','Operational ACTG scalar-GPS comparator using the same 16 covariates, multinomial scores, no trimming and one imputation/variance donor. The ddI reference explicitly replays the historical default; the ZDV reference was prespecified for this demonstration. Delta is the largest absolute contrast difference from the frozen historical comparator. Both fits report convergence code zero. Object and saved-file sizes use decimal MB.','tab:reviewer-comparator',['Reference','Seconds','Max delta','Object MB','RDS MB','Convergence'],rows,'lrrrrr')
add=r'''% Insertable reviewer findings, generated from retained output CSVs.
% Copy the accompanying tables to a reviewer_tables/ directory or adjust inputs.
\subsection{Design and order sensitivity in the applications}
\label{sec:reviewer-application-diagnostics}
The additional checks hold the six historical application nuisance fits fixed. The producing namespace is the pinned \pkg{BC.GPSM} 0.1.0.9000 under \proglang{R} 4.4.2; current-software parity is assessed separately. Probabilities, outcome predictions, evaluation-fold memberships and final standardized coordinates remain attached to retained-row identifiers. The identity reconstruction reproduces every donor graph and the stored contribution matrices, and recipient-level imputation agrees with the reallocated estimate before perturbation. These checks neither refit the nuisance functions nor resolve the inferential conditions of the pooled research framework.

\paragraph{Target representation and an analyst decision.}
Pairwise balance is supplemented by each weighted arm's balance against the unweighted common index population. One pooled-target sample standard deviation per encoded covariate is used for all arm comparisons, before and after matching. Table~\ref{tab:reviewer-target} shows that ACTG GBM has maximum target SMD 0.404, alongside pairwise SMD 0.473, minimum ESS 71.5 and maximum weight 202. The largest pairwise imbalance is age for ZDV + ddI versus ZDV. This diagnoses the matching component's representation of the target, not bias or validity of the outcome-adjusted estimator.

For an illustrative outcome-blind workflow, we flag a specification if maximum absolute pairwise or target SMD exceeds 0.25, any donor has more than 5\% of an arm's total target weight, or any arm's ESS is below 25\% of its observed size. These rules were declared for the reviewer study after the earlier applications; they are descriptive screening choices, not prospectively optimal thresholds or validity criteria. ACTG GBM triggers all three flags and is unsuitable for the primary worked analysis under this rule; its results remain visible as sensitivity evidence. ACTG logit and GAM trigger none, which does not establish their inferential validity. Each STAR specification triggers the ESS rule despite small target SMDs. Specifications or splits are not chosen using favorable outcome contrasts.
\input{reviewer_tables/reviewer_target_balance.tex}

\paragraph{Ties and row order.}
The stored implementation uses the donor returned by \pkg{RANN}'s exact kd-tree priority nearest-neighbor search at the supplied row order; it does not implement an identifier-based tie resolution or average across all tied donors. Own-arm observations retain their observed outcome. We changed the row order 100 times while holding all fitted quantities and final coordinates fixed, then mapped donors back to their retained IDs. ACTG logit and GAM are invariant in this exercise. ACTG GBM changes 29.2--36.8\% of cross-arm donor assignments, and its ZDV + ddI versus ZDV point ranges from 29.786 to 124.991, compared with 79.767 at the original order. Across STAR's three score learners, 66.1--73.7\% of donor assignments change; the Small versus Regular point ranges from 0.023 to 0.351 for logit, 0.022 to 0.313 for GAM and 0.026 to 0.370 for GBM. These finite order-perturbation ranges measure implementation sensitivity, not population uncertainty. STAR is therefore retained as a diagnostic stress case without a substantive treatment-effect conclusion, even though its pairwise and target balance appear favorable.
\input{reviewer_tables/reviewer_order_sensitivity.tex}

In the constant-coordinate test with 90 observations and three equally sized arms, a selected donor has weight 61, or 67.8\% of the target weight, and the minimum arm ESS is 2.16. With known conditional outcome means, the B versus A point still ranges from 0.021 to 1.060 over row permutations. Discrete coordinates also show sensitivity. A single zero-variance coordinate is replaced by zero after scaling; a nonzero coordinate standard deviation of order $10^{-12}$ is instead scaled to approximately unit variance. Thus nearly constant variation can determine geometry even when the corresponding raw signal is tiny. The tested frozen implementation emitted no warnings in these edge cases; the revised interface's design warnings are documented separately. No tie rule was changed by this study.

\paragraph{Coding and prediction benchmarks.}
Both raw and analytic ACTG \code{strat} and \code{str2} are integers. The three stratum counts are 886, 410 and 843, and \code{str2} equals \code{I(strat > 1)}. Together with an intercept, numeric \code{strat} and \code{str2} span the same three-category stratum effect as \code{factor(strat)} with redundant \code{str2} removed. The full numeric and factor designs each have 17 columns and rank 17, with mutual projection residuals below $1.1\times10^{-10}$. Thus the primary logit and linear models do not impose a single ordinal stratum trend. This column-space result does not assert equivalence of tree-based coding or numerical optimization paths.

Uniform four-arm assignment has log loss $\log(4)=1.386294$ and summed Brier loss 0.75. ACTG GBM's observed-treatment losses, 1.386461 and 0.750085, are approximately chance-level and slightly worse than that benchmark, despite being lower than the fitted logit and GAM losses. Better relative assignment prediction therefore does not rescue its poor matching design in this randomized example. Agreement with other estimators is a computational comparison, not evidence of confounding control in an observational population.
\input{reviewer_tables/reviewer_assignment_prediction.tex}

\paragraph{Geometry and a donor trace.}
To separate geometric sensitivity from nuisance refitting, we changed only the ALR denominator of one fixed normalized probability matrix, then reapplied capping and standardization. Across contrasts, the largest absolute change is 5.286 CD4 for ACTG logit and 40.283 for ACTG GBM; corresponding STAR changes are 0.129 and 0.168 descriptive standard deviations. Euclidean distance on the probability simplex is well-defined: ALR is a chosen relative-probability geometry with reference dependence, not a necessary correction of an invalid distance.
\input{reviewer_tables/reviewer_fixed_geometry.tex}

The ACTG GBM donor selected by largest weight is retained row 272, in ZDV + ddI and evaluation fold 1. It supplies 201 cross-arm recipients, all at zero distance and in fold 1, and receives weight 202 of 2139 (9.44\%). Its observed CD4 change is 170, compared with a predicted value of 70.954, so its weighted residual contributes 9.354 CD4 to the estimated ZDV + ddI mean. Table~\ref{tab:reviewer-trace} shows the prediction correction for three recipients. This trace makes the concentration concrete after the design-based decision; it is not used to select a favorable effect estimate. IDs are positions in the retained analytic frame, not asserted original patient or pupil identifiers.
\input{reviewer_tables/reviewer_donor_trace.tex}

\subsection{Operational comparator and application-scale computing}
\label{sec:reviewer-application-operations}
The installed \pkg{multilevelMatching} 1.0.0 comparator is called on the same ACTG outcome and 16 covariates using \code{match_on = "multinom"}, \code{trimming = FALSE}, \code{M_matches = 1} and \code{J_var_matches = 1}. Its \code{model_options} explicitly specifies the multinomial reference. It returns scores, a fitted model, imputed outcomes, matching inputs and variance inputs as well as six contrasts; these retained objects should not be described as unique to \pkg{BC.GPSM}. The latter's worked interface integrates the actual cross-fitted design, outcome corrections, contribution matrices and fitted-design diagnostic accessors. The estimators and variance constructions differ, so the comparison is operational rather than a claim of inferential equivalence.

The prespecified explicit-ZDV comparator takes 2.232 seconds. A separate replay of the historical default reference, \code{sort(W)[1] = "ddI"}, takes 2.276 seconds and reproduces the six frozen comparator points within $4.3\times10^{-14}$. The explicit-ZDV points differ by up to 2.417 CD4, reflecting the changed reference configuration. Both fits converge without learner warnings. Their returned objects occupy approximately 5.00 MB, and their compressed saved objects occupy approximately 5.00 MB. The precise installed functions, options and structures are retained in the replication outputs.
\input{reviewer_tables/reviewer_operational_comparator.tex}

Table~\ref{tab:reviewer-scaling} extends the timing check to 6000 and 12000 observations and 500 and 4000 multipliers, with two generated data sets per cell. Full elapsed time ranges from 0.686--0.701 seconds for $n=6000$, $B=500$, to 3.522--3.558 seconds for $n=12000$, $B=4000$. Linear-model fitting takes 0.015--0.028 seconds and prediction 0.003--0.008 seconds. All eight independent multiplier replays recover the stored endpoints exactly. The retained objects occupy 2.41 and 4.78 MB for the two sample sizes; compressed files occupy approximately 1.41 and 2.81 MB. Each timed cell runs in a fresh process, with the R-heap high-water marks reset immediately before fitting after package and data loading. The sum of Ncell and Vcell maxima is approximately 151 MB in these runs. This is a conservative R-heap summary rather than simultaneous total process memory. Timer probes add overhead, the separately repeated multiplier workload is not an additive decomposition of total time, and two data sets per cell provide modest operational evidence rather than precise performance estimates.
\input{reviewer_tables/reviewer_application_scaling.tex}
'''
# Machine timings are rebuilt from this invocation's complete suite, never copied from the development run.
for tag, old in [('protocol_explicit','2.232'),('historical_default','2.276')]:
 value=next(num(z,'elapsed_seconds') for z in cmp if z['run']==tag)
 add=add.replace('takes '+old+' seconds','takes '+f'{value:.3f}'+' seconds')
def brange(n,b,k):
 z=[r for r in bench if int(r['n'])==n and int(r['nboot'])==b]
 return f'{min(num(r,k) for r in z):.3f}--{max(num(r,k) for r in z):.3f}'
add=add.replace('0.686--0.701 seconds',brange(6000,500,'full_elapsed_seconds')+' seconds')
add=add.replace('3.522--3.558 seconds',brange(12000,4000,'full_elapsed_seconds')+' seconds')
for key,old in [('outcome_lm_fit_seconds','0.015--0.028'),('outcome_lm_predict_seconds','0.003--0.008')]:
 values=[num(r,key) for r in bench]; add=add.replace(old+' seconds',f'{min(values):.3f}--{max(values):.3f} seconds')
peaks=[num(r,'fit_peak_R_heap_MB') for r in bench]
peak_text=f'{min(peaks):.1f}' if min(peaks)==max(peaks) else f'{min(peaks):.1f}--{max(peaks):.1f}'
add=add.replace('approximately 151 MB','approximately '+peak_text+' MB')
assert all(num(r,'CI_replay_max_error')==0 for r in bench), 'Revise exact replay wording if nonzero error occurs'
(report/'reviewer_application_addendum.tex').write_text(add)
if Path(__file__).resolve() != (report/'build_application_report.py').resolve(): (report/'build_application_report.py').write_text(Path(__file__).read_text())
registry=[]
for file in sorted(t.glob('*.tex')):
 registry.append({'file':file.name,'sha256':hashlib.sha256(file.read_bytes()).hexdigest()})
(report/'TABLE_MANIFEST.json').write_text(json.dumps({'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'tables':registry,'source_csv_sha256':{str(f.relative_to(p)):hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(p.glob('*/*.csv')) if 'attempt' not in str(f)}},indent=2))
