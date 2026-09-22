# Public replication for BC.GPSM

This directory reproduces the package manuscript's numerical studies. It uses the exact source archives **BC.GPSM 0.1.0.9000** for the historical studies and **0.1.0.9001** for the current primary applications, worked example and paired diagnostic study. It does not load the development checkout as an estimator.

The pooled estimator is a research framework. Neither general point consistency nor interval validity is established by these experiments. The exact conditional multiplier SD conditions on the fitted contributions; it is not a sampling-variance theorem. Experimental intervals require explicit opt-in. STAR results are descriptive: its classroom/school assignment and dependence are not addressed by the displayed individual-level intervals.

## Prepare once

Use **R 4.4.2**, Python 3.11 or later, `shasum` on PATH and a source-package compiler toolchain. The frozen full-replication workers require a Unix R executable at `R.home("bin")/exec/R`; this distribution targets macOS/Linux. Windows full-pipeline execution is not supported or claimed. The numerical version lock is `Package_Manuscript/analysis/R/stage_c_dependencies.csv`. The additional scalar comparator is `multilevelMatching` 1.0.0 at GitHub revision `7ec8932c8cc0b99d0321cf526d225958c8a759d0`; its installed source identity is checked. It is fetched as a dependency, not shipped as a machine-specific installed library.

From the repository root:

```sh
python3 replication/prepare.py
Rscript replication/setup.R
```

`prepare.py` downloads the separately released `BC_GPSM_public_replication_20260913.zip`, verifies the archive and every member against pinned SHA256 values, then extracts only the declared public files. Use `--archive /path/to/BC_GPSM_public_replication_20260913.zip` for an already downloaded asset, or `--url` for a mirror with the identical checksum. It refuses conflicting existing files. The asset size and SHA256 checksum are recorded in `asset.json`.

`setup.R` checks the runtime and dependencies without changing a library. If a new dependency library is needed, the optional installer uses the supplied `renv.lock`:

```sh
Rscript replication/setup.R install=true library=replication/library
```

Then start subsequent commands with that library on R's search path, for example by setting `R_LIBS_USER` to its absolute path. The installer needs network access and `renv`; if unavailable, it installs `renv` from CRAN as a setup tool. Dependency installation is separate from the numerical run. The fitting driver itself does not download packages. Installation on every operating system has not been tested.

Check `Rscript --version` before running. A machine with multiple R versions can select a different runtime through its usual `Rscript`; use the R 4.4.2 executable explicitly in that case. The verified numerical platform is Apple Silicon macOS. Exact reproduction on other platforms is not claimed; tied-neighbor selection and compiled learners may differ.

## Reviewer route: 40 fresh diagnostic datasets

```sh
Rscript replication/run.R mode=reviewer output_root=runs/reviewer
```

Output paths are relative to the `replication` directory unless absolute. The command runs both full-size primary applications, all four worked-example specifications, 100 fixed-prediction permutations and coordinate/coding checks, and 40 paired diagnostic datasets: 20 each in the five-arm normal and bounded cells at n = 1500. The diagnostic methods share data, five folds and 999 exponential draws. The common subset is suitable for inspecting a failure mechanism alongside oracle-outcome cases; its Monte Carlo precision is much lower than that of the 750-dataset study. `mode=short` uses two datasets per selected cell and is only an execution check.

The current package requests point estimates for the diagnostic runner; the runner constructs its own common multiplier perturbations. AIPW and outcome-regression comparisons are point estimators only. Restricting donors to an evaluation fold is a diagnostic variant, not the companion paper's certified reference estimator. Changing the number of arms also changes normalization, allocation and donor availability, so it does not isolate a pure dimension effect.

## Full computation and explicit reuse

```sh
Rscript replication/run.R mode=full output_root=runs/full workers=4
```

This regenerates all historical numerical components, including 22,000 main-study datasets (66,000 method fits), 5,000 higher-arm datasets, 38 application fits and 2,400 donor-count fits. It then runs the complete current 750-dataset diagnostic study and application suite. Expect hours. Use an output path inside this replication folder for fresh historical computation; its original source guard records component inputs relative to the portable project. The main simulation can use up to four workers. Historical manuscript compilation is not part of this numerical route.

To reuse the released historical numerical evidence explicitly:

```sh
Rscript replication/run.R mode=full output_root=runs/full_reuse legacy_root=bundled
```

This still runs the complete current study. The public verifier checks every released numerical file's checksum and the expected checkpoint/summary counts. `LEGACY_POLICY.txt` records reuse. This is **not** fresh end-to-end regeneration of the historical studies. The public asset deliberately omits private session paths, installed libraries, manuscript PDFs and internal review documents. Its public-only manifest is a separate contract, not a claim that the omitted private all-files manifest was reproduced.

Existing run directories are reused only when source, input, dependency, setting and output checks pass. Changed or incomplete conflicting directories are rejected; choose a new output directory rather than deleting evidence to force reuse. `FIRST_EXECUTION.rds` preserves the first successful invocation separately from later verified reuse.

## Results and provenance

- `PUBLIC_EVIDENCE_MANIFEST.csv` (extracted by `prepare.py`) lists the released input/numerical files and exact hashes.
- `provenance/CODE_SOURCE_CROSSWALK.json` separates unchanged numerical source copies from the public orchestration and metadata adaptations.
- `provenance/OUTPUT_TO_SCRIPT_MAP.json` maps result families to numerical scripts, inputs and producing versions. `provenance/OUTPUT_TO_SCRIPT_MAP.md` provides the readable guide.
- `provenance/DATA_SOURCES.md` and `NOTICE.md` document public input provenance and third-party licenses.
- `asset.json` pins the release URL, ZIP hash and manifest hash. Run outputs and extracted assets are excluded from Git by `.gitignore`.

Numerical CSVs and checkpoints retain signed bias, empirical SD, coverage and failure/warning records. Mean-coverage Monte Carlo uncertainty uses dataset-level averages, preserving dependence among contrasts. Negative higher-arm evidence and row-order sensitivity are retained. Plot intervals for coverage describe Monte Carlo uncertainty; they are not treatment-effect intervals.

To regenerate selected public tables/figures without fitting:

```sh
Rscript replication/render.R input_root=bundled output_root=runs/presentation
```

For a new full run, supply its output directory instead of `bundled`. The renderer records explicit input paths/hashes and keeps historical/current evidence separate. The public distribution is numerical source and evidence; journal manuscript files and unpublished companion text are not included.

The outcome-adjustment comparison can also be re-tabulated with **Python 3.11 or later** from the prepared public evidence, without R, fitting or downloads:

```sh
python3 replication/compare_adjustments.py --output runs/adjustments
```

This verifies the pinned public manifest and both input CSV checksums, then writes `CURRENT_ADJUSTMENT_COMPARISON.csv`, `adjustment_vs_unadjusted_table.tex` and a provenance record. The table compares zero adjustment with fitted linear adjustment in all five 150-dataset cells; “Zero” means genuinely zero adjustment, not the historical intercept-only alias. The CSV additionally retains intercept, oracle-outcome, AIPW and regression-only summaries, with no intervals for the latter two. Coverage MCSE uses dataset-level averages of contrast indicators. Its zero value under complete observed coverage does not imply certainty. Use `--evidence-root /path/to/prepared/replication` for a relocated public evidence tree. Existing conflicting outputs are refused. These are re-tabulations of the released study, not newly simulated evidence or proof of interval validity.

The deterministic six-observation identity check is also executable after the reviewer run:

```sh
Rscript replication/examples/hand_reallocation.R replication/runs/reviewer/_library
```

A fresh relocated public reviewer run completed with 40 datasets, 720 method records and 7,200 contrast rows. All 320 audited checkpoint fields matched the corresponding full-study subset exactly; primary application and worked-example CSVs matched byte-for-byte. See `provenance/PUBLIC_REVIEWER_VERIFICATION.json`. Timing is descriptive and included a concurrent presentation check. The final extraction-only manifest guard was additionally tested after this run; no fitting script, input or setting changed.
