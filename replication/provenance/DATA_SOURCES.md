# Public input provenance

The two original input RDS files were checked under R 4.4.2 against objects independently reconstructed from newly downloaded, version-pinned CRAN source archives. `identical()` passed for the full objects, including data types, attributes, missingness, names and row order. Neither input was altered for public distribution.

| Input | Source | Source version | Shape | License |
|---|---|---|---|---|
| actg175.rds | speff2trial::ACTG175 | 1.0.5 | 2,139 × 27 | GPL-2 |
| project_star.rds | AER::STAR | 1.2-17 | 11,598 × 47 | GPL-2 or GPL-3 |

`UPSTREAM_DATA_VERIFICATION.csv` records archive and RDS SHA256 values and exact-object comparison results. Original package DESCRIPTION and dataset Rd files are alongside this record. The analysis frame construction is explicit in `Package_Manuscript/analysis/R/stage_c_frames.R`: ACTG retains 2,139 participants, and the descriptive kindergarten STAR analysis uses 5,765 complete cases. The source STAR dataset's full row count is not the analysis sample size.

The original `data_sources.csv` retains its download date and public URLs. Full upstream source archives are in the separately released evidence asset, under `upstream/`. See `../NOTICE.md` for attribution and licenses.
