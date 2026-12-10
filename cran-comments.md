## Submission

This is the first CRAN submission of BC.GPSM, version 0.2.0.

## Test environments

* Local: macOS Tahoe 26.7.3 (aarch64-apple-darwin23), R 4.6.1
* GitHub Actions: macOS and Ubuntu (latest), R release, with the PDF manual;
  Windows (latest), R release, without the PDF manual

## R CMD check results

Local `R CMD check --as-cran` of the built source package:

0 errors | 0 warnings | 2 notes

* This is a new submission.
* HTML validation of the manual was skipped because the HTML Tidy on the local
  system dates from 2006, and math rendering was skipped because the V8
  package is not installed. The PDF manual was checked without problems.

All 1,143 test expectations pass, with no failures, warnings or skips; every
suggested learner package was installed, so the optional learner tests ran.
`spelling::spell_check_package()` reports no unrecognized words.

## Downstream dependencies

There are currently no downstream dependencies because this is a new
submission.
