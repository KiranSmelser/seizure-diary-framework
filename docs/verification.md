# Verification

The development environment was R 4.3.0 on Apple silicon macOS. A fresh project bootstrapped renv from CRAN and restored the locked dependencies into an empty project library with the help of a populated renv package cache. The restored project reported a consistent state. This check did not build every archived dependency from source. On this machine Matrix and dplyr reported that their binaries were built under R 4.3.1. The checks below ran successfully under R 4.3.0.

Run from the root in an activated project.

```r
source("tests/check.R")
source("run_example.R")
source("tests/integration.R")
source("tests/repeat.R")
```

- The calculation checks cover missing exposure, invalid event rows, leap dates, partial calendar months, zero variability, risk denominators, clump boundaries, autocorrelation against stats::acf, segment totals after shuffling, split eligibility, zero transitions and clinical feature construction.
- Integration checks cover synthetic group membership, held-out probability sums, all model families, segment exposure, sensitivity output, zero-event participants, temporal dimensions and the figure set. For an existing full example run, use `Rscript tests/integration.R output/example/full`.
- The repeat check compares every CSV from two demo runs. PDF timestamps and session information are intentionally excluded.
- Development also exercised a count-only diary without optional predictors, and full resampling on the synthetic cohort. After the full computation, type-specific burden subsets were corrected to restrict membership to participants with that type. This branch was rerun and checked independently. The final plotting functions were also checked on the saved full results.
- A separate development comparison evaluated original and companion functions with identical artificial inputs and random seeds. Exact matches were obtained for robust scaling, fold assignment, rolling feature extraction, segment likelihood, joint segmentation, local bootstrap, stable-rate simulation, recurrence statistics, clump summaries and lag autocorrelations. The study code is not required or included in the tests.

These checks cover implementation behavior. They do not establish clinical validity, prospective performance or equivalence of entire study outputs. R versions, math libraries and random-number implementations can affect numerical results.
