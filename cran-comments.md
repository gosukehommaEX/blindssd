## Submission

This is the first submission of bssd to CRAN.

## Test environments

* Local: Windows 11 x64 (build 26200), R version 4.6.1 (2026-06-24 ucrt)

## R CMD check results

0 errors | 0 warnings | 0 notes

## Other notes

* The folders `inst/reproduce` and `inst/validation` contain scripts that
  reproduce published results with the functions of the package and compare
  the functions with independent computations, together with their saved
  results, which some vignettes read. The scripts are not run during
  R CMD check. Some validation scripts compare the results with MCMC in JAGS
  and need the packages rjags, coda and bdribs, which the package itself
  does not use.
