## Resubmission

This is a resubmission of the package submitted on 2026-11-30 as bssd 0.2.0.
CRAN asked for a new name, because another package named bssd had been
submitted on 2026-10-20. The package is now called blindssd (safety signal
detection for blinded data). Apart from the name (the package name, the
names of the S3 classes, of some files and of the overview vignette, and the
URLs of the GitHub repository and of the website), nothing was changed.

## Test environments

* Local: Windows 11 x64 (build 26200), R version 4.6.1 (2026-06-24 ucrt)
* win-builder: R Under development (unstable) (2026-11-17 r90926 ucrt) and
  R version 4.6.2 (2026-10-29 ucrt)
* GitHub Actions: macOS (R release), Windows (R release), Ubuntu (R devel,
  release and oldrel-1)

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  New submission
  Possibly misspelled words in DESCRIPTION:
    Mukhopadhyay, Schnell, Waterhouse, al, et

  This is a new submission. The flagged words are the names of the authors
  of the implemented methods and the parts of "et al.".

## Other notes

* The folders `inst/reproduce` and `inst/validation` contain scripts that
  reproduce published results with the functions of the package and compare
  the functions with independent computations, together with their saved
  results, which some vignettes read. The scripts are not run during
  R CMD check. Some validation scripts compare the results with MCMC in JAGS
  and need the packages rjags, coda and bdribs, which the package itself
  does not use.
* When the argument `seed` of `sim_oc()` is given, the function calls
  `set.seed()` and restores the random number state of the caller
  (`.Random.seed` in the global environment) on exit, as
  `withr::local_seed()` does, so that it does not change the random numbers
  of later code. It does not otherwise modify the global environment.
