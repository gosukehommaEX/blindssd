# Validation

The scripts in this folder compare the functions of blindssd with MCMC, with
packages of other authors, with finer grids and with a second implementation in
Python, which was written by the author of blindssd with other numerical
methods. Run them from the package root after `devtools::load_all()` (or
`library(blindssd)`), for example `source("inst/validation/validate_jags.R")`.

| Script | Comparison | Requirements | Run time |
|---|---|---|---|
| `validate_bdribs_package.R` | `bdribs_post()` against the bdribs package (MCMC by the authors of the BDRIBS method), with a known and with a Gamma-distributed background rate | JAGS 4.x, rjags, coda, bdribs | a few minutes |
| `validate_bssd_package.R` | `map_beta()` and `mapbern_post()` against the bssd package (Stan, by the authors of Brock et al., 2023) for five data sets (one with subject-level historical data, different follow-up times and an arm without events), and for simulated trials of two settings of Brock et al. (2023), with the tolerance 0.04 for the mean of the posterior probability over the trials | bssd (which installs rstan and RBesT) | about 45 minutes |
| `validate_jags.R` | `expbern_post()` and `llbern_post()` against MCMC with JAGS models written from the model specifications of Duncan (2026) | JAGS 4.x, rjags, coda | 10 to 20 minutes |
| `validate_convergence.R` | default integration grid against a finer grid (for LL_BERN, 24 Gauss-Legendre nodes and 721 Chebyshev points) and, for one LL_BERN data set, against a second implementation in Python (`python/ref_llbern_breakpoints.py`); the difference must not exceed the reported integration error | none | a few minutes |
| `validate_sim_oc.R` | simulation results of `sim_oc()` (`inst/reproduce/results/Duncan2026_simulation.rds`) against a second implementation of the simulation in Python (`python/ref_sim_oc.py`): power of BDRIBS(1) and BDRIBS(2) in Figures 3, 4, 5 and 9, power and risk difference of EXP_BERN in scenario 5.2; tolerance four standard errors of the difference of two Monte Carlo estimates | none (reads `python/ref_sim_oc.csv`) | seconds |
| `validate_sim_oc_exact.R` | simulation results of `sim_oc()` for the models of the pooled count (`"BINBETA"`, `"CANARY"` and `"BPPT"`) and the rules `"SPRT"` and `"MAXSPRT"` in a design with one analysis and the same follow-up for all subjects, where the count is the sum of two binomial counts: the signal of each simulated trial against the rule that the count is at least the critical count of `signal_count()`, `bppt_boundary()`, `sprt_boundary()` or `maxsprt_boundary()` (no difference allowed), the proportion of trials with a signal against the exact probability of `count_oc()` and the mean count against its expectation (tolerance four Monte Carlo standard errors); the critical counts and probabilities were predicted in Python with the methods of `python/ref_binbeta.py`, `python/ref_canary.py` and `python/ref_sprt.py` | none | about a minute |
| `validate_maxsprt_package.R` | `maxsprt_boundary()` against `Sequential::CV.Binomial()` and `Sequential::CV.Poisson()` of the R package Sequential (Silva and Kulldorff) for ten schedules of analyses: the critical value (tolerance 1.1e-5 for the binomial and 1.1e-6 for the Poisson likelihood, the rounding of Sequential), the smallest counts with a signal (no difference allowed) and the type I error (binomial, tolerance 1e-9) | Sequential | about a minute |
| `validate_methods_python.R` | the functions added in 0.2.0 (`exptime_post()`, `binbeta_post()`, `canary_post()`, `mapbern_post()`, `map_beta()`, `multibin_post()`), and `expbern_post()` for data that conflict with an informative prior of p, against a second implementation in Python (`python/ref_*.py`, collected in `python/ref_methods.csv`): composite Gauss-Legendre rules split exactly at the thresholds, an exact finite mixture of Beta products for `binbeta_post()`, nested adaptive quadrature for `multibin_post()` and finite sums of Beta functions with 50 digits for `map_beta()`, including data that conflict with informative priors, data in which all subjects had the event, MAP priors from historical control arms with few or no events and with events in all subjects, control priors with a shape parameter below 1, and unblinded studies with a weight of the blinded studies; tolerance 2e-6 for probabilities and 1e-5 relative for means and quantiles | none (reads `python/ref_methods.csv`) | about two minutes |
| `validate_sequential_python.R` | `bppt_post()`, `bppt_boundary()`, `bppt_oc()`, `sprt_boundary()`, `maxsprt_boundary()`, `count_chart()`, `rr_cdf()`, `rr_prior()` and `elicit_prior()` with a given mean against a second implementation in Python (`python/ref_sequential.py` and `python/ref_sprt.py`, values in the CSV files of the same names): the Beta and Gamma distributions of SciPy, boundaries from every count, the distribution of the pooled count carried over the analyses, log likelihood ratios from the log probabilities of SciPy, the distribution of the largest log likelihood ratio of a trial for the critical value of the MaxSPRT, beta-binomial and negative binomial probabilities on the full support, adaptive quadrature and root finding, for the designs of Ball (2011), the examples of Ye et al. (2020) and the priors of Gould (2016); tolerance 1e-10 for probabilities, 1e-8 for the distribution function of the ratio and the log likelihood ratios, 1e-6 relative for prior parameters, and equal counts | none (reads `python/ref_sequential.csv` and `python/ref_sprt.csv`) | about a minute |
| `validate_jags_methods.R` | `exptime_post()`, `binbeta_post()`, `mapbern_post()`, `multibin_post()` and `canary_post()` (Poisson likelihood) against MCMC with JAGS models written from the model specifications of the articles | JAGS 4.x, rjags, coda | 5 to 10 minutes |
| `validate_gould2017_author_grid.R` | the critical counts of Tables III and V of Gould and Wang (2017) computed by a transcription of the authors' grid computations (`python/ref_gould2017_author_grid.csv`) against the published counts, which explains the differences from the exact counts of blindssd in `inst/reproduce/reproduce_Gould2017.R` | none | seconds |
| `summarize.R` | collects the judgements into `results/SUMMARY.md` | none | seconds |

The rjags 4-x package on CRAN does not work with JAGS 5, so JAGS 4.x is
needed.

Each script writes `results/validate_<name>.csv` with one row per item: the
reference value, the blindssd value, the tolerance and the judgement (PASS,
EXPLAINED, FAIL, NOT JUDGED or NO REFERENCE, as in `inst/reproduce`). Reasons for EXPLAINED items
are registered in `explained.csv`. For the MCMC comparisons the tolerance is
four Monte Carlo standard errors computed from the effective sample size.
Each script ends with the self-check of `inst/reproduce/judge.R`, which
shifts the reference values of the PASS items by five times their tolerance
and stops unless all of them become FAIL. The self-check also stops when no
item is PASS (for example, when all tolerances are NA by mistake), because the
judgement is then vacuous.

The folder `python/` contains the Python scripts that computed the expected
values of the tests in `tests/testthat/` and the reference values used by
`validate_convergence.R`, `validate_sim_oc.R`,
`validate_methods_python.R` and `validate_sequential_python.R`. The transcription of the code of Gould and Wang
(2017) is not in the package, because the authors' code has no stated
license; only its counts are included.

For the same reason, the authors' own code of Schnell and Ball (2016) and of
Gould and Wang (2017) is run by scripts outside the package
(`Rpackage/tools/external/` of the project). Their results are copied to
`results/schnell2016_author_code.csv` (posterior summaries of Table 2 from
the authors' sampler with the published seed and with long chains, from a
sampler with the subject-level likelihood, and from blindssd) and
`results/gould2017_author_code.csv` (critical counts of Tables III and V
from the authors' code). They support the explanations in
`inst/reproduce/explained.csv`.
