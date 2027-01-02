# Why MCMC is not needed

``` r

library(blindssd)
```

## The posteriors are low-dimensional

Several of the methods implemented in blindssd were published with
Markov chain Monte Carlo (MCMC) sampling. MCMC is a general way to
explore a posterior distribution with many parameters, but its results
carry Monte Carlo error, depend on the seed, need convergence checks
and, for simulation studies of the operating characteristics, take much
time. In the models of blinded safety data, the posterior has few
parameters once the treatment assignment of the subjects is summed out
of the likelihood:

| Model | Function | Integration variables | Dimension |
|----|----|----|----|
| BDRIBS | [`bdribs_post()`](https://gosukehommaex.github.io/blindssd/reference/bdribs_post.md) | probability \\p\\ that a subject with the event is on study drug | 1 |
| BINBETA, EXPTIME, MAPBERN | [`binbeta_post()`](https://gosukehommaex.github.io/blindssd/reference/binbeta_post.md), [`exptime_post()`](https://gosukehommaex.github.io/blindssd/reference/exptime_post.md), [`mapbern_post()`](https://gosukehommaex.github.io/blindssd/reference/mapbern_post.md) | control and study drug parameters | 2 |
| MULTIBIN | [`multibin_post()`](https://gosukehommaex.github.io/blindssd/reference/multibin_post.md) | common rate ratio (the control probability of each study is integrated separately inside) | 1 |
| CANARY | [`canary_post()`](https://gosukehommaex.github.io/blindssd/reference/canary_post.md) | control parameter and the metric (binomial), or the metric (Poisson) | 2 or 1 |
| EXP_BERN | [`expbern_post()`](https://gosukehommaex.github.io/blindssd/reference/expbern_post.md) | placebo rate and \\p\\ | 2 |
| LL_BERN | [`llbern_post()`](https://gosukehommaex.github.io/blindssd/reference/llbern_post.md) | two log-logistic parameters of each arm | 4 |
| MAP prior | [`map_beta()`](https://gosukehommaex.github.io/blindssd/reference/map_beta.md) | parameters of the Beta distribution of the historical control rates | 2 |
| BPPT | [`bppt_post()`](https://gosukehommaex.github.io/blindssd/reference/bppt_post.md) | none (conjugate prior) | 0 |
| Control charts | [`count_chart()`](https://gosukehommaex.github.io/blindssd/reference/count_chart.md), [`rr_cdf()`](https://gosukehommaex.github.io/blindssd/reference/rr_cdf.md) | finite sums, or one dimension | 0 or 1 |

[`bdribs_post()`](https://gosukehommaex.github.io/blindssd/reference/bdribs_post.md)
integrates with
[`stats::integrate()`](https://rdrr.io/r/stats/integrate.html); the
other functions use Gauss-Legendre and Chebyshev quadrature on a region
located by a coarse grid, and, with `control$check = TRUE`, repeat the
computation on a finer grid and report an estimate of the integration
error. With one or two integration variables, such rules reach errors
far below the Monte Carlo error of a practical MCMC run. With the four
integration variables of LL_BERN, the default grid of
[`llbern_post()`](https://gosukehommaex.github.io/blindssd/reference/llbern_post.md)
is a compromise between accuracy and computing time, as the next section
shows.

## Accuracy

Three kinds of comparison in `inst/validation` show the accuracy. The
table summarizes the first two: for each model, the number of compared
values (posterior probabilities, means and quantiles, distribution
functions, boundaries and prior parameters) and their largest absolute
difference from a second implementation in Python, which was written by
the author of blindssd with other numerical methods (dense grids,
adaptive quadrature, exact finite sums or closed forms;
`validate_methods_python.R` and `validate_sequential_python.R`), or from
the same function on a finer grid (`validate_convergence.R`). The priors
are those of
[`elicit_prior()`](https://gosukehommaex.github.io/blindssd/reference/elicit_prior.md)
and
[`rr_prior()`](https://gosukehommaex.github.io/blindssd/reference/rr_prior.md).

| Model          | Compared with        | Values | Largest difference |
|:---------------|:---------------------|-------:|-------------------:|
| BINBETA        | Python               |     56 |            8.2e-06 |
| EXPTIME        | Python               |     36 |            4.1e-08 |
| MAPBERN        | Python               |     62 |            1.2e-06 |
| MULTIBIN       | Python               |     65 |            6.0e-04 |
| CANARY         | Python               |     33 |            5.8e-07 |
| EXP_BERN       | Python               |     30 |            5.3e-08 |
| EXP_BERN       | finer grid           |      8 |            7.7e-09 |
| LL_BERN        | finer grid           |      8 |            8.3e-04 |
| LL_BERN        | Python (data set L1) |      2 |            8.8e-04 |
| MAP prior      | Python               |     46 |            2.6e-06 |
| BPPT           | Python               |    560 |            5.0e-13 |
| Control charts | Python               |    165 |            3.8e-14 |
| Priors         | Python               |     26 |            2.6e-10 |

- The models with one or two integration variables, the MAP prior, BPPT,
  the control charts and the priors: all 1087 values agree within
  6.0e-04. BDRIBS, whose single integral is computed by adaptive
  quadrature, is compared with Python in the tests of the package
  (`tests/testthat/test-bdribs_post.R`).
- LL_BERN, with four integration variables: for the data set L1 of
  `validate_convergence.R`, whose posterior of \\\sigma_d\\ has much
  mass near zero, the posterior probability with the default grid
  differs by 8.3e-04 from the finer grid and by 8.8e-04 from the Python
  reference. Both differences are within the integration error estimate
  that
  [`llbern_post()`](https://gosukehommaex.github.io/blindssd/reference/llbern_post.md)
  reports for these data (1.1e-03, element `integration$error`). For the
  other three data sets, the posterior probabilities differ from the
  finer grid by at most 2.0e-05. The finer grid,
  `control = list(n_outer = 24, n_inner = 721)`, is within 5.1e-05 of
  the Python reference for L1.
- MCMC with JAGS (`validate_jags.R`, `validate_jags_methods.R`) and with
  the bdribs package of the authors of BDRIBS
  (`validate_bdribs_package.R`), with 4 chains of 50,000 iterations
  after a burn-in of 5,000 for the JAGS models: 81 of the 81 values
  agree within four Monte Carlo standard errors, and the largest
  difference is 2.6 standard errors. The median Monte Carlo standard
  error of these values is 1.7e-03.

For the models with at most two integration variables, the largest
difference from the Python implementation and the finer grids is thus
more than 1 times smaller than the median Monte Carlo standard error of
MCMC with long chains. For LL_BERN, the integration error of the default
grid can be of the same order as that standard error. Unlike the Monte
Carlo error, it does not depend on a seed, it is estimated and reported
with every fit, and it can be reduced with a finer grid through
`control`, at the cost of computing time.

## Speed

The following fits use the simulated subject-level data of the README
(150 subjects, analysis at week 117); the times are those of the
computer that built this article.

``` r

set.seed(2026)
d <- sim_blinded(n = 150, k = 1, accrual = 26, follow_up = 104,
                 analysis_time = 117, dist = "loglogistic",
                 par_p = c(7.3, 0.8), par_d = c(5.85, 0.8))
tar <- time_at_risk(d$follow_up, d$event, d$event_time)
lambda_hp <- -log(1 - ll_cdf(104, mu = 7.3, sigma = 0.8)) / 104
pt_weeks <- 75 * 104
timing <- function(expr) {
  t0 <- proc.time()[["elapsed"]]
  fit <- expr
  c(seconds = proc.time()[["elapsed"]] - t0, prob = fit$prob)
}
res <- rbind(
  BDRIBS1 = timing(bdribs_post(y = tar[["n_event"]],
                               exposure = tar[["exposure"]], k = 1,
                               lambda_hp = lambda_hp, pt_hp = pt_weeks,
                               df = 2)),
  EXP_BERN = timing(expbern_post(y = d$event, t = d$follow_up, k = 1,
                                 lambda_hp = lambda_hp, pt_hp = pt_weeks,
                                 df = 2)),
  LL_BERN = timing(llbern_post(y = d$event, t = d$follow_up, k = 1,
                               mu_hp = 7.3, sigma_hp = 0.8,
                               pt_hp = pt_weeks / 52, df_p = 2,
                               t_star = 104)))
knitr::kable(res, digits = c(2, 4))
```

|          | seconds |   prob |
|:---------|--------:|-------:|
| BDRIBS1  |    0.11 | 0.7909 |
| EXP_BERN |    0.41 | 0.8203 |
| LL_BERN  |    7.92 | 0.9351 |

Each fit includes the check on a finer grid and the quantiles. In
simulations,
[`sim_oc()`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md)
calls the functions with `details = FALSE` and without the check, which
is faster again. A simulation study with thousands of trials and several
analyses per trial, as in
`inst/reproduce/reproduce_Duncan2026_simulation.R`, takes hours with
numerical integration on a laptop, and the results are the same on every
run with the same seed of the data.

## Scope of the numerical integration

The numerical integration is feasible because the models of blindssd
have at most four parameters that have to be integrated together. Models
with many parameters, such as hierarchical models over several adverse
events, study-specific random effects for many studies, or covariates,
cannot be integrated on grids; they need MCMC or other approximations.
