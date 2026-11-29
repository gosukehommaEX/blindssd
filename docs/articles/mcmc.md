# Why MCMC is not needed

``` r

library(bssd)
```

## The posteriors are low-dimensional

Several of the methods implemented in bssd were published with Markov
chain Monte Carlo (MCMC) sampling. MCMC is a general way to explore a
posterior distribution with many parameters, but its results carry Monte
Carlo error, depend on the seed, need convergence checks and, for
simulation studies of the operating characteristics, take much time. In
the models of blinded safety data, the posterior has few parameters once
the treatment assignment of the subjects is summed out of the
likelihood:

| Model | Function | Integration variables | Dimension |
|----|----|----|----|
| BDRIBS | [`bdribs_post()`](https://gosukehommaex.github.io/bssd/reference/bdribs_post.md) | probability \\p\\ that a subject with the event is on study drug | 1 |
| BINBETA, EXPTIME, MAPBERN | [`binbeta_post()`](https://gosukehommaex.github.io/bssd/reference/binbeta_post.md), [`exptime_post()`](https://gosukehommaex.github.io/bssd/reference/exptime_post.md), [`mapbern_post()`](https://gosukehommaex.github.io/bssd/reference/mapbern_post.md) | control and study drug parameters | 2 |
| MULTIBIN | [`multibin_post()`](https://gosukehommaex.github.io/bssd/reference/multibin_post.md) | common rate ratio (the control probability of each study is integrated separately inside) | 1 |
| CANARY | [`canary_post()`](https://gosukehommaex.github.io/bssd/reference/canary_post.md) | control parameter and the metric (binomial), or the metric (Poisson) | 2 or 1 |
| EXP_BERN | [`expbern_post()`](https://gosukehommaex.github.io/bssd/reference/expbern_post.md) | placebo rate and \\p\\ | 2 |
| LL_BERN | [`llbern_post()`](https://gosukehommaex.github.io/bssd/reference/llbern_post.md) | two log-logistic parameters of each arm | 4 |
| MAP prior | [`map_beta()`](https://gosukehommaex.github.io/bssd/reference/map_beta.md) | parameters of the Beta distribution of the historical control rates | 2 |
| BPPT | [`bppt_post()`](https://gosukehommaex.github.io/bssd/reference/bppt_post.md) | none (conjugate prior) | 0 |
| Control charts | [`count_chart()`](https://gosukehommaex.github.io/bssd/reference/count_chart.md), [`rr_cdf()`](https://gosukehommaex.github.io/bssd/reference/rr_cdf.md) | finite sums, or one dimension | 0 or 1 |

[`bdribs_post()`](https://gosukehommaex.github.io/bssd/reference/bdribs_post.md)
integrates with
[`stats::integrate()`](https://rdrr.io/r/stats/integrate.html); the
other functions use Gauss-Legendre and Chebyshev quadrature on a region
located by a coarse grid, and, with `control$check = TRUE`, repeat the
computation on a finer grid and report an estimate of the integration
error. In up to four dimensions, such rules can reach errors far below
the Monte Carlo error of a practical MCMC run.

## Accuracy

Three kinds of comparison in `inst/validation` show the accuracy:

- The default integration grids against finer grids: for the 9 posterior
  probabilities of `validate_convergence.R`, the largest difference is
  8.8e-04.
- Independent Python computations on dense grids or in closed form: the
  largest difference of the 1004 compared values of
  `validate_methods_python.R` and `validate_sequential_python.R` is
  8.2e-06.
- MCMC with JAGS (`validate_jags.R`, `validate_jags_methods.R`) and with
  the bdribs package of the authors of BDRIBS
  (`validate_bdribs_package.R`), with 4 chains of 50,000 iterations
  after a burn-in of 5,000 for the JAGS models: 75 of the 75 values
  agree within four Monte Carlo standard errors, and the largest
  difference is 2.6 standard errors. The differences are those of the
  MCMC estimates, whose standard errors are of the order of 1.7e-03.

The numerical integration is thus several orders of magnitude more
precise than MCMC with long chains.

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
| BDRIBS1  |    0.06 | 0.7909 |
| EXP_BERN |    0.22 | 0.8203 |
| LL_BERN  |    4.80 | 0.9351 |

Each fit includes the check on a finer grid and the quantiles. In
simulations,
[`sim_oc()`](https://gosukehommaex.github.io/bssd/reference/sim_oc.md)
calls the functions with `details = FALSE` and without the check, which
is faster again. A simulation study with thousands of trials and several
analyses per trial, as in
`inst/reproduce/reproduce_Duncan2026_simulation.R`, takes hours with
numerical integration on a laptop, and the results are the same on every
run with the same seed of the data.

## When MCMC would be needed

The approach relies on the small number of parameters. Models with many
parameters, such as hierarchical models over several adverse events,
study-specific random effects for many studies, or covariates, cannot be
integrated on grids, and MCMC (or other approximations) is then the tool
of choice. The models of bssd are not of this kind.
