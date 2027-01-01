# MAPBERN: meta-analytic predictive prior and mixture likelihood

``` r

library(blindssd)
```

## Model

Brock et al. (2023) estimate the posterior probability that the event
probability per unit time on study drug, \\\pi_d\\, exceeds that on
control, \\\pi_c\\, in an ongoing blinded study. Each subject with
follow-up time \\t_i\\ (not the time to the event) has the event with
probability \\1 - (1 - \pi)^{t_i}\\ on the arm received, and the
likelihood of the blinded data is the mixture over the two arms weighted
by the randomization probabilities. The prior of \\\pi_c\\ is the
meta-analytic predictive (MAP) prior from historical control arms, \\
\pi_j \mid a, b \sim \mathrm{Beta}(a b N, (1 - a) b N), \quad a \sim
\mathrm{Beta}(1/3, 1/3), \quad b \sim \mathrm{Beta}(5, 5), \\ where
\\N\\ is the total number of historical subjects, \\a\\ is the mean
event probability and \\b\\ discounts the historical information. The
prior of \\\pi_d\\ is Beta(1/3, 1/3).

[`map_beta()`](https://gosukehommaex.github.io/blindssd/reference/map_beta.md)
integrates the posterior of \\(a, b)\\ by quadrature, which gives the
MAP prior as a mixture of Beta distributions, and
[`mapbern_post()`](https://gosukehommaex.github.io/blindssd/reference/mapbern_post.md)
integrates the two-dimensional posterior of \\(\pi_c, \pi_d)\\. Brock et
al. (2023) use Stan for both steps and fit a mixture to the MCMC draws
of the MAP prior. The likelihood is that of the exponential Bernoulli
mixture model
([`expbern_post()`](https://gosukehommaex.github.io/blindssd/reference/expbern_post.md))
with hazards \\-\log(1 - \pi)\\; only the priors differ.

## Example

``` r

prior <- map_beta(events = c(9, 11, 10), n = c(100, 100, 100))
attr(prior, "moments")
#>       mean         sd 
#> 0.10334757 0.03403532
nrow(prior)
#> [1] 1422
head(prior, 3)
#>            w   shape1   shape2
#> 1 0.04203266 17.25062 148.2004
#> 2 0.04030330 14.91639 128.1470
#> 3 0.03702683 15.25908 150.1920
```

``` r

set.seed(2)
n <- 200
drug <- rbinom(n, 1, 0.75)
y <- rbinom(n, 1, ifelse(drug == 1, 0.18, 0.095))
fit <- mapbern_post(y, t = rep(1, n), k = 3, prior_c = prior)
fit
#> Model: MAPBERN 
#> Tested quantity: ratio rr = pi_d / pi_c
#> P(rr > 1 | data) = 0.8602
#> Signal (posterior probability > 0.95): no
#> Integration error estimate of this probability: 1.1e-05
#> Posterior of rr: mean Inf, median 1.627, 95% interval (0.6569, 4.263)
#> Posterior of pi_d: mean 0.166, median 0.1648, 95% interval (0.09953, 0.2396)
```

The plot method draws the posterior density of the ratio of the event
probabilities with the critical value (solid line), the posterior
probability above it (shaded) and the 95% credible interval (dashed
lines):

``` r

plot(fit)
```

![Posterior density of the ratio of the event
probabilities](mapbern_files/figure-html/fit-plot-1.png)

A prior derived with the RBesT package can be used as well: the rows
`w`, `a` and `b` of a `mixbeta` object are the columns `w`, `shape1` and
`shape2` of `prior_c`.

``` r

# mix: a mixbeta object of the RBesT package
prior_c <- data.frame(w = mix["w", ], shape1 = mix["a", ],
                      shape2 = mix["b", ])
```

## Numerical integration and comparison with MCMC

A MAP prior from few historical events has components with a shape
parameter far below 1, whose densities are nearly flat over a wide range
of \\\mathrm{logit}(\pi_c)\\.
[`mapbern_post()`](https://gosukehommaex.github.io/blindssd/reference/mapbern_post.md)
then integrates over the normal quantile of an envelope of the prior, a
mixture of fewer Beta distributions whose tails are at least as heavy,
so that the tails of the posterior on the integration scale are like
those of the normal distribution
([`?mapbern_post`](https://gosukehommaex.github.io/blindssd/reference/mapbern_post.md)).

Against a second implementation in Python, which was written by the
author of blindssd with other numerical methods (dense composite
Gauss-Legendre rules split exactly at \\\pi_d = rr_0 \pi_c\\ for
[`mapbern_post()`](https://gosukehommaex.github.io/blindssd/reference/mapbern_post.md),
a dense grid over \\(a, b)\\ for
[`map_beta()`](https://gosukehommaex.github.io/blindssd/reference/map_beta.md),
for subject-level data of historical arms without events or with events
in all subjects also finite sums of Beta functions, and, for historical
arms with few events, the MAP model integrated over \\(a, b, \pi_c,
\pi_d)\\ without the mixture of
[`map_beta()`](https://gosukehommaex.github.io/blindssd/reference/map_beta.md)),
the largest absolute difference of the 108 compared quantities is
2.6e-06. A JAGS model with the mixture prior and latent treatment
assignments gives:

| quantity | MCMC | blindssd | judgement |
|:---|---:|---:|:---|
| P(pi_d \> pi_c \| data) | 0.9574 | 0.9570 | PASS |
| posterior mean of pi_c | 0.1011 | 0.1014 | PASS |
| MCMC proportion below the blindssd posterior median | 0.5000 | 0.4976 | PASS |

## Comparison with the bssd package

The authors of Brock et al. (2023) provide the R package bssd
(<https://CRAN.R-project.org/package=bssd>), which samples the same
model with Stan. `inst/validation/validate_bssd_package.R` compares both
steps, the MAP prior and the posterior with the same mixture prior, for
5 data sets with version 0.5.2: 25 of 25 values agree within four Monte
Carlo standard errors. The mean of the posterior probability over
simulated trials of two settings of the article (20 and 10 trials) is
0.45 and 0.46 with bssd and 0.47 and 0.46 with blindssd.

| quantity | bssd | blindssd | judgement |
|:---|---:|---:|:---|
| mean of the MAP prior, historical events 9/11/10 of 100/100/100, 30 events of 200, k = 3 | 0.1030 | 0.1033 | PASS |
| P(pi_c \<= 0.1033) under the MAP prior, historical events 9/11/10 of 100/100/100, 30 events of 200, k = 3 | 0.5353 | 0.5339 | PASS |
| P(pi_d \> pi_c \| data), historical events 9/11/10 of 100/100/100, 30 events of 200, k = 3 | 0.8692 | 0.8635 | PASS |
| posterior mean of pi_c, historical events 9/11/10 of 100/100/100, 30 events of 200, k = 3 | 0.1041 | 0.1044 | PASS |
| posterior mean of pi_d, historical events 9/11/10 of 100/100/100, 30 events of 200, k = 3 | 0.1673 | 0.1661 | PASS |
| mean of the MAP prior, historical events 1/0/1 of 40/40/40, 5 events of 200, k = 3 | 0.0255 | 0.0254 | PASS |
| P(pi_c \<= 0.0254) under the MAP prior, historical events 1/0/1 of 40/40/40, 5 events of 200, k = 3 | 0.6208 | 0.6267 | PASS |
| P(pi_d \> pi_c \| data), historical events 1/0/1 of 40/40/40, 5 events of 200, k = 3 | 0.4774 | 0.4816 | PASS |
| posterior mean of pi_c, historical events 1/0/1 of 40/40/40, 5 events of 200, k = 3 | 0.0324 | 0.0324 | PASS |
| posterior mean of pi_d, historical events 1/0/1 of 40/40/40, 5 events of 200, k = 3 | 0.0230 | 0.0231 | PASS |
| mean of the MAP prior, historical events 3/5/8/5/9/14 of 50/50/50/100/100/100, 14 events of 150, k = 1 | 0.0984 | 0.0989 | PASS |
| P(pi_c \<= 0.0989) under the MAP prior, historical events 3/5/8/5/9/14 of 50/50/50/100/100/100, 14 events of 150, k = 1 | 0.5353 | 0.5284 | PASS |
| P(pi_d \> pi_c \| data), historical events 3/5/8/5/9/14 of 50/50/50/100/100/100, 14 events of 150, k = 1 | 0.3387 | 0.3341 | PASS |
| posterior mean of pi_c, historical events 3/5/8/5/9/14 of 50/50/50/100/100/100, 14 events of 150, k = 1 | 0.1054 | 0.1052 | PASS |
| posterior mean of pi_d, historical events 3/5/8/5/9/14 of 50/50/50/100/100/100, 14 events of 150, k = 1 | 0.0739 | 0.0736 | PASS |
| mean of the MAP prior, historical events 4/6 of 80/120, 16 events of 180, k = 2 | 0.0562 | 0.0560 | PASS |
| P(pi_c \<= 0.0560) under the MAP prior, historical events 4/6 of 80/120, 16 events of 180, k = 2 | 0.5591 | 0.5640 | PASS |
| P(pi_d \> pi_c \| data), historical events 4/6 of 80/120, 16 events of 180, k = 2 | 0.7234 | 0.7188 | PASS |
| posterior mean of pi_c, historical events 4/6 of 80/120, 16 events of 180, k = 2 | 0.0613 | 0.0619 | PASS |
| posterior mean of pi_d, historical events 4/6 of 80/120, 16 events of 180, k = 2 | 0.0914 | 0.0914 | PASS |
| mean of the MAP prior, historical events 0/2/1 of 40/40/40, 5 events of 200, k = 3, historical follow-up 0.5/1/1.5 years | 0.0330 | 0.0328 | PASS |
| P(pi_c \<= 0.0328) under the MAP prior, historical events 0/2/1 of 40/40/40, 5 events of 200, k = 3, historical follow-up 0.5/1/1.5 years | 0.6052 | 0.6111 | PASS |
| P(pi_d \> pi_c \| data), historical events 0/2/1 of 40/40/40, 5 events of 200, k = 3, historical follow-up 0.5/1/1.5 years | 0.3830 | 0.3758 | PASS |
| posterior mean of pi_c, historical events 0/2/1 of 40/40/40, 5 events of 200, k = 3, historical follow-up 0.5/1/1.5 years | 0.0390 | 0.0399 | PASS |
| posterior mean of pi_d, historical events 0/2/1 of 40/40/40, 5 events of 200, k = 3, historical follow-up 0.5/1/1.5 years | 0.0213 | 0.0206 | PASS |

## Reproduction of Brock et al. (2023)

`inst/reproduce/reproduce_Brock2023_simulation.R` repeats the simulation
of Tables 1 (common events) and 3 (rare events) for the heterogeneity
levels None and High with 1000 trials per setting, and
`inst/reproduce/reproduce_Brock2023.R` compares the mean of the
posterior probability \\\gamma = P(\pi_d \> \pi_c \mid \mathrm{data})\\
over the trials.

The article does not give the follow-up times of the historical
subjects. The test data sets of the package bssd of the authors
(<https://github.com/openpharma/bssd>) contain historical arms with 0.5,
1 and 1.5 years of follow-up, in the order of the multipliers of the
hazard (0.5, 1 and 1.5 with high heterogeneity), and the simulation uses
these times. The arms with a high hazard then also have a long follow-up
and more information. The published mean is reproduced in 81 of the 96
settings.

In the other 15 settings, all with rare events and \\N = 120\\
historical subjects, the mean of blindssd is lower by 0.06 to 0.16.
These differences have the direction and the size of the effect of the
two approximations of the MAP prior in the article:

- A mixture of Beta densities is fitted with the R package RBesT. Since
  version 1.6-0, RBesT constrains the shape parameters of the fitted
  densities to be greater than 1 by default; the article cites version
  1.6-1. The 120 subjects have two to three events on average. With zero
  to two events, a large part of the MAP prior comes from Beta densities
  with a first shape parameter below 1, and the constrained mixture is
  much closer to zero than the MAP prior, so that \\\gamma\\ is too
  large.
- The mixture is fitted to MCMC draws. With the default settings of the
  sampler, the draws of the Stan model of bssd contain too few values
  close to zero, which makes this effect smaller.

`inst/reproduce/reproduce_Brock2023_mixture.R` repeats the trials of all
16 settings with rare events and \\N = 120\\ with constrained mixtures
of draws of
[`bssd::stan_map_patient_data()`](https://openpharma.github.io/bssd/reference/stan_map_patient_data.html),
which give the published mean within the tolerance in 16 of these
settings. The table also shows constrained mixtures of independent draws
from the MAP prior of blindssd, whose mean is higher in most settings:

| Heterogeneity | n | Hazard ratio | Published | Constrained mixture, MCMC draws | Constrained mixture, independent draws | Unconstrained mixture, MCMC draws | MAP prior (blindssd) |
|:---|---:|---:|---:|---:|---:|---:|---:|
| None | 50 | 1 | 0.55 | 0.55 | 0.60 | 0.47 | 0.48 |
| None | 50 | 2 | 0.65 | 0.65 | 0.69 | 0.58 | 0.59 |
| None | 100 | 1 | 0.56 | 0.58 | 0.63 | 0.46 | 0.47 |
| None | 100 | 2 | 0.69 | 0.68 | 0.72 | 0.58 | 0.59 |
| None | 200 | 1 | 0.57 | 0.58 | 0.64 | 0.44 | 0.45 |
| None | 200 | 2 | 0.70 | 0.70 | 0.73 | 0.59 | 0.60 |
| None | 1000 | 1 | 0.59 | 0.61 | 0.66 | 0.43 | 0.45 |
| None | 1000 | 2 | 0.73 | 0.72 | 0.74 | 0.61 | 0.61 |
| High | 50 | 1 | 0.51 | 0.55 | 0.60 | 0.46 | 0.47 |
| High | 50 | 2 | 0.62 | 0.62 | 0.66 | 0.54 | 0.55 |
| High | 100 | 1 | 0.52 | 0.52 | 0.58 | 0.42 | 0.43 |
| High | 100 | 2 | 0.66 | 0.65 | 0.69 | 0.55 | 0.56 |
| High | 200 | 1 | 0.53 | 0.53 | 0.61 | 0.41 | 0.42 |
| High | 200 | 2 | 0.67 | 0.68 | 0.72 | 0.56 | 0.57 |
| High | 1000 | 1 | 0.55 | 0.53 | 0.59 | 0.38 | 0.39 |
| High | 1000 | 2 | 0.70 | 0.69 | 0.72 | 0.58 | 0.59 |

The article reports neither the settings of the sampler nor whether the
default constraint was used, so the explanation is inferred from the
agreement of the results.
[`mapbern_post()`](https://gosukehommaex.github.io/blindssd/reference/mapbern_post.md)
uses the MAP prior of
[`map_beta()`](https://gosukehommaex.github.io/blindssd/reference/map_beta.md)
without such an approximation. When a mixture fitted with RBesT is given
as `prior_c` and there are few historical events, it should be fitted
with `constrain_gt1 = FALSE`, which is also the default of
[`bssd::fit_mixture()`](https://openpharma.github.io/bssd/reference/fit_mixture.html).

## References

Brock, K., Chen, C., Ho, S., Fuller, G., Woolfolk, J., McShea, C. and
Penard, N. (2023). A Bayesian method for safety signal detection in
ongoing blinded randomised controlled trials. *Pharmaceutical
Statistics*, 22(2), 378–395. <https://doi.org/10.1002/pst.2278>
