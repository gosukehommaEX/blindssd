# Posterior of the pooled event proportion or rate (BPPT)

Computes the posterior probability that the event proportion or rate,
pooled over the blinded arms, exceeds a critical value: the Bayesian
posterior probability threshold (BPPT) method of Ball (2011) for the
proportion of subjects with the event and of Ye et al. (2020) for the
proportion and for the event rate per unit of exposure.

## Usage

``` r
bppt_post(
  y,
  n = NULL,
  exposure = NULL,
  prior,
  crit,
  cutoff = 0.95,
  level = 0.95
)
```

## Arguments

- y:

  Number of subjects with the event (binomial likelihood) or number of
  events (Poisson likelihood), a non-negative integer.

- n:

  Number of subjects (binomial likelihood). Give either `n` or
  `exposure`.

- exposure:

  Total exposure, for example in patient-years (Poisson likelihood).

- prior:

  Parameters of the prior: `c(shape1, shape2)` of the Beta prior of the
  proportion, or `c(shape, rate)` of the Gamma prior of the rate.

- crit:

  Critical value of the pooled proportion or rate.

- cutoff:

  Posterior probability threshold for a signal.

- level:

  Probability of the equal-tailed credible interval.

## Value

An object of class `blindssd_post` with model `"BPPT"`: the posterior
probability `prob`, the logical `signal`, the posterior summary `rr`
(mean, median and credible interval) of the pooled proportion `theta` or
rate `lambda`, the parameters of the posterior in `posterior`, its
distribution function on a grid in `post_cdf` (used by
[`plot.blindssd_post`](https://gosukehommaex.github.io/blindssd/reference/plot.blindssd_post.md)),
and the elements `rr_label`, `rr0` (`crit`), `cutoff`, `level`, `data`,
`prior` and `integration` (the closed form, with error 0) as in the
other models.

## Details

With `n` subjects of whom `y` had the event, the pooled proportion
\\\theta\\ has the prior \\\mathrm{Beta}(a, b)\\ and the posterior
\\\mathrm{Beta}(a + y, b + n - y)\\; with `y` events in the total
exposure `exposure`, the pooled rate \\\lambda\\ has the prior
\\\mathrm{Gamma}(a, b)\\ (shape and rate) and the posterior
\\\mathrm{Gamma}(a + y, b + \mathrm{exposure})\\. A signal is declared
when \\P(\theta \> \mathrm{crit} \mid y) \> \\ `cutoff`. The method does
not use the two-arm structure of the blinded data: the critical value is
a proportion or rate that would be of concern for the pooled arms,
determined from historical data of the control treatment. Ball (2011)
sets the prior to \\a + b = m\\, the minimum sample size, with mean
`crit`; Ball (2011) and Ye et al. (2020) signal when the probability is
at least the threshold, which differs from the rule here only when the
probability equals `cutoff` exactly.

## References

Ball, G. (2011). Continuous safety monitoring for randomized controlled
clinical trials with blinded treatment information. Part 4: One method.
*Contemporary Clinical Trials*, 32(Suppl. 1), S11–S17.
[doi:10.1016/j.cct.2011.05.008](https://doi.org/10.1016/j.cct.2011.05.008)

Ye, J., Wen, S., Schoenfelder, J. and Islam, S. (2020). Quantitative
safety monitoring in clinical trials: application of multiple
statistical methodologies for infrequent events. *Therapeutic Innovation
& Regulatory Science*, 54, 1175–1184.
[doi:10.1007/s43441-020-00142-2](https://doi.org/10.1007/s43441-020-00142-2)

## See also

[`bppt_boundary`](https://gosukehommaex.github.io/blindssd/reference/bppt_boundary.md)
for the smallest count with a signal,
[`bppt_oc`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md)
for the operating characteristics of continuous monitoring.

## Examples

``` r
# Ye et al. (2020), Table 2: 1 myocardial infarction among 256 subjects,
# background proportion 0.0022
bppt_post(y = 1, n = 256, prior = c(1, 1), crit = 0.0022, cutoff = 0.8)
#> Model: BPPT 
#> Tested quantity: proportion theta of subjects with the event, pooled over the arms
#> P(theta > 0.0022 | data) = 0.8895
#> Signal (posterior probability > 0.8): yes
#> Posterior of theta: mean 0.007752, median 0.006522, 95% interval (0.0009438, 0.02149)
# Table 3: 1 event in 12.59 patient-years, background rate 0.0045
bppt_post(y = 1, exposure = 12.59, prior = c(0.001, 0.001),
          crit = 0.0045, cutoff = 0.8)
#> Model: BPPT 
#> Tested quantity: event rate lambda, pooled over the arms
#> P(lambda > 0.0045 | data) = 0.9451
#> Signal (posterior probability > 0.8): yes
#> Posterior of lambda: mean 0.0795, median 0.05513, 95% interval (0.002019, 0.2931)
```
