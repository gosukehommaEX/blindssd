# Posterior of the rate ratio from blinded event counts of several studies

Computes the posterior distribution of a rate ratio common to several
blinded studies from the total numbers of subjects with the event in
each study, with the Bayesian model of Goren et al. (2020). Completed
studies that have been unblinded can be included with their event counts
by group, and the blinded studies can be given less weight, as in the
meta-analysis of blinded and unblinded studies of Lin et al. (2020).

## Usage

``` r
multibin_post(
  y,
  n,
  k = 1,
  prior_c,
  lrr_prior = c(0, 5),
  rr0 = 1,
  cutoff = 0.95,
  level = 0.95,
  details = TRUE,
  control = list(),
  unblinded = NULL,
  prior_c_unblinded = c(1, 1),
  weight = 1
)
```

## Arguments

- y:

  Numbers of subjects with the event, one per blinded study.

- n:

  Numbers of enrolled subjects, one per blinded study. `y`, `n` and
  `prior_c` can be omitted when `unblinded` is given.

- k:

  Randomization ratios of study drug to control of the blinded studies,
  one per study or one for all.

- prior_c:

  Shape parameters of the Beta prior of the control probabilities of the
  blinded studies: `c(a, b)` for all studies, or a matrix with one row
  `c(a_s, b_s)` per study.

- lrr_prior:

  Mean and standard deviation `c(m, v)` of the normal prior of \\\log
  \delta\\; the default is that of Goren et al. (2020).

- rr0:

  Critical value of the rate ratio.

- cutoff:

  Posterior probability threshold for a signal.

- level:

  Probability of the equal-tailed credible interval.

- details:

  Logical; if `FALSE`, the quantiles (which are then `NA`) and the
  distribution function `post_cdf` are not computed.

- control:

  List of settings of the numerical integration: `n_coarse` (default
  41), `n_v` (Chebyshev points, default 49), `n_theta` (Gauss-Legendre
  nodes per panel of the integral over each control probability, default
  12), `check` (default `TRUE`), `eps` (posterior mass that may be left
  outside the region of the integration, default 1e-8) and `max_iter`
  (default 12).

- unblinded:

  Data frame with one row per unblinded study and the columns `y_c` and
  `n_c` (numbers of subjects with the event and of subjects in the
  control group), `y_d` and `n_d` (the same for study drug), or `NULL`
  for none. Other columns are not used.

- prior_c_unblinded:

  Shape parameters of the Beta prior of the control probabilities of the
  unblinded studies, in the form of `prior_c`.

- weight:

  Weight of the blinded studies, a number between 0 and 1.

## Value

An object of class `blindssd_post` with model `"MULTIBIN"`, `prob`,
`signal`, `rr` (posterior median and credible interval of \\\delta\\;
the mean is `NA`), `estimates` (posterior mean of \\\log \delta\\),
`post_cdf` (the posterior distribution function of \\\delta\\ on a grid,
used by
[`plot.blindssd_post`](https://gosukehommaex.github.io/blindssd/reference/plot.blindssd_post.md);
`NULL` with `details = FALSE`), labels and settings, `data` (with
`unblinded` and `weight`), `prior` and `integration`.

## Details

Study \\s\\ has \\N_s\\ enrolled subjects, \\Y_s\\ subjects with the
event, and the probability \\r_s = k_s / (k_s + 1)\\ of study drug. The
model is \$\$Y_s \sim \mathrm{Binomial}(N_s, \theta_s (1 - r_s + r_s
\delta)), \quad \theta_s \sim \mathrm{Beta}(a_s, b_s), \quad \log \delta
\sim N(m, v^2),\$\$ restricted to \\\theta_s \le 1 / \delta\\, so that
the study drug probability \\\delta \theta_s\\ is at most 1. The control
probabilities \\\theta_s\\ may differ between studies, and \\\delta\\ is
common. Given \\\delta\\, each \\\theta_s\\ is integrated out by
composite Gauss-Legendre quadrature on \\\mathrm{logit}(\theta_s)\\ over
the region where the integrand is not negligible, so the posterior of
\\\delta\\ is one-dimensional. A coarse grid locates the posterior mass
in \\z = (\log \delta - m) / v\\, and the posterior is integrated at
Chebyshev points of \\z\\ or of the prior distribution function
\\\Phi(z)\\, whichever represents the density more accurately
(`integration$coordinate`); \\z\\ is used when the data conflict with an
informative prior of \\\log \delta\\. Goren et al. (2020) sample the
same posterior by Hamiltonian Monte Carlo.

The restriction \\\theta_s \le 1 / \delta\\ applies only for \\\delta \>
1\\. When all or most subjects of a group had the event, the posterior
density therefore has a kink at \\\delta = 1\\, and it is represented by
one Chebyshev series on each side of this point. The difference of
`prob` between two numbers of Chebyshev points is reported as the
integration error estimate. The estimate refers to `prob`; the quantiles
and the posterior mean of \\\log \delta\\ can be less accurate, mainly
when all subjects of a group had the event. It does not include the
posterior mass outside the region of the integration, which is of the
order of `control$eps`.

A signal is declared when \\P(\delta \> rr_0 \mid \mathrm{data}) \> \\
`cutoff`. With a single study, the likelihood is that of
[`binbeta_post`](https://gosukehommaex.github.io/blindssd/reference/binbeta_post.md)
with \\\theta_d = \delta \theta_c\\.

The posterior mean of \\\delta\\ is not reported, because with the vague
prior recommended by Goren et al. (2020) (\\v = 5\\) it depends on the
far right tail of the prior; the posterior median and the credible
interval are reported instead, and `estimates` holds the posterior mean
of \\\log \delta\\. Lin et al. (2020) report posterior means of
\\\delta\\, which are larger than the median when the posterior
distribution is skewed to the right.

## Blinded and unblinded studies

A completed study \\u\\ that has been unblinded has the numbers of
subjects with the event \\Y\_{cu}\\ among \\N\_{cu}\\ subjects with
control and \\Y\_{du}\\ among \\N\_{du}\\ subjects with study drug. In
the model of Lin et al. (2020), \$\$Y\_{cu} \sim
\mathrm{Binomial}(N\_{cu}, \theta_u), \quad Y\_{du} \sim
\mathrm{Binomial}(N\_{du}, \theta_u \delta), \quad \theta_u \sim
\mathrm{Beta}(a_u, b_u),\$\$ restricted to \\\theta_u \le 1 / \delta\\,
and \\\delta\\ is common to the blinded and the unblinded studies. The
posterior is \$\$p(\delta \mid \mathrm{data}) \propto p(\delta)
\Big\\\prod_s L_s(\delta)\Big\\^{\omega} \prod_u L_u(\delta),\$\$ where
\\L_s\\ and \\L_u\\ are the likelihoods of \\\delta\\ of the blinded and
the unblinded studies after integration over their control
probabilities, and \\\omega\\ is `weight`: 1 uses the blinded studies
fully and 0 leaves them out. Without unblinded studies and with
`weight = 1`, this is the model of Goren et al. (2020).

Lin et al. (2020) define the weight in two ways: in the formula, it is
the power of the product of the likelihood and the prior density of the
control probabilities, and in the text, the power of the likelihood
alone (the usual power prior). Neither definition reproduces the
published results. The power of the integrated likelihood is used here
because it reproduces them and because it tends to the result without
the blinded studies when the weight tends to 0. The power of the
likelihood together with the prior \\\mathrm{Beta}(\omega a_s, \omega
b_s)\\ reproduces the published results as well; see
[`vignette("binbeta")`](https://gosukehommaex.github.io/blindssd/articles/binbeta.md).

The default prior Beta(1, 1) of the control probabilities of the
unblinded studies is that of Lin et al. (2020). It acts like one
additional control subject with the event and one without in each study,
so for rare events it moves \\\delta\\ to smaller values. With few
events in the control groups, compare the result with that of another
prior, for example `prior_c_unblinded = c(0.5, 0.5)`.

With the default `weight = 1`, the blinded and the unblinded studies
count equally. Lin et al. (2020) advise against treating them with equal
credibility, because the informative priors of the blinded studies can
be misspecified, but they give no rule for the choice of the weight.

Only studies that have been unblinded according to their protocols
belong in `unblinded`. Fix the weight before looking at the data, and
show the results for several weights, including 0 and 1.

## References

Goren, E., Lin, L.-A., Blaustein, R. O. and Ball, G. (2020). Bayesian
meta-analysis of safety outcomes using blinded clinical trial data.
*Therapeutic Innovation & Regulatory Science*, 54, 1557–1565.
[doi:10.1007/s43441-020-00183-7](https://doi.org/10.1007/s43441-020-00183-7)

Lin, L.-A., Yuan, S. S., Li, L. and Ball, G. (2020). Meta-analysis of
blinded and unblinded studies for ongoing aggregate safety monitoring
and evaluation. *Contemporary Clinical Trials*, 95, 106068.
[doi:10.1016/j.cct.2020.106068](https://doi.org/10.1016/j.cct.2020.106068)

## Examples

``` r
# four studies with randomization 1:1 and a control prior with mean 0.02
multibin_post(y = c(6, 10, 25, 47), n = c(200, 400, 800, 1600), k = 1,
              prior_c = c(2, 98))
#> Model: MULTIBIN 
#> Tested quantity: rate ratio delta common to the studies
#> P(delta > 1 | data) = 0.7692
#> Signal (posterior probability > 0.95): no
#> Integration error estimate of this probability: 1e-11
#> Posterior of delta: median 1.675, 95% interval (0.1729, 5.239)

# three unblinded and four blinded studies of Lin et al. (2020), with the
# weight 0.5 of the blinded studies; the article states the control prior
# Beta(8, 492), but its figures agree with Beta(7, 493), see
# vignette("binbeta")
unblinded <- data.frame(y_c = c(0, 1, 4), n_c = c(118, 102, 80),
                        y_d = c(8, 3, 16), n_d = c(236, 203, 164))
multibin_post(y = c(5, 6, 2, 7), n = c(307, 582, 68, 307),
              k = c(1, 1, 1, 2), prior_c = c(7, 493),
              unblinded = unblinded, weight = 0.5)
#> Model: MULTIBIN 
#> Tested quantity: rate ratio delta common to the studies
#> Studies: 3 unblinded, 4 blinded with weight 0.5
#> P(delta > 1 | data) = 0.9292
#> Signal (posterior probability > 0.95): no
#> Integration error estimate of this probability: 5.1e-11
#> Posterior of delta: median 1.613, 95% interval (0.8541, 3.112)
```
