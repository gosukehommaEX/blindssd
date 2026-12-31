# Control chart of the blinded total event count

Computes quantiles of the marginal (prior predictive) distribution of
the blinded total event count for numbers of subjects or exposures: the
control charts of Gould (2016), whose upper quantile is the boundary
above which an observed count would suggest more events than expected.

## Usage

``` r
count_chart(
  n,
  k = 1,
  prior_c,
  prior_d = prior_c,
  probs = c(0.5, 0.95),
  likelihood = c("binomial", "poisson")
)
```

## Arguments

- n:

  Numbers of subjects (binomial likelihood) or total exposures (Poisson
  likelihood).

- k:

  Randomization ratio of study drug to control (`k:1`).

- prior_c:

  Parameters of the prior of the control parameter: `c(shape1, shape2)`
  of a Beta distribution (binomial likelihood) or `c(shape, rate)` of a
  Gamma distribution (Poisson likelihood).

- prior_d:

  Parameters of the prior of the study drug parameter, of the same
  family.

- probs:

  Probabilities of the quantiles.

- likelihood:

  `"binomial"` or `"poisson"`.

## Value

A data frame of class `blindssd_chart` (with `print` and `plot` methods)
with one row for each element of `n` and the columns `n`, `mean` (the
expected total count) and the quantiles (`q0.5` and `q0.95` for the
default `probs`). Divided by `n`, they give the critical overall event
rates of the charts of Gould (2016).

## Details

For the binomial likelihood, `n` subjects are divided into \\N_d =
\mathrm{round}(k n / (k + 1))\\ on study drug (a fraction of 0.5 is
rounded to the even number, as by
[`round`](https://rdrr.io/r/base/Round.html)) and \\N_c = n - N_d\\ on
control, and the total count is the sum of independent beta-binomial
counts \\X \sim \mathrm{BetaBinomial}(N_d, a_d, b_d)\\ and \\Y \sim
\mathrm{BetaBinomial}(N_c, a_c, b_c)\\ (Gould, 2016, expression 1). For
the Poisson likelihood, `n` is the total exposure, divided into \\E_d =
k n / (k + 1)\\ and \\E_c = n / (k + 1)\\, and the counts are negative
binomial with sizes \\a_d\\, \\a_c\\ and probabilities \\b_d / (b_d +
E_d)\\, \\b_c / (b_c + E_c)\\ (expression 3). The two distributions are
convolved exactly, after removing the tails of each whose probabilities
are below `1e-20` times the largest one. The quantile for probability
\\q\\ is the smallest count \\s\\ with \\P(S \le s) \ge q\\, compared
with a tolerance of `1e-12` for the rounding error of the sum; the code
of Gould (2016, Appendix 2) takes the count whose distribution function
is closest to \\q\\ instead.

The study drug prior is the control prior by default (approach 1 of
Gould, 2016);
[`rr_prior`](https://gosukehommaex.github.io/blindssd/reference/rr_prior.md)
gives the priors of approaches 2 and 3. Counts above the upper quantile
can be turned into a critical count `y_crit` (the quantile plus 1) for
[`count_oc`](https://gosukehommaex.github.io/blindssd/reference/count_oc.md)
and
[`bppt_oc`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md).

## References

Gould, A. L. (2016). Control charts for monitoring accumulating adverse
event count frequencies from single and multiple blinded trials.
*Statistics in Medicine*, 35(30), 5561–5578.
[doi:10.1002/sim.7073](https://doi.org/10.1002/sim.7073)

## See also

[`rr_prior`](https://gosukehommaex.github.io/blindssd/reference/rr_prior.md),
[`count_oc`](https://gosukehommaex.github.io/blindssd/reference/count_oc.md)

## Examples

``` r
# Gould (2016), Event 1: control prior Beta(52, 348) for both arms
count_chart(n = c(200, 1000, 2000), prior_c = c(52, 348))
#> Control chart of the total event count (binomial likelihood)
#>      n mean q0.5 q0.95
#> 1  200   26   26    35
#> 2 1000  130  130   157
#> 3 2000  260  259   307
# approach 2: the same mean and twice the interquartile range
count_chart(n = c(200, 1000, 2000), prior_c = c(52, 348),
            prior_d = c(13, 87))
#> Control chart of the total event count (binomial likelihood)
#>      n mean q0.5 q0.95
#> 1  200   26   26    36
#> 2 1000  130  129   167
#> 3 2000  260  258   330
```
