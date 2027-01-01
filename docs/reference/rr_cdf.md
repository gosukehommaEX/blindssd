# Distribution function of the ratio of the study drug and control parameters

Computes \\P(R \le r)\\ for the ratio \\R = p_d / p_c\\ of independent
study drug and control event probabilities with Beta distributions
(binomial likelihood) or event rates with Gamma distributions (Poisson
likelihood). With the prior distributions, this is the prior
distribution function of the event rate ratio of Gould (2016, Figure 1).

## Usage

``` r
rr_cdf(
  r,
  prior_d,
  prior_c,
  likelihood = c("binomial", "poisson"),
  lower.tail = TRUE
)
```

## Arguments

- r:

  Values of the ratio (non-negative).

- prior_d:

  Parameters of the distribution of the study drug parameter:
  `c(shape1, shape2)` of a Beta distribution or `c(shape, rate)` of a
  Gamma distribution.

- prior_c:

  Parameters of the distribution of the control parameter, of the same
  family.

- likelihood:

  `"binomial"` (Beta distributions of event probabilities) or
  `"poisson"` (Gamma distributions of event rates).

- lower.tail:

  Logical; if `FALSE`, \\P(R \> r)\\ is returned.

## Value

Numeric vector of probabilities, one for each element of `r`.

## Details

For Gamma distributions with shapes \\a_d\\, \\a_c\\ and rates \\b_d\\,
\\b_c\\, \\U = b_d p_d / (b_d p_d + b_c p_c)\\ has the Beta(\\a_d\\,
\\a_c\\) distribution, so \\P(R \le r) = P(U \le b_d r / (b_d r +
b_c))\\ (Gould, 2016, Section 3.3). For Beta distributions, the
probability is an expectation over the more concentrated of the two
parameters (the one whose logarithm has the smaller variance): over the
control parameter, \$\$P(R \le r) = E\\F_d(\min(r p_c, 1))\\,\$\$ or
over the study drug parameter, \$\$P(R \le r) = E\\1 - F_c(p_d /
r)\\,\$\$ where \\F_d\\ and \\F_c\\ are the distribution functions of
\\p_d\\ and \\p_c\\. The inner distribution function then varies
smoothly. The expectation is an integral over the normal quantile \\z\\
of the outer parameter, from -8 to the point at which the inner
probability reaches 0 or 1 (\\r p_c = 1\\ or \\p_d = r\\), computed by
[`integrate`](https://rdrr.io/r/stats/integrate.html) with relative
tolerance `1e-10`; the probability beyond that point is added exactly,
and the probability beyond \\\|z\| = 8\\ (below `2e-15`) is left out.
When both shape parameters of a distribution are far below 1,
`integrate` may not reach the tolerance; its result is then used if its
error estimate is below `1e-6`, and an error is raised otherwise. Gould
(2016, Appendix 1) gives a series for this probability instead.

The prior of the study drug comes before that of the control, unlike in
the other functions of the package, which have `prior_c` first. Use the
names of the arguments when both are given.

## References

Gould, A. L. (2016). Control charts for monitoring accumulating adverse
event count frequencies from single and multiple blinded trials.
*Statistics in Medicine*, 35(30), 5561–5578.
[doi:10.1002/sim.7073](https://doi.org/10.1002/sim.7073)

## See also

[`rr_prior`](https://gosukehommaex.github.io/blindssd/reference/rr_prior.md),
[`count_chart`](https://gosukehommaex.github.io/blindssd/reference/count_chart.md)

## Examples

``` r
# Gould (2016), Event 1: control prior Beta(52, 348) and the study drug
# priors of approaches 1 and 2 of Section 4.1
r <- c(1, 2, 4)
rr_cdf(r, prior_d = c(52, 348), prior_c = c(52, 348))
#> [1] 0.5000000 0.9999027 1.0000000
rr_cdf(r, prior_d = c(13, 87), prior_c = c(52, 348))
#> [1] 0.5197114 0.9958873 1.0000000
# the prior of the event rate ratio of approach 3 for the Poisson model
rr_cdf(r, prior_d = c(3.03, 10.5), prior_c = c(59.2, 455.4),
       likelihood = "poisson")
#> [1] 0.1549549 0.5024947 0.8962852
```
