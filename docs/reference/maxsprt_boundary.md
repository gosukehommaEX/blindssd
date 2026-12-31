# Smallest pooled count with a signal of the maximized sequential probability ratio test

For each planned analysis, finds the smallest pooled event count for
which the log likelihood ratio of the maximized sequential probability
ratio test (MaxSPRT) of Kulldorff et al. (2011) reaches its critical
value. The critical value is computed so that the probability of a
signal at any of the analyses is at most `alpha` under the background
proportion (or rate). The method is frequentist; it is included for
comparison with the Bayesian methods of the package.

## Usage

``` r
maxsprt_boundary(
  n = NULL,
  exposure = NULL,
  rate0,
  alpha = 0.05,
  min_events = 1,
  llr_crit = NULL
)
```

## Arguments

- n:

  Numbers of subjects of all planned analyses, in increasing order
  (binomial likelihood). Give either `n` or `exposure`.

- exposure:

  Total exposures of all planned analyses, in increasing order (Poisson
  likelihood).

- rate0:

  Pooled event probability (binomial) or rate (Poisson) of the null
  hypothesis.

- alpha:

  Largest probability of a signal at any analysis under `rate0`. Not
  used if `llr_crit` is given.

- min_events:

  Smallest count that can give a signal.

- llr_crit:

  Critical value of the log likelihood ratio; computed by default. A
  given value (for example, that of the plan when the analyses take
  place at other times) does not limit the probability of a signal under
  `rate0` to `alpha`; check the attribute `prob_null` of the result.

## Value

A data frame of class `blindssd_boundary` (with `print` and `plot`
methods) with columns `n` (or `exposure`), `y_crit` (the smallest count
with a signal, `NA` if even `n` subjects with the event give none),
`llr` (the log likelihood ratio at `y_crit`, or at `y = n` if `y_crit`
is `NA`) and `llr_below` (at `y_crit - 1`, `NA` if `y_crit` is `NA`).
The critical value is the attribute `llr_crit`, and the probability of a
signal at any analysis under `rate0` the attribute `prob_null`.

## Details

The null hypothesis is that the pooled proportion (or rate) is `rate0`,
and the alternative hypothesis that it is greater; unlike
[`sprt_boundary`](https://gosukehommaex.github.io/blindssd/reference/sprt_boundary.md),
no value of the alternative has to be chosen. The log likelihood ratio
of a count \\y\\ at the maximum likelihood estimate is \$\$y
\log\frac{y}{n p_0} + (n - y) \log\frac{n - y}{n (1 - p_0)}\$\$ for
\\n\\ subjects (binomial likelihood) and \$\$\mu - y + y \log(y /
\mu)\$\$ for an exposure \\E\\ with the expected count \\\mu = E
\lambda_0\\ (Poisson likelihood), and 0 if the count does not exceed its
expected value. A signal is given if the count is at least `min_events`
and the log likelihood ratio is at least the critical value.

The critical value is the smallest log likelihood ratio that a count can
attain at the planned analyses for which the probability of a signal
under `rate0` is at most `alpha`. The candidates are searched by
bisection, with the exact probability of
[`bppt_oc`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md).
As counts are discrete, the probability is usually less than `alpha`.
Every value between the next smaller candidate (not included) and the
critical value gives the same boundary, and other software may return
another value of this interval. The critical value depends on the number
and the times of the analyses, so `n` or `exposure` must hold all
planned analyses.

`rate0` is the background proportion or rate that the pooled data have
if the study drug has no effect. It is taken as known: if the true
background is higher, the probability of a false signal exceeds `alpha`.

## References

Kulldorff, M., Davis, R. L., Kolczak, M., Lewis, E., Lieu, T. and Platt,
R. (2011). A maximized sequential probability ratio test for drug and
vaccine safety surveillance. *Sequential Analysis*, 30(1), 58–78.
[doi:10.1080/07474946.2011.539924](https://doi.org/10.1080/07474946.2011.539924)

Kulldorff, M. and Silva, I. R. (2017). Continuous post-market sequential
safety surveillance with minimum events to signal. *REVSTAT Statistical
Journal*, 15(3), 373–394.

## See also

[`sprt_boundary`](https://gosukehommaex.github.io/blindssd/reference/sprt_boundary.md),
[`bppt_boundary`](https://gosukehommaex.github.io/blindssd/reference/bppt_boundary.md),
[`bppt_oc`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md)

## Examples

``` r
# background probability 0.05, 10 analyses of up to 400 subjects
b <- maxsprt_boundary(n = seq(40, 400, by = 40), rate0 = 0.05)
b
#> Smallest event count with a signal (MaxSPRT)
#> Critical value of the log likelihood ratio: 2.519
#> Probability of a signal at any planned analysis under rate0: 0.048
#>      n y_crit      llr llr_below
#> 1   40      6 2.810002  1.703120
#> 2   80     10 3.406240  2.466576
#> 3  120     13 3.270920  2.478506
#> 4  160     15 2.592847  1.954632
#> 5  200     18 2.750996  2.151241
#> 6  240     21 2.931948  2.358534
#> 7  280     23 2.572051  2.065198
#> 8  320     26 2.789511  2.291736
#> 9  360     28 2.518962  2.067032
#> 10 400     31 2.746672  2.296702
bppt_oc(b, rate_c = 0.05, rate_d = c(0.05, 0.10, 0.15))
#> Operating characteristics of monitoring the pooled count (10 analyses)
#>  rate_c rate_d rate_pooled    prob expected q0.25 q0.5 q0.75
#>    0.05   0.05       0.050 0.04798    388.8   400  400   400
#>    0.05   0.10       0.075 0.57137    289.8   160  360   400
#>    0.05   0.15       0.100 0.96781    157.0    80  160   200
```
