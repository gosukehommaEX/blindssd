# Smallest pooled count with a BPPT signal

For each number of subjects (or total exposure), finds the smallest
pooled event count for which the posterior probability of
[`bppt_post`](https://gosukehommaex.github.io/blindssd/reference/bppt_post.md)
exceeds `cutoff`: the stopping boundaries for harm of Ball (2011) and
the Bayesian safety boundary of Ye et al. (2020).

## Usage

``` r
bppt_boundary(n = NULL, exposure = NULL, prior, crit, cutoff = 0.95)
```

## Arguments

- n:

  Numbers of subjects (binomial likelihood). Give either `n` or
  `exposure`.

- exposure:

  Total exposures (Poisson likelihood).

- prior, crit, cutoff:

  Prior parameters, critical value and posterior probability threshold,
  as in
  [`bppt_post`](https://gosukehommaex.github.io/blindssd/reference/bppt_post.md).

## Value

A data frame of class `blindssd_boundary` (with `print` and `plot`
methods) with columns `n` (or `exposure`), `y_crit` (the smallest count
with a signal, `NA` if there is none), `prob` (the posterior probability
at `y_crit`, or at `y = n` if `y_crit` is `NA`) and `prob_below` (at
`y_crit - 1`, `NA` if `y_crit` is 0 or `NA`), as
[`signal_count`](https://gosukehommaex.github.io/blindssd/reference/signal_count.md).

## Details

The posterior distribution of the pooled proportion (or rate) increases
stochastically with the count, so the posterior probability increases
with the count, and the smallest count with a signal is found by
bisection. For the binomial likelihood, the counts 0 to `n` are
searched, and `y_crit` is `NA` if even `n` subjects with the event give
no signal; for the Poisson likelihood a signal is always reached. The
boundary can be passed to
[`bppt_oc`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md).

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

[`bppt_post`](https://gosukehommaex.github.io/blindssd/reference/bppt_post.md),
[`bppt_oc`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md)

## Examples

``` r
# Ball (2011), Table 1: prior Beta(2, 18) (mean 0.10 from 20 subjects),
# signal if P(theta > 0.10) > 0.8, checked for every pair of subjects
b <- bppt_boundary(n = seq(20, 198, by = 2), prior = c(2, 18),
                   crit = 0.10, cutoff = 0.8)
head(b)
#> Smallest event count with a signal (BPPT)
#>    n y_crit      prob prob_below
#> 1 20      4 0.8097408  0.6496064
#> 2 22      5 0.8898080  0.7772564
#> 3 24      5 0.8667349  0.7431259
#> 4 26      5 0.8414926  0.7077246
#> 5 28      5 0.8142708  0.6714311
#> 6 30      6 0.8881394  0.7852948
```
