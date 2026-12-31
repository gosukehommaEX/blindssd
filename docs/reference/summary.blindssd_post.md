# Summarize a posterior for safety signal detection as a data frame

Summarize a posterior for safety signal detection as a data frame

## Usage

``` r
# S3 method for class 'blindssd_post'
summary(object, ...)
```

## Arguments

- object:

  An object of class `blindssd_post`.

- ...:

  Not used.

## Value

A data frame with one row and the columns

- `model`:

  Name of the model.

- `quantity`, `crit`, `prob`:

  The tested quantity, its critical value, and the posterior probability
  that the quantity exceeds the critical value.

- `cutoff`, `signal`:

  The threshold of `prob`, and whether `prob` exceeds it.

- `rr_mean`, `rr_median`, `rr_lower`, `rr_upper`:

  Posterior mean, median and limits of the credible interval of the
  ratio of study drug to control (placebo). Two models have another
  quantity here: the difference or the odds ratio for
  [`canary_post`](https://gosukehommaex.github.io/blindssd/reference/canary_post.md)
  with these metrics, and the pooled proportion or rate for
  [`bppt_post`](https://gosukehommaex.github.io/blindssd/reference/bppt_post.md).
  When a critical value of the study drug parameter is given (`rate0` of
  [`exptime_post`](https://gosukehommaex.github.io/blindssd/reference/exptime_post.md)
  and
  [`mapbern_post`](https://gosukehommaex.github.io/blindssd/reference/mapbern_post.md),
  `p0` of
  [`binbeta_post`](https://gosukehommaex.github.io/blindssd/reference/binbeta_post.md)),
  `quantity`, `crit` and `prob` refer to that parameter, and these four
  columns still refer to the ratio.

- `ip_placebo`, `ip_drug`, `ip_difference`:

  Posterior means of the cumulative incidences at `t_star` and of their
  difference; `NA` when `t_star` was not given.

- `error`:

  Estimate of the integration error of `prob`; `NA` when it was not
  computed, which is always the case for
  [`bdribs_post`](https://gosukehommaex.github.io/blindssd/reference/bdribs_post.md)
  (adaptive quadrature with a relative tolerance of `1e-10`).

## See also

[`bdribs_post`](https://gosukehommaex.github.io/blindssd/reference/bdribs_post.md),
[`binbeta_post`](https://gosukehommaex.github.io/blindssd/reference/binbeta_post.md),
[`multibin_post`](https://gosukehommaex.github.io/blindssd/reference/multibin_post.md),
[`canary_post`](https://gosukehommaex.github.io/blindssd/reference/canary_post.md),
[`expbern_post`](https://gosukehommaex.github.io/blindssd/reference/expbern_post.md),
[`llbern_post`](https://gosukehommaex.github.io/blindssd/reference/llbern_post.md),
[`exptime_post`](https://gosukehommaex.github.io/blindssd/reference/exptime_post.md),
[`mapbern_post`](https://gosukehommaex.github.io/blindssd/reference/mapbern_post.md),
[`bppt_post`](https://gosukehommaex.github.io/blindssd/reference/bppt_post.md)

## Examples

``` r
fit <- bdribs_post(y = 5, exposure = 500, k = 2, lambda_hp = 18 / 4000,
                   pt_hp = 4000, t_star = 1)
summary(fit)
#>    model quantity crit     prob cutoff signal  rr_mean rr_median  rr_lower
#> 1 BDRIBS        r    1 0.819888   0.95  FALSE 2.450603  2.123375 0.1950283
#>   rr_upper  ip_placebo    ip_drug ip_difference error
#> 1 6.588037 0.004655827 0.01058191   0.005926085    NA
```
