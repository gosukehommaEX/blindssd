# Plot the posterior distribution of the tested quantity

Draws the posterior density (`type = "density"`) or the posterior
distribution function (`type = "cdf"`) of the quantity that is compared
with the critical value `rr0`: the rate ratio, the ratio of the
cumulative incidences, the study drug rate or probability, the metric of
[`canary_post`](https://gosukehommaex.github.io/bssd/reference/canary_post.md)
or the pooled proportion or rate of
[`bppt_post`](https://gosukehommaex.github.io/bssd/reference/bppt_post.md).
The critical value is drawn as a solid vertical line, the posterior
probability above it as the shaded area under the density, and the
equal-tailed credible interval as dashed vertical lines.

## Usage

``` r
# S3 method for class 'bssd_post'
plot(x, type = c("density", "cdf"), ...)
```

## Arguments

- x:

  An object of class `bssd_post`, computed with `details = TRUE`.

- type:

  `"density"` or `"cdf"`.

- ...:

  Further graphical arguments of
  [`plot`](https://rdrr.io/r/graphics/plot.default.html), which replace
  the defaults (for example `xlab`, `xlim`, `main` or `log = "x"`).

## Value

`x`, invisibly.

## Details

The distribution function is taken from the element `post_cdf` of `x`,
which the posterior functions compute with `details = TRUE` at about 100
points (41 points for
[`llbern_post`](https://gosukehommaex.github.io/bssd/reference/llbern_post.md),
whose distribution function takes longer to evaluate) on the credible
interval widened by half its width on each side. The curves are drawn
from a monotone interpolating spline of these values
([`splinefun`](https://rdrr.io/r/stats/splinefun.html) with method
`"monoH.FC"`), and the density is its derivative.

## See also

[`bdribs_post`](https://gosukehommaex.github.io/bssd/reference/bdribs_post.md),
[`binbeta_post`](https://gosukehommaex.github.io/bssd/reference/binbeta_post.md),
[`multibin_post`](https://gosukehommaex.github.io/bssd/reference/multibin_post.md),
[`canary_post`](https://gosukehommaex.github.io/bssd/reference/canary_post.md),
[`expbern_post`](https://gosukehommaex.github.io/bssd/reference/expbern_post.md),
[`llbern_post`](https://gosukehommaex.github.io/bssd/reference/llbern_post.md),
[`exptime_post`](https://gosukehommaex.github.io/bssd/reference/exptime_post.md),
[`mapbern_post`](https://gosukehommaex.github.io/bssd/reference/mapbern_post.md),
[`bppt_post`](https://gosukehommaex.github.io/bssd/reference/bppt_post.md),
[`print.bssd_post`](https://gosukehommaex.github.io/bssd/reference/print.bssd_post.md)

## Examples

``` r
fit <- bdribs_post(y = 5, exposure = 500, k = 2, lambda_hp = 18 / 4000,
                   pt_hp = 4000)
plot(fit)

plot(fit, type = "cdf")

```
