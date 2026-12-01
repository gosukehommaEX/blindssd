# Plot the posterior distribution of the tested quantity

Draws with ggplot2 the posterior density (`type = "density"`) or the
posterior distribution function (`type = "cdf"`) of the quantity that is
compared with the critical value `rr0`: the rate ratio, the ratio of the
cumulative incidences, the study drug rate or probability, the metric of
[`canary_post`](https://gosukehommaex.github.io/blindssd/reference/canary_post.md)
or the pooled proportion or rate of
[`bppt_post`](https://gosukehommaex.github.io/blindssd/reference/bppt_post.md).
The critical value is drawn as a solid vertical line and the
equal-tailed credible interval as dashed vertical lines. The posterior
probability above the critical value is the shaded area under the
density, or the thick segment between the distribution function and 1 at
the critical value. The axis and the legend write the tested quantity as
a mathematical expression (for example \\\theta_d\\ for `theta_d` or
\\RR(t^\*)\\ for `RR(t_star)`).

## Usage

``` r
# S3 method for class 'blindssd_post'
plot(
  x,
  type = c("density", "cdf"),
  fill = TRUE,
  title = NULL,
  xlab = NULL,
  ylab = NULL,
  base_size = 11,
  legend_position = "bottom",
  colors = NULL,
  linetypes = NULL,
  linewidth = 0.6,
  ...
)
```

## Arguments

- x:

  An object of class `blindssd_post`, computed with `details = TRUE`.

- type:

  `"density"` or `"cdf"`.

- fill:

  Logical; if `TRUE`, the area under the density above the critical
  value is shaded (not used for `type = "cdf"`).

- title:

  Title of the plot, or `NULL` for none.

- xlab, ylab:

  Axis labels, character strings or expressions; `NULL` for the defaults
  (the tested quantity, and the posterior density or distribution
  function).

- base_size:

  Base font size in points of
  [`theme_bw`](https://ggplot2.tidyverse.org/reference/ggtheme.html).

- legend_position:

  Position of the legend: `"bottom"`, `"top"`, `"left"`, `"right"` or
  `"none"`.

- colors:

  Colors of the curve, the critical value, the credible interval and the
  posterior probability above the critical value (in this order), or
  `NULL` for black and the vermillion, blue and sky blue of the
  Okabe-Ito palette.

- linetypes:

  Line types of the curve, the critical value and the credible interval,
  or `NULL` for `"solid"`, `"solid"` and `"dashed"`.

- linewidth:

  Width of the lines in millimeters.

- ...:

  Not used.

## Value

A ggplot object, which is drawn when printed and can be changed with
ggplot2 functions (for example
`plot(fit) + ggplot2::coord_cartesian(xlim = c(0, 3))`).

## Details

The distribution function is taken from the element `post_cdf` of `x`,
which the posterior functions compute with `details = TRUE` at about 100
equally spaced points (41 points for
[`llbern_post`](https://gosukehommaex.github.io/blindssd/reference/llbern_post.md),
whose distribution function takes longer to evaluate) on the credible
interval widened by half its width on each side (not below 0 for a
positive quantity), together with the critical value and the limits of
the interval. The curves are drawn from the monotone interpolating cubic
spline of these values of
[`splinefun`](https://rdrr.io/r/stats/splinefun.html) with method
`"hyman"`, which is smooth where its slopes are not adjusted to keep it
monotone, and the density is its derivative. The equally spaced points
within half their spacing of the critical value or a limit of the
interval are not used, because unevenly spaced points make the
derivative wiggle. This also drops the point 0 next to a lower limit of
the interval near 0 (as when part of the posterior is concentrated near
0, for example with
[`llbern_post`](https://gosukehommaex.github.io/blindssd/reference/llbern_post.md)),
so that the curves start at that limit.

## See also

[`bdribs_post`](https://gosukehommaex.github.io/blindssd/reference/bdribs_post.md),
[`binbeta_post`](https://gosukehommaex.github.io/blindssd/reference/binbeta_post.md),
[`multibin_post`](https://gosukehommaex.github.io/blindssd/reference/multibin_post.md),
[`canary_post`](https://gosukehommaex.github.io/blindssd/reference/canary_post.md),
[`expbern_post`](https://gosukehommaex.github.io/blindssd/reference/expbern_post.md),
[`llbern_post`](https://gosukehommaex.github.io/blindssd/reference/llbern_post.md),
[`exptime_post`](https://gosukehommaex.github.io/blindssd/reference/exptime_post.md),
[`mapbern_post`](https://gosukehommaex.github.io/blindssd/reference/mapbern_post.md),
[`bppt_post`](https://gosukehommaex.github.io/blindssd/reference/bppt_post.md),
[`print.blindssd_post`](https://gosukehommaex.github.io/blindssd/reference/print.blindssd_post.md)

## Examples

``` r
fit <- bdribs_post(y = 5, exposure = 500, k = 2, lambda_hp = 18 / 4000,
                   pt_hp = 4000)
plot(fit)

plot(fit, type = "cdf", title = "BDRIBS", legend_position = "right")

```
