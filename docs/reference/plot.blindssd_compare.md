# Plot a comparison of the operating characteristics of the models

Draws with ggplot2 the proportion of simulated trials with a signal
against the scenarios of
[`compare_oc`](https://gosukehommaex.github.io/blindssd/reference/compare_oc.md),
with one line and points for each model: at any analysis, or at one
analysis.

## Usage

``` r
# S3 method for class 'blindssd_compare'
plot(
  x,
  which = "any",
  at = NULL,
  title = NULL,
  xlab = NULL,
  ylab = NULL,
  base_size = 11,
  legend_position = "bottom",
  colors = NULL,
  linetypes = NULL,
  linewidth = 0.6,
  point_size = 2,
  shapes = NULL,
  ...
)
```

## Arguments

- x:

  An object of class `blindssd_compare`.

- which:

  `"any"` for a signal at any analysis, or the number of an analysis.

- at:

  Optional numeric values of the scenarios for the horizontal axis (for
  example the true rate ratios); by default the scenarios are equally
  spaced and labeled with their names.

- title:

  Title of the plot, or `NULL` for none.

- xlab, ylab:

  Axis labels, or `NULL` for the defaults.

- base_size:

  Base font size in points of
  [`theme_bw`](https://ggplot2.tidyverse.org/reference/ggtheme.html).

- legend_position:

  Position of the legend: `"bottom"`, `"top"`, `"left"`, `"right"` or
  `"none"`.

- colors:

  Colors of the models, or `NULL` for the Okabe-Ito palette.

- linetypes:

  Line types of the models, or `NULL` for solid, dashed, dotted, ...
  lines.

- linewidth:

  Width of the lines in millimeters.

- point_size:

  Size of the points.

- shapes:

  Shapes of the points of the models, or `NULL` for filled circles,
  triangles, squares, ...

- ...:

  Not used.

## Value

A ggplot object, which is drawn when printed and can be changed with
ggplot2 functions.

## See also

[`compare_oc`](https://gosukehommaex.github.io/blindssd/reference/compare_oc.md),
[`print.blindssd_compare`](https://gosukehommaex.github.io/blindssd/reference/print.blindssd_compare.md)

## Examples

``` r
design <- list(n = 100, k = 1, accrual = 0, follow_up = 52,
               dist = "exponential", par_p = -log(0.9) / 52,
               par_d = -log(0.9) / 52)
rr <- c(1, 1.5, 2)
scenarios <- lapply(rr, function(r) list(par_d = -r * log(0.9) / 52))
cmp <- compare_oc(20, design, scenarios, models = c("BDRIBS1", "BDRIBS2"),
                  priors = list(bdribs = list(lambda_hp = -log(0.9) / 52,
                                              pt_hp = 2000)),
                  seed = 1)
plot(cmp, at = rr, xlab = "True hazard ratio")

```
