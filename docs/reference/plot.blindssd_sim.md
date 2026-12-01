# Plot the operating characteristics of the models by simulation

Draws with ggplot2 the proportion of the simulated trials of
[`sim_oc`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md)
with a signal at each analysis against the mean analysis time, with one
line and points for each model and, with `ci = TRUE`, error bars of plus
and minus 1.96 Monte Carlo standard errors (cut at 0 and 1). The models
are moved slightly apart horizontally so that their error bars do not
overlap.

## Usage

``` r
# S3 method for class 'blindssd_sim'
plot(
  x,
  ci = TRUE,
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

  An object of class `blindssd_sim`.

- ci:

  Logical; if `TRUE`, the error bars are drawn.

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

[`sim_oc`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md),
[`print.blindssd_sim`](https://gosukehommaex.github.io/blindssd/reference/print.blindssd_sim.md)

## Examples

``` r
design <- list(n = 100, k = 1, accrual = 0, follow_up = 52,
               analysis_time = c(26, 52), dist = "exponential",
               par_p = -log(0.9) / 52, par_d = -log(0.75) / 52)
oc <- sim_oc(n_sim = 20, design = design, models = c("BDRIBS1", "BDRIBS2"),
             priors = list(bdribs = list(lambda_hp = -log(0.9) / 52,
                                         pt_hp = 2000)),
             seed = 1)
plot(oc)

```
