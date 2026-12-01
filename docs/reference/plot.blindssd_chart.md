# Plot a control chart of the total event count

Draws with ggplot2 the quantiles of the total event count from
[`count_chart`](https://gosukehommaex.github.io/blindssd/reference/count_chart.md),
divided by the number of subjects (or the exposure), against the number
of subjects, as step functions: the control charts of Gould (2016,
Figure 2). An observed overall event rate above the line of the upper
quantile suggests more events than the priors anticipate.

## Usage

``` r
# S3 method for class 'blindssd_chart'
plot(
  x,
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

  An object of class `blindssd_chart`.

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

  Colors of the quantiles, or `NULL` for the Okabe-Ito palette.

- linetypes:

  Line types of the quantiles, or `NULL` for solid, dashed, dotted, ...
  lines.

- linewidth:

  Width of the lines in millimeters.

- ...:

  Not used.

## Value

A ggplot object, which is drawn when printed and can be changed with
ggplot2 functions.

## References

Gould, A. L. (2016). Control charts for monitoring accumulating adverse
event count frequencies from single and multiple blinded trials.
*Statistics in Medicine*, 35(30), 5561–5578.
[doi:10.1002/sim.7073](https://doi.org/10.1002/sim.7073)

## See also

[`count_chart`](https://gosukehommaex.github.io/blindssd/reference/count_chart.md),
[`print.blindssd_chart`](https://gosukehommaex.github.io/blindssd/reference/print.blindssd_chart.md)

## Examples

``` r
plot(count_chart(n = seq(200, 2000, by = 100), prior_c = c(52, 348),
                 prior_d = c(13, 87)))

```
