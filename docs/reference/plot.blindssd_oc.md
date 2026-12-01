# Plot the operating characteristics of monitoring a pooled count

Draws with ggplot2, for each scenario of
[`bppt_oc`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md),
the probability of a signal at or before each analysis against the
number of subjects (or the exposure), as a step function.

## Usage

``` r
# S3 method for class 'blindssd_oc'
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

  An object of class `blindssd_oc`.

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

  Colors of the scenarios, or `NULL` for the Okabe-Ito palette.

- linetypes:

  Line types of the scenarios, or `NULL` for solid, dashed, dotted, ...
  lines.

- linewidth:

  Width of the lines in millimeters.

- ...:

  Not used.

## Value

A ggplot object, which is drawn when printed and can be changed with
ggplot2 functions.

## See also

[`bppt_oc`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md),
[`print.blindssd_oc`](https://gosukehommaex.github.io/blindssd/reference/print.blindssd_oc.md)

## Examples

``` r
b <- bppt_boundary(n = seq(20, 198, by = 2), prior = c(2, 18),
                   crit = 0.10, cutoff = 0.8)
plot(bppt_oc(b, rate_c = 0.10, rate_d = c(0.06, 0.10, 0.14, 0.18)))

```
