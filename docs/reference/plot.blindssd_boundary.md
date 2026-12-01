# Plot a boundary of event counts

Draws with ggplot2 the smallest event count with a signal (or that count
divided by the number of subjects or the exposure) against the number of
subjects or the exposure, as a step function with a point at each
analysis: a count on or above the line gives a signal.

## Usage

``` r
# S3 method for class 'blindssd_boundary'
plot(
  x,
  scale = c("count", "proportion"),
  title = NULL,
  xlab = NULL,
  ylab = NULL,
  base_size = 11,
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

  An object of class `blindssd_boundary` from
  [`bppt_boundary`](https://gosukehommaex.github.io/blindssd/reference/bppt_boundary.md)
  or
  [`signal_count`](https://gosukehommaex.github.io/blindssd/reference/signal_count.md).

- scale:

  `"count"` or `"proportion"` (the count divided by the number of
  subjects or the exposure).

- title:

  Title of the plot, or `NULL` for none.

- xlab, ylab:

  Axis labels, or `NULL` for the defaults.

- base_size:

  Base font size in points of
  [`theme_bw`](https://ggplot2.tidyverse.org/reference/ggtheme.html).

- colors:

  Color of the line and the points, or `NULL` for black.

- linetypes:

  Line type, or `NULL` for `"solid"`.

- linewidth:

  Width of the line in millimeters.

- point_size:

  Size of the points.

- shapes:

  Shape of the points, or `NULL` for a filled circle (16).

- ...:

  Not used.

## Value

A ggplot object, which is drawn when printed and can be changed with
ggplot2 functions.

## See also

[`bppt_boundary`](https://gosukehommaex.github.io/blindssd/reference/bppt_boundary.md),
[`signal_count`](https://gosukehommaex.github.io/blindssd/reference/signal_count.md)

## Examples

``` r
b <- bppt_boundary(n = seq(20, 198, by = 2), prior = c(2, 18),
                   crit = 0.10, cutoff = 0.8)
plot(b)

plot(b, scale = "proportion", point_size = 1)

```
