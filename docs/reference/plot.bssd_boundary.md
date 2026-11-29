# Plot a boundary of event counts

Draws the smallest event count with a signal (or that count divided by
the number of subjects or the exposure) against the number of subjects
or the exposure, as a step function: a count on or above the line gives
a signal.

## Usage

``` r
# S3 method for class 'bssd_boundary'
plot(x, scale = c("count", "proportion"), ...)
```

## Arguments

- x:

  An object of class `bssd_boundary` from
  [`bppt_boundary`](https://gosukehommaex.github.io/bssd/reference/bppt_boundary.md)
  or
  [`signal_count`](https://gosukehommaex.github.io/bssd/reference/signal_count.md).

- scale:

  `"count"` or `"proportion"` (the count divided by the number of
  subjects or the exposure).

- ...:

  Further graphical arguments of
  [`plot`](https://rdrr.io/r/graphics/plot.default.html), which replace
  the defaults (for example `xlab`, `ylim` or `col`).

## Value

`x`, invisibly.

## See also

[`bppt_boundary`](https://gosukehommaex.github.io/bssd/reference/bppt_boundary.md),
[`signal_count`](https://gosukehommaex.github.io/bssd/reference/signal_count.md)

## Examples

``` r
b <- bppt_boundary(n = seq(20, 198, by = 2), prior = c(2, 18),
                   crit = 0.10, cutoff = 0.8)
plot(b)

plot(b, scale = "proportion")

```
