# Plot a control chart of the total event count

Draws the quantiles of the total event count from
[`count_chart`](https://gosukehommaex.github.io/bssd/reference/count_chart.md),
divided by the number of subjects (or the exposure), against the number
of subjects: the control charts of Gould (2016, Figure 2). An observed
overall event rate above the line of the upper quantile suggests more
events than the priors anticipate.

## Usage

``` r
# S3 method for class 'bssd_chart'
plot(x, ...)
```

## Arguments

- x:

  An object of class `bssd_chart`.

- ...:

  Further graphical arguments of
  [`plot`](https://rdrr.io/r/graphics/plot.default.html), which replace
  the defaults (for example `ylim` or `main`).

## Value

`x`, invisibly.

## References

Gould, A. L. (2016). Control charts for monitoring accumulating adverse
event count frequencies from single and multiple blinded trials.
*Statistics in Medicine*, 35(30), 5561–5578.
[doi:10.1002/sim.7073](https://doi.org/10.1002/sim.7073)

## See also

[`count_chart`](https://gosukehommaex.github.io/bssd/reference/count_chart.md),
[`print.bssd_chart`](https://gosukehommaex.github.io/bssd/reference/print.bssd_chart.md)

## Examples

``` r
plot(count_chart(n = seq(200, 2000, by = 100), prior_c = c(52, 348),
                 prior_d = c(13, 87)))

```
