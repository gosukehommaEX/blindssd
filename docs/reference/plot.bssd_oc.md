# Plot the operating characteristics of monitoring a pooled count

Draws, for each scenario of
[`bppt_oc`](https://gosukehommaex.github.io/bssd/reference/bppt_oc.md),
the probability of a signal at or before each analysis against the
number of subjects (or the exposure).

## Usage

``` r
# S3 method for class 'bssd_oc'
plot(x, ...)
```

## Arguments

- x:

  An object of class `bssd_oc`.

- ...:

  Further graphical arguments of
  [`plot`](https://rdrr.io/r/graphics/plot.default.html), which replace
  the defaults (for example `xlab` or `main`).

## Value

`x`, invisibly.

## See also

[`bppt_oc`](https://gosukehommaex.github.io/bssd/reference/bppt_oc.md),
[`print.bssd_oc`](https://gosukehommaex.github.io/bssd/reference/print.bssd_oc.md)

## Examples

``` r
b <- bppt_boundary(n = seq(20, 198, by = 2), prior = c(2, 18),
                   crit = 0.10, cutoff = 0.8)
plot(bppt_oc(b, rate_c = 0.10, rate_d = c(0.06, 0.10, 0.14, 0.18)))

```
