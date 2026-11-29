# Plot a comparison of the operating characteristics of the models

Draws the proportion of simulated trials with a signal against the
scenarios of
[`compare_oc`](https://gosukehommaex.github.io/bssd/reference/compare_oc.md),
with one line for each model: at any analysis, or at one analysis.

## Usage

``` r
# S3 method for class 'bssd_compare'
plot(x, which = "any", at = NULL, ...)
```

## Arguments

- x:

  An object of class `bssd_compare`.

- which:

  `"any"` for a signal at any analysis, or the number of an analysis.

- at:

  Optional numeric values of the scenarios for the horizontal axis (for
  example the true rate ratios); by default the scenarios are equally
  spaced and labeled with their names.

- ...:

  Further graphical arguments of
  [`plot`](https://rdrr.io/r/graphics/plot.default.html), which replace
  the defaults (for example `xlab` or `main`).

## Value

`x`, invisibly.

## See also

[`compare_oc`](https://gosukehommaex.github.io/bssd/reference/compare_oc.md),
[`print.bssd_compare`](https://gosukehommaex.github.io/bssd/reference/print.bssd_compare.md)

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
