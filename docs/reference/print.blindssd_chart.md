# Print a control chart of the total event count

Prints the quantiles of the prior predictive distribution of the total
event count from
[`count_chart`](https://gosukehommaex.github.io/blindssd/reference/count_chart.md).

## Usage

``` r
# S3 method for class 'blindssd_chart'
print(x, ...)
```

## Arguments

- x:

  An object of class `blindssd_chart`.

- ...:

  Further arguments of
  [`print.data.frame`](https://rdrr.io/r/base/print.dataframe.html).

## Value

`x`, invisibly.

## See also

[`count_chart`](https://gosukehommaex.github.io/blindssd/reference/count_chart.md),
[`plot.blindssd_chart`](https://gosukehommaex.github.io/blindssd/reference/plot.blindssd_chart.md)

## Examples

``` r
print(count_chart(n = c(200, 1000, 2000), prior_c = c(52, 348)))
#> Control chart of the total event count (binomial likelihood)
#>      n mean q0.5 q0.95
#> 1  200   26   26    35
#> 2 1000  130  130   157
#> 3 2000  260  259   307
```
