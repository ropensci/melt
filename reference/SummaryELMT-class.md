# SummaryELMT class

S4 class for a summary of
[ELMT](https://docs.ropensci.org/melt/reference/ELMT-class.md) objects.

## Slots

- `estimates`:

  A list of numeric vectors of the estimates of the linear hypotheses.

- `statistic`:

  A numeric vector of minus twice the (constrained) empirical
  log-likelihood ratios with asymptotic chi-square distributions.

- `df`:

  An integer vector of the marginal degrees of freedom of the statistic.

- `pval`:

  A numeric vector for the multiplicity adjusted \\p\\-values.

- `cv`:

  A single numeric for the multiplicity adjusted critical value.

- `rhs`:

  A numeric vector for the right-hand sides of the hypotheses.

- `lhs`:

  A numeric matrix for the left-hand side of the hypotheses.

- `alpha`:

  A single numeric for the overall significance level.

- `calibrate`:

  A single character for the calibration method used.

## Examples

``` r
showClass("SummaryELMT")
#> Class "SummaryELMT" [package "melt"]
#> 
#> Slots:
#>                                                                             
#> Name:  estimates statistic        df      pval        cv       rhs       lhs
#> Class:      list   numeric   integer   numeric   numeric   numeric    matrix
#>                           
#> Name:      alpha calibrate
#> Class:   numeric character
```
