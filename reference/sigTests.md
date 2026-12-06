# Significance tests

Extracts the results of significance tests from a model.

## Usage

``` r
# S4 method for class 'LM'
sigTests(object, ...)
```

## Arguments

- object:

  An object that inherits from
  [LM](https://docs.ropensci.org/melt/reference/LM-class.md).

- ...:

  Further arguments passed to methods.

## Value

The form of the value returned by `sigTests()` depends on the class of
its argument.

## Methods (by class)

- `sigTests(LM)`: Extracts a list with the optimization results of
  significance tests.

## See also

[LM](https://docs.ropensci.org/melt/reference/LM-class.md),
[`getOptim()`](https://docs.ropensci.org/melt/reference/getOptim.md)

## Examples

``` r
data("mtcars")
fit <- el_lm(mpg ~ ., data = mtcars)
sigTests(fit)
#> $statistic
#> (Intercept)         cyl        disp          hp        drat          wt 
#>  0.47563176  0.01796158  1.10951121  2.06457218  0.49388677  5.03426306 
#>        qsec          vs          am        gear        carb 
#>  3.04299727  0.07817447  2.48862618  0.38172765  0.09864189 
#> 
#> $iterations
#> (Intercept)         cyl        disp          hp        drat          wt 
#>           4           2           5           7           5           7 
#>        qsec          vs          am        gear        carb 
#>           8           3           5           4           3 
#> 
#> $convergence
#> (Intercept)         cyl        disp          hp        drat          wt 
#>        TRUE        TRUE        TRUE        TRUE        TRUE        TRUE 
#>        qsec          vs          am        gear        carb 
#>        TRUE        TRUE        TRUE        TRUE        TRUE 
#> 
```
