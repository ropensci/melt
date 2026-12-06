# Performance

The timings below are computed when this vignette is built, so they
depend on the machine that builds it.

## Empirical likelihood computation

We show the performance of computing empirical likelihood with
[`el_mean()`](https://docs.ropensci.org/melt/reference/el_mean.md). We
test the computation speed with simulated data sets in two different
settings: 1) the number of observations increases with the number of
parameters fixed, and 2) the number of parameters increases with the
number of observations fixed.

## Increasing the number of observations

We fix the number of parameters at $`p = 10`$, and simulate the
parameter value and $`n \times p`$ matrices using
[`rnorm()`](https://rdrr.io/r/stats/Normal.html). In order to ensure
convergence with a large $`n`$, we set a large threshold value using
[`el_control()`](https://docs.ropensci.org/melt/reference/el_control.md).

``` r

library(ggplot2)
library(microbenchmark)
set.seed(3175775)
p <- 10
par <- rnorm(p, sd = 0.1)
ctrl <- el_control(th = 1e+10)
result <- microbenchmark(
  n1e2 = el_mean(matrix(rnorm(100 * p), ncol = p), par = par, control = ctrl),
  n1e3 = el_mean(matrix(rnorm(1000 * p), ncol = p), par = par, control = ctrl),
  n1e4 = el_mean(matrix(rnorm(10000 * p), ncol = p), par = par, control = ctrl),
  n1e5 = el_mean(matrix(rnorm(100000 * p), ncol = p), par = par, control = ctrl)
)
```

Below are the results:

``` r

result
#> Unit: microseconds
#>  expr        min          lq        mean      median        uq       max neval
#>  n1e2    285.243    329.2845    386.8797    376.3035    447.32    538.16   100
#>  n1e3    756.345    901.9115   2085.7889    969.8510   1071.17 108326.56   100
#>  n1e4   6925.937   8096.2730   9589.3364   9736.7770  10316.46  13925.72   100
#>  n1e5 153604.005 217765.0585 257296.5825 249949.6835 316644.26 420130.28   100
#>  cld
#>   a 
#>   a 
#>   a 
#>    b
autoplot(result)
```

![](performance_files/figure-html/unnamed-chunk-4-1.png)

## Increasing the number of parameters

This time we fix the number of observations at $`n = 1000`$, and
evaluate empirical likelihood at zero vectors of different sizes.

``` r

n <- 1000
result2 <- microbenchmark(
  p5 = el_mean(matrix(rnorm(n * 5), ncol = 5),
    par = rep(0, 5),
    control = ctrl
  ),
  p25 = el_mean(matrix(rnorm(n * 25), ncol = 25),
    par = rep(0, 25),
    control = ctrl
  ),
  p100 = el_mean(matrix(rnorm(n * 100), ncol = 100),
    par = rep(0, 100),
    control = ctrl
  ),
  p400 = el_mean(matrix(rnorm(n * 400), ncol = 400),
    par = rep(0, 400),
    control = ctrl
  )
)
```

``` r

result2
#> Unit: microseconds
#>  expr        min          lq        mean     median          uq        max
#>    p5    466.940    560.4555    602.0616    595.373    653.4795    735.097
#>   p25   1614.051   1740.9620   1847.4579   1813.512   1866.9795   5841.944
#>  p100  10491.158  11568.5000  13275.7413  12721.203  14335.9270  22735.079
#>  p400 103189.701 116158.6790 130127.9621 121653.101 138519.2580 324536.643
#>  neval cld
#>    100 a  
#>    100 a  
#>    100  b 
#>    100   c
autoplot(result2)
```

![](performance_files/figure-html/unnamed-chunk-6-1.png)

On average, evaluating empirical likelihood with a 100000×10 or 1000×400
matrix at a parameter value satisfying the convex hull constraint takes
less than a second.
