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
#>  expr        min          lq        mean      median          uq        max
#>  n1e2    268.049    314.6850    365.5871    348.6005    422.9125    509.545
#>  n1e3    730.165    852.7215   1943.4789    932.4175   1018.4560  98525.918
#>  n1e4   6748.755   7999.8565   9372.3340   9580.1385  10099.7895  13851.033
#>  n1e5 151422.522 209799.3945 245179.5986 234301.0690 298659.0570 418177.503
#>  neval cld
#>    100  a 
#>    100  a 
#>    100  a 
#>    100   b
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
#>  expr       min          lq        mean     median          uq        max neval
#>    p5   446.728    521.5145    568.6467    571.456    605.9615    687.491   100
#>   p25  1631.531   1690.1005   1794.2862   1743.420   1826.4245   5498.821   100
#>  p100 10164.988  11384.2950  12915.6106  12496.555  13991.3205  22328.703   100
#>  p400 98935.694 112483.8245 126489.4973 118764.927 133792.9920 312941.942   100
#>  cld
#>  a  
#>  a  
#>   b 
#>    c
autoplot(result2)
```

![](performance_files/figure-html/unnamed-chunk-6-1.png)

On average, evaluating empirical likelihood with a 100000×10 or 1000×400
matrix at a parameter value satisfying the convex hull constraint takes
less than a second.
