As requested by CRAN, this release fixes the compiler warnings about the deprecated `bdcSvd()` options with RcppEigen 0.5.0.1-1 (Eigen 5). It also fixes several bugs; see NEWS.md.

## Test environments
* local macOS Tahoe 26.7.3 (aarch64), R 4.6.0
* GitHub Actions: macOS (release), Windows (release), Ubuntu (devel, release, oldrel-1)

## R CMD check results
0 errors | 0 warnings | 0 notes

## revdepcheck results

We checked 2 reverse dependencies, comparing R CMD check results across CRAN and dev versions of this package.

 * We saw 0 new problems
 * We failed to check 0 packages
