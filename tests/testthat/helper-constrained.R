# Statistic of the empirical likelihood test at `par`, without the threshold
el_statistic <- function(object, par) {
  control <- getControlEL(object)
  compute_EL(
    getMethodEL(object), par, getData(object), control@maxit_l,
    control@tol_l, 1e+10, getWeights(object)
  )$statistic
}

# Parameter value of the ordinary fit without coefficient `j`: a value that
# satisfies the constraint that the coefficient is zero
refit_par <- function(object, j) {
  x <- getData(object)
  w <- getWeights(object)
  w <- if (length(w) == 0L) rep(1, nrow(x)) else w
  xmat <- x[, -c(1L, 2L, j + 2L), drop = FALSE]
  b <- if (is(object, "GLM")) {
    suppressWarnings(glm.fit(xmat, x[, 2L],
      weights = w, offset = x[, 1L], family = object@family
    )$coefficients)
  } else {
    lm.wfit(xmat, x[, 2L] - x[, 1L], w)$coefficients
  }
  par <- append(unname(b), 0, after = j - 1L)
  if (is(object, "QGLM")) c(par, compute_dispersion(object, par)) else par
}

# Expect the solution of the constrained test `out` to be a local minimum: the
# statistic matches the solution, and small moves that keep the constraint do
# not lower it
expect_constrained_min <- function(object, out, h = 1e-04, tol = 1e-05) {
  par <- unname(getOptim(out)$par)
  lhs <- out@lhs
  lhs <- cbind(lhs, matrix(0, nrow(lhs), length(par) - ncol(lhs)))
  z <- qr.Q(qr(t(lhs)), complete = TRUE)[, -seq_len(nrow(lhs)), drop = FALSE]
  value <- el_statistic(object, par)
  expect_true(conv(out))
  expect_equal(chisq(out), value, tolerance = 1e-06)
  step <- h * max(1, sqrt(sum(par^2)))
  moved <- vapply(seq_len(ncol(z)), function(k) {
    min(
      el_statistic(object, par + step * z[, k]),
      el_statistic(object, par - step * z[, k])
    )
  }, numeric(1L))
  expect_gte(min(moved), value - tol)
}
