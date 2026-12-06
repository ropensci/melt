#' @describeIn coef Extracts the numeric vector of the maximum empirical
#'   likelihood estimates.
setMethod("coef", "EL", function(object, ...) {
  object@coefficients
})

#' @describeIn coef Extracts the numeric vector of the maximum empirical
#'   likelihood estimates.
setMethod("coef", "ELMT", function(object, ...) {
  object@coefficients
})

#' @describeIn coef Extracts the numeric vector of the maximum empirical
#'   likelihood estimates.
setMethod("coef", "SummaryEL", function(object, ...) {
  object@coefficients
})

#' @describeIn coef Extracts a matrix with the results of significance tests.
setMethod("coef", "SummaryLM", function(object, ...) {
  object@coefficients
})
