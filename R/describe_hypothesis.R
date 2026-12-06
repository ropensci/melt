#' Describe a hypothesis
#'
#' Describe a hypothesis in [print()] for an object of class \linkS4class{ELT}.
#'
#' @param rhs A numeric vector.
#' @param lhs A numeric matrix.
#' @param pnames A character vector.
#' @param digits A single integer for the number of significant digits to be
#'   passed to [format()].
#' @return A character vector for symbolic description of a hypothesis.
#' @noRd
describe_hypothesis <- function(rhs,
                                lhs,
                                pnames,
                                digits = max(3L, getOption("digits") - 3L)) {
  if (is.null(pnames)) {
    pnames <- if (ncol(lhs) == 1L) "par" else paste0("par", seq_len(ncol(lhs)))
  }
  r <- format.default(rhs, digits = digits)
  out <- vector("character", length = nrow(lhs))
  for (i in seq_len(nrow(lhs))) {
    # Indices of the nonzero elements
    idx <- abs(lhs[i, ]) > sqrt(.Machine$double.eps)
    v <- lhs[i, idx]
    # Magnitudes of the nonzero elements; a coefficient of one is omitted
    mag <- as.character(abs(v))
    h <- ifelse(mag == "1", pnames[idx], paste(mag, pnames[idx]))
    # Take the signs from the numbers, not from the formatted strings
    h <- paste(ifelse(v > 0, "+", "-"), h, collapse = " ")
    # Remove any leading "+ " and replace any leading "- " with "-"
    h <- sub("^\\+ ", "", h)
    h <- sub("^- ", "-", h)
    # Append the corresponding element of `rhs`
    h <- paste(h, "=", r[i])
    out[i] <- h
  }
  out
}
