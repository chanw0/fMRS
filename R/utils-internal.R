#' Safe cbind with NA padding for named numeric vectors
#'
#' Combines a list of possibly differently-named numeric vectors into a
#' matrix, padding missing names with \code{NA} rather than dropping or
#' misaligning entries (unlike base \code{cbind}).
#'
#' @param args A list of named numeric vectors.
#'
#' @return A matrix with rows corresponding to the union of all names
#'   across \code{args}, and columns corresponding to elements of \code{args}.
#'
#' @keywords internal
#' @noRd
safe_cbind <- function(args) {
  all_names <- unique(unlist(lapply(args, names)))
  sapply(args, function(x, all_names) {
    xx <- setNames(rep(NA, length(all_names)), all_names)
    xx[names(x)] <- x
    xx
  }, all_names = all_names)
}

#' Scale a numeric vector, returning zeros instead of NaN for zero variance
#'
#' Standard \code{base::scale()} divides by the sample standard deviation,
#' producing \code{NaN} for every element of a constant (zero-variance)
#' vector. This is problematic when scaled scores are subsequently combined
#' via matrix multiplication and used as a classifier score (e.g., in
#' \code{\link{FMRS_validation_refined}}): a single \code{NaN} column
#' corrupts the ensembled score for every sample, which can silently drop
#' all samples of one class when passed to \code{pROC::roc()} (via its
#' default \code{na.omit} formula handling), producing a confusing
#' "No control/case observation" error rather than a clear diagnostic.
#'
#' \code{.safe_scale()} instead returns a vector of zeros for constant
#' input, so that a zero-variance score simply contributes nothing to the
#' ensembled score (rather than corrupting it with \code{NA}).
#'
#' @param x A numeric vector.
#'
#' @return A numeric vector, mean-centered and scaled by its standard
#'   deviation, or all zeros if \code{x} is constant (or has fewer than 2
#'   non-missing values).
#'
#' @keywords internal
#' @noRd
.safe_scale <- function(x) {
  s <- stats::sd(x, na.rm = TRUE)
  if (is.na(s) || s == 0) {
    return(rep(0, length(x)))
  }
  (x - mean(x, na.rm = TRUE)) / s
}
