# Package-level documentation and native symbol registration.

#' Multivariate Normal Regression
#'
#' Performs estimation and inference for a regression model in which a
#' multivariate normal response vector is observed for each subject. Separate
#' regressions are specified for each element of the response vector. The
#' outcome covariance matrix is left unstructured. Score tests are provided for
#' testing hypotheses on regression coefficients.
#'
#' @name _PACKAGE
#' @rdname MNR-package
#' @keywords internal
#'
#' @seealso
#' \code{\link{FitMNR}}, \code{\link{ScoreMNR}}, \code{\link{RScoreMNR}},
#' \code{\link{RMNR}}
#'
#' @import Rcpp
#' @useDynLib MNR
"_PACKAGE"
