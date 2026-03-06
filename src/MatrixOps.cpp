// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

// MatrixOps provides matrix utilities still used by the R layer (Fit.R, Class.R,
// DataGen.R). Estimation and inference are implemented in MNR_core.cpp.

//' Matrix-matrix product.
//'
//' Calculates the product \eqn{AB}.
//'
//' @param a Numeric matrix (left factor).
//' @param b Numeric matrix (right factor).
//' @return Numeric matrix.
//' @export
// [[Rcpp::export]]
arma::mat MMP(const arma::mat& a, const arma::mat& b) {
  return a * b;
}

//' Matrix inverse.
//'
//' Calculates \eqn{A^{-1}}. Uses pseudo-inverse for rank-deficient \eqn{A}.
//'
//' @param a Numeric matrix.
//' @return Numeric matrix.
//' @export
// [[Rcpp::export]]
arma::mat MatInv(const arma::mat& a) {
  return arma::pinv(a);
}
