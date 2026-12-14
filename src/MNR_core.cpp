// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <cmath>

// =============================================================================
// Internal helpers (not exported to R)
// =============================================================================

/// Convert an R list of matrices to a std::vector of Armadillo matrices.
/// Used to pass design matrices from R into C++.
static std::vector<arma::mat> ListToMats(const Rcpp::List& x_list) {
  int k = x_list.size();
  std::vector<arma::mat> x(k);
  for (int i = 0; i < k; i++) {
    x[i] = Rcpp::as<arma::mat>(x_list[i]);
  }
  return x;
}

/// One iteration of the beta/sigma update (alternating GLS-style update).
/// For each outcome i: form working vector from other residuals and precision,
/// update beta_i, then update residual column i. Finally update residual
/// covariance S and precision. Returns the increase in log-likelihood (scaled).
static double UpdateTheta(
    const arma::mat& y,
    const std::vector<arma::mat>& x,
    const std::vector<arma::mat>& xt_x,
    const std::vector<arma::mat>& xt_xi,
    const std::vector<arma::vec>& b0,
    std::vector<arma::vec>& b1,
    arma::mat& e,
    arma::mat& s,
    arma::mat& prec,
    int k,
    int n) {
  double q0 = -n * 0.5 * std::log(arma::det(s));
  for (int i = 0; i < k; i++) {
    // Index set of all outcomes except i (for GLS working vector).
    arma::uvec other(k - 1);
    int idx = 0;
    for (int j = 0; j < k; j++) {
      if (j != i) {
        other(idx++) = static_cast<arma::uword>(j);
      }
    }
    // Working vector: residuals from other outcomes, weighted by precision ratio.
    arma::vec ratio = prec.col(i);
    ratio.shed_row(i);
    ratio /= prec(i, i);
    arma::vec wi = e.cols(other) * ratio;
    // Include the current outcome residual in the conditional GLS step.
    b1[i] = b0[i] + xt_xi[i] * (x[i].t() * (e.col(i) + wi));
    e.col(i) = y.col(i) - x[i] * b1[i];
  }
  s = (e.t() * e) / static_cast<double>(n);
  prec = arma::pinv(s);
  double q1 = -n * 0.5 * std::log(arma::det(s));
  return q1 - q0;
}

/// Build the block information matrix Ibb for all regression coefficients.
/// Block (i,j) is X_i' X_j * prec(i,j). p[i] gives the number of columns of X_i.
static arma::mat BuildIbb(
    const std::vector<arma::mat>& x,
    const arma::mat& prec,
    const std::vector<int>& p) {
  int k = static_cast<int>(x.size());
  int n_coef = 0;
  for (int i = 0; i < k; i++) {
    n_coef += p[i];
  }
  arma::mat i_bb(n_coef, n_coef, arma::fill::zeros);
  int row_start = 0;
  for (int i = 0; i < k; i++) {
    int col_start = 0;
    for (int j = 0; j < k; j++) {
      arma::mat block;
      if (i == j) {
        block = (x[i].t() * x[i]) * prec(i, i);
      } else {
        block = x[i].t() * x[j] * prec(i, j);
      }
      i_bb.submat(row_start, col_start, row_start + p[i] - 1, col_start + p[j] - 1) = block;
      col_start += p[j];
    }
    row_start += p[i];
  }
  return i_bb;
}

// =============================================================================
// Exported entry points
// =============================================================================

//' Internal: run MNR estimation in C++.
//'
//' @param y Outcome matrix (n x k).
//' @param x_list List of k design matrices.
//' @param maxit Maximum iterations.
//' @param eps Tolerance for objective increment.
//' @return List with b (list of coefficient vectors), S, E, Ibb, n_iter.
//' @export
// [[Rcpp::export]]
Rcpp::List FitMNRCpp(
    const arma::mat& y,
    const Rcpp::List& x_list,
    const int maxit,
    const double eps) {
  std::vector<arma::mat> x = ListToMats(x_list);
  int n = y.n_rows;
  int k = y.n_cols;
  if (static_cast<int>(x.size()) != k) {
    Rcpp::stop("Length of x_list must equal ncol(y).");
  }
  std::vector<int> p(k);
  for (int i = 0; i < k; i++) {
    p[i] = static_cast<int>(x[i].n_cols);
    if (x[i].n_rows != static_cast<arma::uword>(n)) {
      Rcpp::stop("Each design matrix must have nrow equal to nrow(y).");
    }
  }

  // Cross-product matrices and their inverses (for OLS and updates).
  std::vector<arma::mat> xt_x(k);
  std::vector<arma::mat> xt_xi(k);
  for (int i = 0; i < k; i++) {
    xt_x[i] = x[i].t() * x[i];
    xt_xi[i] = arma::pinv(xt_x[i]);
  }

  // OLS initial values for beta and residuals.
  std::vector<arma::vec> b0(k);
  for (int i = 0; i < k; i++) {
    b0[i] = xt_xi[i] * (x[i].t() * y.col(i));
  }
  arma::mat e(n, k);
  for (int i = 0; i < k; i++) {
    e.col(i) = y.col(i) - x[i] * b0[i];
  }
  arma::mat s = (e.t() * e) / static_cast<double>(n);
  arma::mat prec = arma::pinv(s);

  std::vector<arma::vec> b1(k);
  for (int i = 0; i < k; i++) {
    b1[i] = b0[i];
  }

  // Alternating updates until convergence or maxit.
  int n_iter = 0;
  double d = 0.0;
  for (n_iter = 0; n_iter < maxit; n_iter++) {
    d = UpdateTheta(y, x, xt_x, xt_xi, b0, b1, e, s, prec, k, n);
    // Keep the coefficients consistent with the returned residuals.
    b0 = b1;
    if (d < eps) {
      break;
    }
  }

  arma::mat i_bb = BuildIbb(x, prec, p);

  Rcpp::List b_list(k);
  for (int i = 0; i < k; i++) {
    b_list[i] = Rcpp::NumericVector(b0[i].begin(), b0[i].end());
  }
  return Rcpp::List::create(
      Rcpp::Named("b") = b_list,
      Rcpp::Named("S") = s,
      Rcpp::Named("E") = e,
      Rcpp::Named("Ibb") = i_bb,
      Rcpp::Named("n_iter") = std::min(n_iter + 1, maxit));
}

//' Internal: run score test in C++.
//'
//' @param y Outcome matrix (target outcome already in first column).
//' @param x_list List of design matrices (first is for target).
//' @param fixed_idx 1-based indices of columns fixed under null.
//' @param b_null Values of fixed coefficients.
//' @param maxit Maximum iterations for null fit.
//' @param eps Tolerance for null fit.
//' @return List with score_stat, df, p_value.
//' @export
// [[Rcpp::export]]
Rcpp::List ScoreTestCpp(
    const arma::mat& y,
    const Rcpp::List& x_list,
    const Rcpp::IntegerVector& fixed_idx,
    const arma::vec& b_null,
    const int maxit,
    const double eps) {
  std::vector<arma::mat> x = ListToMats(x_list);
  int k = static_cast<int>(y.n_cols);
  arma::mat z = x[0];
  int p_design = static_cast<int>(z.n_cols);

  // Partition design into fixed (under null) vs free columns (0-based).
  std::vector<bool> is_fixed(p_design, false);
  for (int i = 0; i < fixed_idx.size(); i++) {
    int j = fixed_idx[i] - 1;
    if (j >= 0 && j < p_design) {
      is_fixed[j] = true;
    }
  }
  std::vector<arma::uword> fixed_vec;
  std::vector<arma::uword> free_vec;
  for (int j = 0; j < p_design; j++) {
    if (is_fixed[j]) {
      fixed_vec.push_back(static_cast<arma::uword>(j));
    } else {
      free_vec.push_back(static_cast<arma::uword>(j));
    }
  }
  arma::uvec fixed_uvec(fixed_vec.size());
  arma::uvec free_cols(free_vec.size());
  for (size_t r = 0; r < fixed_vec.size(); r++) {
    fixed_uvec(r) = fixed_vec[r];
  }
  for (size_t r = 0; r < free_vec.size(); r++) {
    free_cols(r) = free_vec[r];
  }
  arma::mat za = z.cols(fixed_uvec);
  arma::mat zb = z.cols(free_cols);

  // Adjust first outcome for fixed coefficients: y1_adj = y1 - Za * b_null.
  arma::mat y_adj = y;
  y_adj.col(0) = y.col(0) - za * b_null;

  // Null design: first outcome uses only free columns.
  Rcpp::List x_null_list(k);
  x_null_list[0] = zb;
  for (int i = 1; i < k; i++) {
    x_null_list[i] = x[i];
  }

  Rcpp::List fit = FitMNRCpp(y_adj, x_null_list, maxit, eps);
  arma::mat s = Rcpp::as<arma::mat>(fit["S"]);
  arma::mat e = Rcpp::as<arma::mat>(fit["E"]);
  arma::mat prec = arma::pinv(s);
  arma::mat i_aa = Rcpp::as<arma::mat>(fit["Ibb"]);

  // Score vector (df x 1), information for fixed params (df x df), cross-info (df x n_coef).
  int df = static_cast<int>(fixed_idx.size());
  arma::vec u = za.t() * (e * prec.col(0));
  arma::mat i_bb = za.t() * za * prec(0, 0);
  std::vector<arma::mat> x_null(k);
  x_null[0] = zb;
  for (int i = 1; i < k; i++) {
    x_null[i] = Rcpp::as<arma::mat>(x_null_list[i]);
  }
  int n_coef = 0;
  for (int i = 0; i < k; i++) {
    n_coef += static_cast<int>(x_null[i].n_cols);
  }
  arma::mat i_ba(df, n_coef);
  int col_off = 0;
  for (int i = 0; i < k; i++) {
    int nc = static_cast<int>(x_null[i].n_cols);
    i_ba.submat(0, col_off, df - 1, col_off + nc - 1) =
        za.t() * x_null[i] * prec(0, i);
    col_off += nc;
  }
  // Efficient information and score statistic.
  arma::mat v = i_bb - i_ba * arma::pinv(i_aa) * i_ba.t();
  double ts = arma::as_scalar(u.t() * arma::pinv(v) * u);
  double p_val = R::pchisq(ts, static_cast<double>(df), 0, 0);

  return Rcpp::List::create(
      Rcpp::Named("score_stat") = ts,
      Rcpp::Named("df") = df,
      Rcpp::Named("p_value") = p_val);
}

//' Internal: repeated score test in C++.
//'
//' @param y Outcome matrix (target already first column).
//' @param x_list List of design matrices.
//' @param g Matrix of covariates (may contain NA).
//' @param maxit Maximum iterations for null fit.
//' @param eps Tolerance for null fit.
//' @return NumericVector of score statistics (one per column of g).
//' @export
// [[Rcpp::export]]
Rcpp::NumericVector RepeatedScoreCpp(
    const arma::mat& y,
    const Rcpp::List& x_list,
    const arma::mat& g,
    const int maxit,
    const double eps) {
  std::vector<arma::mat> x = ListToMats(x_list);
  int k = static_cast<int>(y.n_cols);
  int n_g = static_cast<int>(g.n_cols);
  std::vector<int> p(k);
  for (int i = 0; i < k; i++) {
    p[i] = static_cast<int>(x[i].n_cols);
  }

  // Single null fit; reuse residuals and precision for each column of g.
  Rcpp::List fit = FitMNRCpp(y, x_list, maxit, eps);
  arma::mat prec = arma::pinv(Rcpp::as<arma::mat>(fit["S"]));
  arma::mat e = Rcpp::as<arma::mat>(fit["E"]);
  arma::mat i_aa_full = Rcpp::as<arma::mat>(fit["Ibb"]);
  arma::vec u_full = e * prec.col(0);

  Rcpp::NumericVector score_stats(n_g);
  score_stats.attr("names") = R_NilValue;

  for (int j = 0; j < n_g; j++) {
    arma::vec g_col = g.col(j);
    // Split row indices into valid (finite) vs invalid (NA/Inf) for this column.
    std::vector<arma::uword> valid_idx;
    std::vector<arma::uword> invalid_idx;
    for (arma::uword i = 0; i < g_col.n_elem; i++) {
      if (std::isfinite(g_col(i))) {
        valid_idx.push_back(i);
      } else {
        invalid_idx.push_back(i);
      }
    }
    if (valid_idx.empty()) {
      score_stats[j] = NA_REAL;
      continue;
    }
    arma::uvec valid(valid_idx.size());
    arma::uvec invalid(invalid_idx.size());
    for (size_t i = 0; i < valid_idx.size(); i++) {
      valid(i) = valid_idx[i];
    }
    for (size_t i = 0; i < invalid_idx.size(); i++) {
      invalid(i) = invalid_idx[i];
    }
    arma::vec u0 = u_full(valid);
    arma::vec g0 = g_col(valid);
    std::vector<arma::mat> x0(k);
    std::vector<arma::mat> x1(k);
    for (int i = 0; i < k; i++) {
      x0[i] = x[i].rows(valid);
      x1[i] = x[i].rows(invalid);
    }
    // Scalar information for this covariate; row vector i_ba (1 x n_coef).
    double i_bb = arma::as_scalar(prec(0, 0) * g0.t() * g0);
    int n_coef = 0;
    for (int i = 0; i < k; i++) {
      n_coef += p[i];
    }
    arma::mat i_ba(1, n_coef);
    int col_off = 0;
    for (int i = 0; i < k; i++) {
      int nc = p[i];
      i_ba.submat(0, col_off, 0, col_off + nc - 1) =
          g0.t() * x0[i] * prec(0, i);
      col_off += nc;
    }
    // Reduce information by rows with missing g (J_aa from missing rows).
    arma::mat i_aa_red = i_aa_full;
    if (invalid_idx.size() > 0) {
      arma::mat j_aa = BuildIbb(x1, prec, p);
      i_aa_red = i_aa_full - j_aa;
    }
    arma::mat v = i_bb - i_ba * arma::pinv(i_aa_red) * i_ba.t();
    double v_scalar = arma::as_scalar(v);
    if (v_scalar <= 0 || !std::isfinite(v_scalar)) {
      score_stats[j] = NA_REAL;
      continue;
    }
    double u_scalar = arma::as_scalar(g0.t() * u0);
    score_stats[j] = (u_scalar * u_scalar) / v_scalar;
  }
  return score_stats;
}
