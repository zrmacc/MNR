# Purpose: Score test for multivariate outcome regression.
# Updated: 2026-03-06

########################
# Multivariate case.
########################

#' Input checks for ScoreMNR. Returns permuted y, x and fixed_idx, b_null.
#'
#' @param y Outcome matrix.
#' @param x List of model matrices.
#' @param j Column index of target outcome.
#' @param fixed_cols Logical vector for fixed columns.
#' @param b_null Value of fixed coefficients under null.
#' @noRd
.InputCheckScore <- function(y, x, j, fixed_cols, b_null) {
  if (!is.matrix(y)) {
    stop("A numeric matrix is expected for y.")
  }
  if (!is.list(x) || (!all(unlist(lapply(x, is.matrix))))) {
    stop("A list of numeric model matrices is expected for x.")
  }
  k <- ncol(y)
  perm <- c(j, (seq_len(k))[-j])
  y_perm <- y[, perm, drop = FALSE]
  x_perm <- x[perm]
  z <- x_perm[[1]]
  p <- ncol(z)
  if (length(fixed_cols) != p) {
    stop("fixed_cols should have as many entries as columns in the design matrix for the outcome of interest.")
  }
  df <- sum(fixed_cols)
  if (df == 0) {
    stop("At least 1 entry of fixed_cols should be TRUE.")
  }
  if (df == p) {
    stop("At least 1 entry of fixed_cols should be FALSE.")
  }
  miss <- sum(is.na(y_perm)) + sum(unlist(lapply(x_perm, function(xi) {
    sum(is.na(xi))
  })))
  if (miss > 0) {
    stop("Inputs should contain no missing data.")
  }
  if (is.null(b_null)) {
    b_null <- rep(0, times = df)
  }
  fixed_idx <- which(fixed_cols)
  return(list(y = y_perm, x = x_perm, fixed_idx = fixed_idx, b_null = b_null))
}

#' Multivariate Regression Score Test
#'
#' For an outcome of interest among \code{y}, tests the hypothesis that a subset
#' of the regression coefficients for that outcome are fixed at the reference
#' value \code{b_null}. In particular, suppose \eqn{\beta} denotes the regression
#' coefficient for the target outcome. Partition
#' \eqn{\beta=(\beta_{1},\beta_{2})}. \code{ScoreMNR} performs a score test of
#' \eqn{H_{0}:\beta_{1}=\beta_{10}}.
#'
#' @param y Outcome matrix.
#' @param j Column number of the outcome of interest. By default, \code{j=1}.
#' @param x List of model matrices, one for each outcome.
#' @param fixed_cols Logical vector, with as many entries as columns in the target
#'   design matrix, indicating which columns of the design matrix are fixed under the null.
#' @param b_null Value of the regression coefficient for the selected columns under
#'   the null. Defaults to zero.
#' @param maxit Maximum number of parameter updates.
#' @param eps Minimum acceptable improvement in log likelihood.
#' @param report Report model fitting progress? Default is FALSE.
#'
#' @export
#' @return A numeric vector containing the score statistic, degrees of freedom,
#'   and p-value.
#' @examples
#' \dontrun{
#' # See `? RMNR` for data generation
#' # See vignette for test description
#' # Test b13 = 0, which is FALSE
#' ScoreMNR(y = Y, j = 1, x = X, fixed_cols = c(FALSE, FALSE, TRUE))
#' # Test b24 = 0, which is TRUE
#' ScoreMNR(y = Y, j = 2, x = X, fixed_cols = c(FALSE, FALSE, FALSE, TRUE))
#' # Test b32 = ... = b35 = 0, which is FALSE
#' ScoreMNR(y = Y, j = 3, x = X, fixed_cols = c(FALSE, TRUE, TRUE, TRUE, TRUE))
#' # Test b32 = b34 = 0.1, which is TRUE
#' ScoreMNR(y = Y, j = 3, x = X, b_null = c(0.1, 0.1), fixed_cols = c(FALSE, TRUE, FALSE, TRUE, FALSE))
#' }
ScoreMNR <- function(
    y,
    j = 1,
    x,
    fixed_cols,
    b_null = NULL,
    maxit = 100,
    eps = 1e-8,
    report = FALSE
) {
  checked <- .InputCheckScore(
    y = y,
    x = x,
    j = j,
    fixed_cols = fixed_cols,
    b_null = b_null
  )
  res <- ScoreTestCpp(
    y = checked$y,
    x_list = checked$x,
    fixed_idx = checked$fixed_idx,
    b_null = checked$b_null,
    maxit = maxit,
    eps = eps
  )
  out <- c(Score = res$score_stat, df = res$df, p = res$p_value)
  return(out)
}
