# Purpose: Repeated Score test for multivariate outcome regression.
# Updated: 2026-03-06

########################
# Multivariate case.
########################

#' Input checks for RScoreMNR.
#'
#' @param y Outcome matrix.
#' @param g Covariate matrix.
#' @param x List of model matrices.
#' @param j Column index of target outcome.
#' @noRd
.InputCheckRScore <- function(y, g, x, j) {
  if (!is.matrix(y)) {
    stop("A numeric matrix is expected for y.")
  }
  if (!is.matrix(g)) {
    stop("A numeric matrix is expected for g.")
  }
  if (!is.list(x) || (!all(unlist(lapply(x, is.matrix))))) {
    stop("A list of numeric model matrices is expected for x.")
  }
  k <- ncol(y)
  perm <- c(j, (seq_len(k))[-j])
  y_perm <- y[, perm, drop = FALSE]
  x_perm <- x[perm]
  miss <- sum(is.na(y_perm)) + sum(unlist(lapply(x_perm, function(xi) {
    sum(is.na(xi))
  })))
  if (miss > 0) {
    stop("Inputs other than g should contain no missing data.")
  }
  if (nrow(g) != nrow(y)) {
    stop("g must have the same number of rows as y.")
  }
  return(invisible(NULL))
}

#' Multivariate Regression Repeated Score Test
#'
#' Individually tests each column of \code{g} for association with the target
#' outcome. \code{g} may contain missing elements, although the remaining model
#' matrices may not. \code{RScoreMNR} accelerates association testing by
#' recycling the same null model for each hypothesis test.
#'
#' @param y Outcome matrix.
#' @param j Column number of the outcome of interest. By default, \code{j=1}.
#' @param g Numeric matrix of covariates for the target outcome whose regression
#'   coefficients are zero under the null.
#' @param x List of model matrices, one for each outcome.
#' @param maxit Maximum number of parameter updates.
#' @param eps Minimum acceptable improvement in log likelihood.
#' @param report Report model fitting progress? Default is FALSE.
#' @param parallel Run association testing in parallel? Must register parallel
#'   backend first.
#'
#' @export
#' @return A numeric vector of p-values, one for each column of \code{g}.
#' @examples
#' \dontrun{
#' # See `? RMNR` for data generation
#' # See vignette for test description
#' # Genotype matrix
#' G <- replicate(2000, rbinom(n = 1000, size = 2, prob = 0.25))
#' storage.mode(G) <- "numeric"
#' # Introduce missingness
#' G[sort(sample(length(G), size = 0.01 * length(G)))] <- NA
#' # Repeated Score test
#' R <- RScoreMNR(y = Y, g = G, x = X, report = TRUE)
#' # Estimated size
#' mean(R <= 0.05)
#' }
RScoreMNR <- function(
    y,
    j = 1,
    g,
    x,
    maxit = 100,
    eps = 1e-8,
    report = FALSE,
    parallel = FALSE) {
  .InputCheckRScore(y = y, g = g, x = x, j = j)
  k <- ncol(y)
  perm <- c(j, (seq_len(k))[-j])
  y <- y[, perm, drop = FALSE]
  x <- x[perm]
  rm(j)

  # Core repeated score test in C++ (null fit once, then one stat per column of g).
  score_stats <- RepeatedScoreCpp(
    y = y,
    x_list = x,
    g = g,
    maxit = maxit,
    eps = eps
  )
  p <- stats::pchisq(q = score_stats, df = 1, lower.tail = FALSE)
  return(p)
}
