# Purpose: Generate data for multivariate normal regression package.
# Updated: 2026-03-06

#' Simulate Multivariate Normal Data
#'
#' Function to simulate outcomes from a multivariate normal regression model.
#'
#' @param x List of design matrices, one for each outcome.
#' @param b List of regression coefficients, one for each outcome.
#' @param s Outcome covariance structure (positive definite matrix).
#'
#' @export
#' @return Numeric \eqn{n\times k} matrix, where \eqn{n} is the number of rows in each
#' design matrix, and \eqn{k} is the number of rows in the covariance structure.
#' @examples
#' \dontrun{
#' set.seed(100)
#' # Observations
#' n <- 1e3
#' ## Design matrices
#' X1 <- cbind(1, matrix(rnorm(2 * n), nrow = n))
#' colnames(X1) <- c("int", paste0("x0", seq(1:2)))
#' X2 <- cbind(1, matrix(rnorm(3 * n), nrow = n))
#' colnames(X2) <- c("int", paste0("x1", seq(1:3)))
#' X3 <- cbind(1, matrix(rnorm(4 * n), nrow = n))
#' colnames(X3) <- c("int", paste0("x2", seq(1:4)))
#' X <- list(X1, X2, X3)
#' # Target Parameter
#' b1 <- c(-1, 0.1, -0.1)
#' b2 <- c(1, -0.1, 0.1, 0)
#' b3 <- c(0, 0.1, -0.1, 0.1, -0.1)
#' b <- list(b1, b2, b3)
#' # Exchangeable covariance structure
#' S <- array(0.5, dim = c(3, 3)) + 0.5 * diag(3)
#' # Generate data
#' Y <- RMNR(x = X, b = b, s = S)
#' }
RMNR <- function(x, b, s) {
  # Input checks.
  if (!is.list(x) || (!all(unlist(lapply(x, is.matrix))))) {
    stop("A list of numeric model matrices is expected for x.")
  }
  if (!is.list(b) || (!all(unlist(lapply(b, is.vector))))) {
    stop("A list of numeric vectors is expected for b.")
  }
  if (!is.matrix(s) || (!isSymmetric(s))) {
    stop("A numeric symmetric covariance matrix is expected for s.")
  }
  n <- nrow(x[[1]])
  k <- ncol(s)
  # Linear predictors (mean for each outcome); preallocate to avoid repeated cbind.
  h <- matrix(0, nrow = n, ncol = k)
  for (j in seq_len(k)) {
    h[, j] <- as.vector(x[[j]] %*% matrix(b[[j]], ncol = 1))
  }
  e <- mvnfast::rmvn(n = n, mu = rep(0, k), sigma = s)
  y <- h + e
  colnames(y) <- paste0("y", seq_len(k))
  rownames(y) <- seq_len(n)
  return(y)
}
