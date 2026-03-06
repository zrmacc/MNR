# Purpose: Fitting procedure for multivariate normal regression.
# Updated: 2026-03-06

#' Input checks for FitMNR.
#'
#' @param y Outcome matrix.
#' @param x List of model matrices.
#' @noRd
.InputCheckFit <- function(y, x) {
  if (!is.matrix(y)) {
    stop("A numeric matrix is expected for y.")
  }
  if (!is.list(x) || (!all(unlist(lapply(x, is.matrix))))) {
    stop("A list of numeric model matrices is expected for x.")
  }
  n <- nrow(y)
  k <- ncol(y)
  if (length(x) != k) {
    stop("Length of x must equal ncol(y).")
  }
  for (i in seq_len(k)) {
    if (nrow(x[[i]]) != n) {
      stop("Each design matrix must have nrow equal to nrow(y).")
    }
  }
  return(invisible(NULL))
}

#' Fit Multivariate Outcome Model
#'
#' Fits a regression model in which a multivariate normal random vector is
#' observed for each subject. Regression models are specified using a list of
#' numeric matrices, one for each column of \code{y}.
#'
#' @param y Outcome matrix.
#' @param x List of model matrices, one for each outcome.
#' @param sig Significance level for confidence intervals.
#' @param maxit Maximum number of parameter updates.
#' @param eps Minimum acceptable improvement in log likelihood.
#' @param report Report fitting progress? Default is TRUE.
#'
#' @export
#' @return An object of class \code{mnr} containing the estimated regression
#'   parameters, covariance matrix, the information matrix for regression
#'   parameters, and the residuals.
#' @examples
#' \dontrun{
#' # See RMNR or vignette for data generation
#' M <- FitMNR(y = Y, x = X, eps = 1e-8)
#' # Coefficients
#' coef(M)
#' # Outcome covariance
#' vcov(M, type = "Outcome")
#' # Information matrix
#' vcov(M, type = "Information")
#' # Residuals
#' resid(M)
#' }
FitMNR <- function(
    y,
    x,
    sig = 0.05,
    maxit = 10,
    eps = 1e-6,
    report = TRUE
) {
  .InputCheckFit(y = y, x = x)
  n <- nrow(y)
  k <- ncol(y)
  m <- lapply(x, ncol)

  # Core estimation in C++.
  fit <- FitMNRCpp(y = y, x_list = x, maxit = maxit, eps = eps)
  b <- fit$b
  s <- fit$S
  e <- fit$E
  i_bb <- fit$Ibb
  n_iter <- fit$n_iter

  if (report) {
    if (n_iter < maxit) {
      cat(paste0(n_iter - 1, " update(s) performed before tolerance limit.\n\n"))
    } else {
      cat(paste0(n_iter, " update(s) performed without reaching tolerance limit.\n\n"))
    }
  }

  i_bbi <- MatInv(i_bb)
  point <- unlist(b)
  se <- sqrt(diag(i_bbi))
  z <- stats::qnorm(p = 1 - (sig / 2))
  lower_ci <- point - z * se
  upper_ci <- point + z * se
  p_val <- 2 * stats::pnorm(q = abs(point / se), lower.tail = FALSE)
  if (is.null(colnames(y))) {
    colnames(y) <- paste0("y", seq_len(k))
  }
  lab_list <- list()
  for (i in seq_len(k)) {
    outcome <- rep(colnames(y)[i], times = m[[i]])
    coeff_nm <- colnames(x[[i]])
    if (is.null(coeff_nm)) {
      coeff_nm <- paste0("x", i, seq_len(m[[i]]))
    }
    lab_list[[i]] <- data.frame(outcome = outcome, coeff = coeff_nm)
  }
  lab <- do.call(rbind, lab_list)
  coeff <- data.frame(
    lab,
    point = point,
    se = se,
    l = lower_ci,
    u = upper_ci,
    p = p_val
  )
  rownames(i_bb) <- colnames(i_bb) <- coeff$coeff
  rownames(s) <- colnames(s) <- colnames(y)
  colnames(e) <- colnames(y)
  rownames(e) <- rownames(y)
  out <- methods::new(
    Class = "mnr",
    coefficients = coeff,
    covariance = s,
    information = i_bb,
    residuals = e
  )
  return(out)
}
