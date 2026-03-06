#' Multivariate Regression Model
#'
#' Defines the object class returned by \code{\link{FitMNR}}.
#'
#' @slot coefficients Regression coefficients.
#' @slot covariance Outcome covariance matrix.
#' @slot information Information for regression coefficients.
#' @slot residuals Outcome residuals.
#' @name mnr-class
#' @rdname mnr-class
#' @exportClass mnr

methods::setClass(
  Class = "mnr",
  representation = representation(
    coefficients = "data.frame",
    covariance = "matrix",
    information = "matrix",
    residuals = "matrix"
  )
)
########################
# Print method.
########################

#' Print for Multivariate Regression Model
#'
#' Print method for objects of class \code{mnr}.
#'
#' @param x A \code{mnr} object.
#' @param ... Unused.
#' @export

print.mnr <- function(x, ...) {
  coeff <- x@coefficients
  # Format numeric columns for display.
  aux <- function(v) {
    if (is.numeric(v)) {
      return(signif(v, digits = 3))
    } else {
      return(v)
    }
  }
  coeff[] <- lapply(coeff, aux)
  print(coeff)
}

########################
# Show method.
########################

#' Show for Multivariate Regression Model
#'
#' @param object A \code{mnr} object.
#' @rdname mnr-method
#'

methods::setMethod(
  f = "show",
  signature = c(object = "mnr"),
  definition = function(object) {
    print.mnr(x = object)
  }
)
########################
# Coef method.
########################

#' Extract Coefficients from Multivariate Regression Model
#'
#' Returns the estimated regression coefficients from a fitted \code{mnr} model.
#'
#' @param object A \code{mnr} object.
#' @param ... Unused.
#' @param outcome Optional character; select an outcome from among the fitted outcomes.
#' @export
#' @return A data.frame containing estimated coefficients.

coef.mnr <- function(object, ..., outcome = NULL) {
  coeff <- object@coefficients
  if (is.null(outcome)) {
    return(coeff)
  } else {
    choices <- unique(coeff$outcome)
    if (!(outcome %in% choices)) {
      stop(paste("Select outcome from among:", paste(choices, collapse = " ")))
    } else {
      out <- coeff[coeff$outcome == outcome, ]
      return(out)
    }
  }
}
########################
# Resid method.
########################

#' Extract Residuals from Multivariate Regression Model
#'
#' Returns the estimated residuals from a fitted \code{mnr} model.
#'
#' @param object A \code{mnr} object.
#' @param ... Unused.
#' @export
#' @return A numeric matrix of residuals.

residuals.mnr <- function(object, ...) {
  return(object@residuals)
}

########################
# Vcov method.
########################

#' Extract Covariance Matrix from Multivariate Regression Model
#'
#' Returns estimated covariance matrices from a fitted \code{mnr} model. Specify
#' "Regression" for the information matrix of the regression parameters. Specify
#' "Outcome" for the outcome covariance matrix.
#'
#' @param object A \code{mnr} object.
#' @param ... Unused.
#' @param type Either "Information" or "Outcome". Default is "Information".
#' @param inv Invert information matrix? Default is FALSE.
#' @export
#' @return A numeric matrix.

vcov.mnr <- function(object, ..., type = "Information", inv = FALSE) {
  if (!type %in% c("Information", "Outcome")) {
    stop("Select Information or Outcome.")
  }
  out <- if (type == "Outcome") {
    object@covariance
  } else {
    object@information
  }
  if (inv) {
    out <- MatInv(out)
  }
  return(out)
}
