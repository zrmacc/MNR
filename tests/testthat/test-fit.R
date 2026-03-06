# Tests for FitMNR and mnr class.

test_that("FitMNR returns mnr object and recovers parameters.", {
  set.seed(102)
  n <- 300
  X1 <- cbind(1, matrix(rnorm(2 * n), nrow = n))
  X2 <- cbind(1, matrix(rnorm(2 * n), nrow = n))
  X <- list(X1, X2)
  b <- list(c(-1, 0.5, -0.5), c(1, -0.3, 0.3))
  S <- matrix(0.3, 2, 2)
  diag(S) <- 1
  Y <- RMNR(x = X, b = b, s = S)
  M <- FitMNR(y = Y, x = X, maxit = 20, eps = 1e-6, report = FALSE)
  expect_s4_class(M, "mnr")
  expect_equal(dim(M@residuals), c(n, 2))
  expect_equal(dim(M@covariance), c(2, 2))
  expect_equal(nrow(M@coefficients), 6)
  coef_est <- M@coefficients$point
  coef_true <- unlist(b)
  expect_equal(coef_est, coef_true, tolerance = 0.2, ignore_attr = TRUE)
})

test_that("FitMNR rejects non-matrix Y.", {
  set.seed(103)
  n <- 20
  X <- list(cbind(1, rnorm(n)))
  Y <- rnorm(n)
  expect_error(FitMNR(y = Y, x = X, report = FALSE))
})

test_that("S3 methods work on mnr object.", {
  set.seed(104)
  n <- 50
  X <- list(cbind(1, rnorm(n)), cbind(1, rnorm(n)))
  b <- list(c(0, 0), c(0, 0))
  S <- diag(2)
  Y <- RMNR(x = X, b = b, s = S)
  M <- FitMNR(y = Y, x = X, report = FALSE)
  expect_error(coef(M), NA)
  expect_error(residuals(M), NA)
  expect_error(vcov(M), NA)
  expect_error(vcov(M, type = "Outcome"), NA)
  expect_error(invisible(capture.output(print(M))), NA)
  expect_true(is.data.frame(coef(M)))
  expect_equal(dim(residuals(M)), c(n, 2))
})
