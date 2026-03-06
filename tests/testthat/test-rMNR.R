# Tests for RMNR data generation.

test_that("RMNR returns matrix with correct dimensions.", {
  set.seed(101)
  n <- 50
  k <- 3
  X1 <- cbind(1, matrix(rnorm(2 * n), nrow = n))
  X2 <- cbind(1, matrix(rnorm(3 * n), nrow = n))
  X3 <- cbind(1, matrix(rnorm(4 * n), nrow = n))
  X <- list(X1, X2, X3)
  b <- list(c(0, 0, 0), c(0, 0, 0, 0), c(0, 0, 0, 0, 0))
  S <- diag(k)
  Y <- RMNR(x = X, b = b, s = S)
  expect_true(is.matrix(Y))
  expect_equal(nrow(Y), n)
  expect_equal(ncol(Y), k)
  expect_true(is.numeric(Y))
})

test_that("RMNR rejects invalid inputs.", {
  set.seed(101)
  n <- 10
  X <- list(cbind(1, rnorm(n)))
  b <- list(c(0, 0))
  S <- diag(1)
  expect_error(RMNR(x = "not a list", b = b, s = S))
  expect_error(RMNR(x = X, b = "not a list", s = S))
  expect_error(RMNR(x = X, b = b, s = matrix(1:4, 2, 2)))
})
