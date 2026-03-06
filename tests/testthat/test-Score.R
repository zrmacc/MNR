# Tests for ScoreMNR and RScoreMNR.

test_that("ScoreMNR returns numeric vector with Score, df, p.", {
  set.seed(105)
  n <- 200
  X1 <- cbind(1, matrix(rnorm(3 * n), nrow = n))
  X2 <- cbind(1, matrix(rnorm(3 * n), nrow = n))
  X <- list(X1, X2)
  b <- list(c(0, 0, 0, 0), c(0, 0, 0, 0))
  S <- diag(2)
  Y <- RMNR(x = X, b = b, s = S)
  out <- ScoreMNR(
    y = Y,
    j = 1,
    x = X,
    fixed_cols = c(FALSE, FALSE, FALSE, TRUE),
    maxit = 15,
    eps = 1e-6,
    report = FALSE
  )
  expect_true(is.numeric(out))
  expect_equal(names(out), c("Score", "df", "p"))
  expect_equal(length(out), 3)
  expect_gte(out["p"], 0)
  expect_lte(out["p"], 1)
})

test_that("ScoreMNR rejects invalid L.", {
  set.seed(106)
  n <- 30
  X <- list(cbind(1, matrix(rnorm(3 * n), nrow = n)), cbind(1, rnorm(n)))
  b <- list(rep(0, 4), c(0, 0))
  Y <- RMNR(x = X, b = b, s = diag(2))
  expect_error(ScoreMNR(
    y = Y,
    j = 1,
    x = X,
    fixed_cols = c(TRUE, TRUE, TRUE, TRUE),
    report = FALSE
  ))
  expect_error(ScoreMNR(
    y = Y,
    j = 1,
    x = X,
    fixed_cols = c(FALSE, FALSE, FALSE, FALSE),
    report = FALSE
  ))
})

test_that("RScoreMNR returns p-values of length ncol(G).", {
  set.seed(107)
  n <- 100
  X <- list(cbind(1, rnorm(n)), cbind(1, rnorm(n)))
  b <- list(c(0, 0), c(0, 0))
  Y <- RMNR(x = X, b = b, s = diag(2))
  G <- matrix(rnorm(n * 5), n, 5)
  p <- RScoreMNR(
    y = Y,
    j = 1,
    g = G,
    x = X,
    maxit = 10,
    eps = 1e-6,
    report = FALSE
  )
  expect_true(is.numeric(p))
  expect_equal(length(p), 5)
  expect_true(all(p >= 0 & p <= 1))
})
