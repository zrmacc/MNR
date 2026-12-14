test_that("different designs give consistent residuals and stationary scores", {
  set.seed(9)
  z <- rnorm(200)
  e <- rnorm(200)
  x <- list(cbind(1, z), cbind(1, rnorm(200)))
  y <- cbind(z + e, 0.6 * e + rnorm(200))
  a <- FitMNRCpp(y, x, maxit = 100L, eps = 1e-12)
  score <- a$E %*% solve(a$S)
  expect_true(is.finite(ScoreMNR(y[, 1, drop = FALSE], x = x[1], fixed_cols = c(FALSE, TRUE))["p"]))
  for (j in 1:2) {
    expect_equal(as.vector(y[, j] - x[[j]] %*% a$b[[j]]), a$E[, j])
    expect_lt(max(abs(crossprod(x[[j]], score[, j]))), 1e-4)
  }
})
