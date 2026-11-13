## v17 Step 7: the reciprocal-mixture Bayes factor.

test_that("gamma: phi^2 at kappa = 3, and kappa roundtrip", {
  expect_lt(abs(hb_gamma(3) - (3 + sqrt(5)) / 2), 1e-12)
  expect_lt(abs(3 * (hb_gamma(6) - 1)^2 / hb_gamma(6) - 6), 1e-10)
})

test_that("log B(s) closed form matches Monte Carlo of E[h_s(Q) | Y]", {
  set.seed(20)
  g <- hb_gamma(3); m <- 3; C <- diag(c(0.3, 0.6, 0.9)); b <- c(0.5, -1, 0.2)
  ev <- eigen(C, symmetric = TRUE); a <- 1 - ev$values; d <- as.numeric(crossprod(ev$vectors, b))
  qq <- colSums((b + sqrt(diag(C)) * matrix(rnorm(3e6), 3))^2)
  for (s in c(1 / g, g))
    expect_lt(abs(hb_logB(s, a, d) - log(mean(s^(-m / 2) * exp(0.5 * (1 - 1 / s) * qq)))), 0.01)
})

test_that("integrity check: a_j below -1/(gamma - 1) makes the BF unavailable", {
  expect_true(all(is.na(hb_logbf_node(c(-0.7, 0.2), c(0, 0), hb_gamma(3)))))
})

test_that("the BF is an e-value: null mean 1", {
  set.seed(21)
  n <- 80; Q <- ar1(n, 0.8, 2); V <- 38:41; R <- chol(as.matrix(Q))
  bfs <- vapply(1:2000, function(r) {
    y <- backsolve(R, rnorm(n)) + rnorm(n)
    cr <- hb_block_core(gauss_parts(Q, y, 1), V)
    exp(hb_logbf_node(cr$a, cr$d, hb_gamma(3))[3])
  }, 1)
  expect_lt(abs(mean(bfs) - 1), 4 * sd(bfs) / sqrt(2000))
})
