## INLA glue: triangle mirroring, constraint check, weights, contents alignment.

mock_fit <- function(Q, Qpost, mu, constr = NULL, triangle = c("full", "lower", "upper"),
                     K = 1L, contents = NULL) {
  triangle <- match.arg(triangle)
  store <- function(M) switch(triangle, full = as(M, "generalMatrix"),
                              lower = as(tril(M), "TsparseMatrix"),
                              upper = as(triu(M), "TsparseMatrix"))
  conf <- lapply(seq_len(K), function(k) list(
    Q = store(Qpost), Qprior = store(Q), mean = mu, improved.mean = mu + 0.1,
    log.posterior = -k, theta = k))
  cs <- if (!is.null(constr)) list(nc = nrow(constr), e = rep(0, nrow(constr)), A = constr)
  list(misc = list(configs = list(n = nrow(Q), config = conf, constr = cs, contents = contents)),
       .args = list(family = "gaussian"))
}

test_that("triangle mirroring", {
  Q <- ar1(10); Qp <- Q + Diagonal(10, 2)
  for (tri in c("full", "lower", "upper")) {
    pr <- inla.check.parts(mock_fit(Q, Qp, numeric(10), triangle = tri))
    expect_lt(max(abs(as.matrix(pr$Qprior[[1]]) - as.matrix(Q))), 1e-14)
    expect_lt(max(abs(as.matrix(pr$Qpost[[1]]) - as.matrix(Qp))), 1e-14)
  }
})

test_that("three-tier constraint check", {
  set.seed(50)
  n <- 12; Q <- rw1(n, 2); Qp <- Q + Diagonal(n, 1)
  A <- rbind(rep(1, n), c(rep(1, 6), rep(-1, 6)))
  y <- rnorm(n); S <- solve(as.matrix(Qp)); mu <- as.numeric(S %*% y)
  mu <- as.numeric(mu - S %*% t(A) %*% solve(A %*% S %*% t(A), A %*% mu))
  pr <- inla.check.parts(mock_fit(Q, Qp, mu, constr = A))
  expect_equal(pr$constr, A)
  ## Identifying constraint: Q A' = 0, mean kriging-corrected
  A1 <- matrix(1, 1, n); mu_u <- as.numeric(S %*% y)
  pr <- inla.check.parts(mock_fit(Q, Qp, mu_u, constr = A1))
  expect_lt(abs(sum(pr$mu[[1]])), 1e-10)
  expect_match(pr$inla_notes, "kriging-corrected")
  ## Non-identifying + bad mean: error
  expect_error(inla.check.parts(mock_fit(ar1(n), ar1(n) + Diagonal(n), rnorm(n), constr = A)),
               "do not satisfy")
  ## Near-satisfying: warning, not error
  mu_ok <- as.numeric(S %*% y)
  mu_ok <- mu_ok - S %*% t(A) %*% solve(A %*% S %*% t(A), A %*% mu_ok)
  mu_nudge <- as.numeric(mu_ok + 1e-5 * max(abs(mu_ok)))
  expect_warning(inla.check.parts(mock_fit(ar1(n), ar1(n) + Diagonal(n), mu_nudge, constr = A)),
                 "rounding violation")
})

test_that("default weights", {
  Q <- ar1(8); fit <- mock_fit(Q, Q + Diagonal(8), numeric(8), K = 3L)
  expect_equal(inla.check.parts(fit)$w, exp(-(1:3)) / sum(exp(-(1:3))))
  expect_equal(inla.check.parts(fit, weights = c(1, 2, 1))$w, c(.25, .5, .25))
})

test_that("contents alignment", {
  Q <- ar1(10)
  ct <- list(tag = c("Predictor", "f1", "f2"), start = c(1L, 21L, 26L), length = c(20L, 5L, 5L))
  pr <- inla.check.parts(mock_fit(Q, Q + Diagonal(10), numeric(10), contents = ct))
  expect_equal(inla.check.index(pr, "f2"), 6:10)
  expect_false(INLAcheck:::sb_validate_blocks(list(4:7), pr)$ok)
  expect_true(INLAcheck:::sb_validate_blocks(list(2:4), pr)$ok)
})
