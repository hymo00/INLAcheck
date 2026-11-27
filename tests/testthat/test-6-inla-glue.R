## The INLA glue against a mock `fit` object that reproduces the storage
## ambiguities the real one may have. (A real-INLA regression test is still
## needed: see README.)

mock_fit <- function(Q, Qpost, mu, constr = NULL, triangle = c("full", "lower", "upper"),
                     K = 1L, contents = NULL) {
  triangle <- match.arg(triangle)
  store <- function(M) switch(triangle, full = as(M, "generalMatrix"),
                              lower = as(tril(M), "TsparseMatrix"), upper = as(triu(M), "TsparseMatrix"))
  conf <- lapply(seq_len(K), function(k) list(
    Q = store(Qpost), Qprior = store(Q), mean = mu, improved.mean = mu + 0.1,
    log.posterior = -k, theta = k))
  cs <- if (!is.null(constr)) list(nc = nrow(constr), e = rep(0, nrow(constr)), A = constr)
  list(misc = list(configs = list(n = nrow(Q), config = conf, constr = cs, contents = contents)),
       .args = list(family = "gaussian"))
}

test_that("one-triangle storage is mirrored, never halved", {
  Q <- ar1(10); Qp <- Q + Diagonal(10, 2)
  for (tri in c("full", "lower", "upper")) {
    pr <- sb_from_inla(mock_fit(Q, Qp, numeric(10), triangle = tri))
    expect_lt(max(abs(as.matrix(pr$Qprior[[1]]) - as.matrix(Q))), 1e-14)
    expect_lt(max(abs(as.matrix(pr$Qpost[[1]]) - as.matrix(Qp))), 1e-14)
  }
})

test_that("the Gaussian-approximation mean is used by default", {
  Q <- ar1(10); mu <- rnorm(10)
  expect_equal(sb_from_inla(mock_fit(Q, Q + Diagonal(10), mu))$mu[[1]], mu)
  expect_equal(sb_from_inla(mock_fit(Q, Q + Diagonal(10), mu), mean = "improved.mean")$mu[[1]], mu + 0.1)
})

test_that("constraint is verified from the fit", {
  set.seed(50)
  n <- 12; Q <- rw1(n, 2); Qp <- Q + Diagonal(n, 1)
  A <- rbind(rep(1, n), c(rep(1, 6), rep(-1, 6)))
  y <- rnorm(n); S <- solve(as.matrix(Qp)); mu <- as.numeric(S %*% y)
  mu <- as.numeric(mu - S %*% t(A) %*% solve(A %*% S %*% t(A), A %*% mu))
  pr <- sb_from_inla(mock_fit(Q, Qp, mu, constr = A))
  expect_equal(pr$constr, A)
  ## unconstrained mean, identifying constraint: Q A' = 0, mean corrected
  A1 <- matrix(1, 1, n); mu_u <- as.numeric(S %*% y)
  pr <- sb_from_inla(mock_fit(Q, Qp, mu_u, constr = A1))
  expect_lt(abs(sum(pr$mu[[1]])), 1e-10)
  expect_match(pr$inla_notes, "kriging-corrected")
  ## posterior mean doesn't satisfy constraint and it's not identifying: error
  expect_error(sb_from_inla(mock_fit(ar1(n), ar1(n) + Diagonal(n), rnorm(n), constr = A)),
               "do not satisfy")
  ## middle tier: mean nearly satisfies constraint (relative ~1e-5) -> warning, not error
  mu_ok <- as.numeric(S %*% y)
  mu_ok <- mu_ok - S %*% t(A) %*% solve(A %*% S %*% t(A), A %*% mu_ok)
  mu_nudge <- as.numeric(mu_ok + 1e-5 * max(abs(mu_ok)))
  expect_warning(sb_from_inla(mock_fit(ar1(n), ar1(n) + Diagonal(n), mu_nudge, constr = A)),
                 "rounding violation")
})

test_that("weights default to exp(log.posterior) and can be overridden", {
  Q <- ar1(8); fit <- mock_fit(Q, Q + Diagonal(8), numeric(8), K = 3L)
  expect_equal(sb_from_inla(fit)$w, exp(-(1:3)) / sum(exp(-(1:3))))
  expect_equal(sb_from_inla(fit, weights = c(1, 2, 1))$w, c(.25, .5, .25))
})

test_that("contents are aligned with the latent index space", {
  Q <- ar1(10)
  ct <- list(tag = c("Predictor", "f1", "f2"), start = c(1L, 21L, 26L), length = c(20L, 5L, 5L))
  pr <- sb_from_inla(mock_fit(Q, Q + Diagonal(10), numeric(10), contents = ct))
  expect_equal(sb_component_index(pr, "f2"), 6:10)
  expect_false(LGMdiag:::sb_validate_blocks(list(4:7), pr)$ok)            # straddles f1 / f2
  expect_true(LGMdiag:::sb_validate_blocks(list(2:4), pr)$ok)
})

