## Adaptive route selection: auto vs prior give identical M, rho2, logBF.

run_both <- function(parts, blocks, ...) {
  ctrl_auto  <- inla.check.control(route_mode = "auto", ...)
  ctrl_prior <- inla.check.control(route_mode = "prior", ...)
  res_auto   <- inla.check(parts, blocks, control = ctrl_auto)
  res_prior  <- inla.check(parts, blocks, control = ctrl_prior)
  list(auto = res_auto, prior = res_prior)
}

test_that("model 1: RW1 Poisson sum-to-zero", {
  set.seed(201)
  n <- 60
  Q <- rw1(n, tau = 5)
  Acon <- matrix(1, 1, n)
  tau_e <- 2
  Qp <- Q + Diagonal(n, tau_e)
  mu <- as.numeric(solve(Qp, tau_e * rnorm(n)))
  S <- solve(as.matrix(Qp))
  mu <- mu - S %*% t(Acon) %*% solve(Acon %*% S %*% t(Acon), Acon %*% mu)
  pr <- inla.check.parts.manual(list(Q), list(Qp), list(mu), 1,
                                 constr = Acon, likelihood = "poisson")
  blocks <- test_windows(1:n, 4)
  r <- run_both(pr, blocks)
  expect_equal(r$auto$table$M, r$prior$table$M, tolerance = 1e-10)
  expect_equal(r$auto$table$rho2, r$prior$table$rho2, tolerance = 1e-10)
  expect_equal(r$auto$table$logBF, r$prior$table$logBF, tolerance = 1e-10)
})

test_that("model 2: Besag grid (intrinsic)", {
  set.seed(202)
  nr <- 6; nc <- 6; n <- nr * nc
  idx <- matrix(1:n, nr, nc)
  ii <- jj <- integer(0)
  for (r in 1:nr) for (c in 1:nc) {
    me <- idx[r, c]
    if (r < nr) { ii <- c(ii, me); jj <- c(jj, idx[r + 1, c]) }
    if (c < nc) { ii <- c(ii, me); jj <- c(jj, idx[r, c + 1]) }
  }
  W <- sparseMatrix(i = c(ii, jj), j = c(jj, ii), x = 1, dims = c(n, n))
  Q <- Diagonal(n, Matrix::rowSums(W)) - W
  Acon <- matrix(1, 1, n)
  tau_e <- 3
  Qp <- Q + Diagonal(n, tau_e)
  mu <- as.numeric(solve(Qp, tau_e * rnorm(n)))
  S <- solve(as.matrix(Qp))
  mu <- mu - S %*% t(Acon) %*% solve(Acon %*% S %*% t(Acon), Acon %*% mu)
  pr <- inla.check.parts.manual(list(Q), list(Qp), list(mu), 1,
                                 constr = Acon, likelihood = "gaussian")
  blocks <- test_windows(1:n, 4)
  r <- run_both(pr, blocks)
  expect_equal(r$auto$table$M, r$prior$table$M, tolerance = 1e-10)
  expect_equal(r$auto$table$rho2, r$prior$table$rho2, tolerance = 1e-10)
  expect_equal(r$auto$table$logBF, r$prior$table$logBF, tolerance = 1e-10)
})

test_that("model 3: intercept + iid + rw1 (block diagonal)", {
  set.seed(203)
  n1 <- 1; n2 <- 30; n3 <- 30; n <- n1 + n2 + n3
  Q1 <- Diagonal(n1, 0.001)
  Q2 <- Diagonal(n2, 2)
  Q3 <- rw1(n3, tau = 5)
  Q <- bdiag(Q1, Q2, Q3)
  tau_e <- 1
  Qp <- Q + Diagonal(n, tau_e)
  mu <- as.numeric(solve(Qp, tau_e * rnorm(n)))
  pr <- inla.check.parts.manual(list(Q), list(Qp), list(mu), 1, likelihood = "gaussian")
  blocks <- c(test_windows((n1 + 1):(n1 + n2), 5),
              test_windows((n1 + n2 + 1):n, 5))
  r <- run_both(pr, blocks)
  expect_equal(r$auto$table$M, r$prior$table$M, tolerance = 1e-10)
  expect_equal(r$auto$table$rho2, r$prior$table$rho2, tolerance = 1e-10)
  expect_equal(r$auto$table$logBF, r$prior$table$logBF, tolerance = 1e-10)
})

test_that("model 4: AR1 with sparse observation (many route-none blocks)", {
  set.seed(204)
  n <- 80
  Q <- ar1(n, 0.9, 3)
  obs <- sort(sample(n, 20))
  D_diag <- rep(0, n); D_diag[obs] <- 2
  Qp <- Q + Diagonal(n, D_diag)
  mu <- as.numeric(solve(Qp, D_diag * rnorm(n)))
  pr <- inla.check.parts.manual(list(Q), list(Qp), list(mu), 1, likelihood = "poisson")
  blocks <- test_windows(1:n, 4)
  r <- run_both(pr, blocks)
  expect_equal(r$auto$table$M, r$prior$table$M, tolerance = 1e-10)
  expect_equal(r$auto$table$rho2, r$prior$table$rho2, tolerance = 1e-10)
  expect_equal(r$auto$table$logBF, r$prior$table$logBF, tolerance = 1e-10)
})

test_that("model 5: RW2 with marginal pivot + identifying constraints", {
  set.seed(205)
  n <- 50
  D2 <- diff(diff(Diagonal(n)))
  Q <- 4 * crossprod(D2)
  Acon <- rbind(rep(1, n), 1:n)
  tau_e <- 2
  Qp <- Q + Diagonal(n, tau_e)
  mu <- as.numeric(solve(Qp, tau_e * rnorm(n)))
  S <- solve(as.matrix(Qp))
  mu <- mu - S %*% t(Acon) %*% solve(Acon %*% S %*% t(Acon), Acon %*% mu)
  pr <- inla.check.parts.manual(list(Q), list(Qp), list(mu), 1,
                                 constr = Acon, likelihood = "gaussian")
  blocks <- test_windows(1:n, 5)
  ctrl_auto  <- inla.check.control(pivot = "marginal", route_mode = "auto")
  ctrl_prior <- inla.check.control(pivot = "marginal", route_mode = "prior")
  res_auto  <- inla.check(pr, blocks, control = ctrl_auto)
  res_prior <- inla.check(pr, blocks, control = ctrl_prior)
  ## Schur route + marginal constraint correction adds extra arithmetic;
  ## ~1e-8 difference from different floating-point paths is expected.
  expect_equal(res_auto$table$M, res_prior$table$M, tolerance = 1e-6)
  expect_equal(res_auto$table$rho2, res_prior$table$rho2, tolerance = 1e-6)
  expect_equal(res_auto$table$logBF, res_prior$table$logBF, tolerance = 1e-6)
})
