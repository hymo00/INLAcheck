## v17 Steps 11-13: lift matrices and cluster identification.

setup_chain <- function() {
  set.seed(30)
  n <- 30; Q <- ar1(n, 0.6, 1.5); tau_e <- 0.8
  y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n) / sqrt(tau_e)
  list(n = n, Q = Q, Qd = as.matrix(Q), tau_e = tau_e, y = y, pr = gauss_parts(Q, y, tau_e))
}
GV_dense <- function(Qd, V) Qd[, V] %*% solve(Qd[V, V], Qd[V, ])

test_that("lift: log|Q(s)| = log|Q| - m log s, and the prior covariance changes only on V x V", {
  e <- setup_chain(); V <- 12:17; s <- 2.7
  Qs <- e$Qd + (1 / s - 1) * GV_dense(e$Qd, V)
  expect_lt(abs(determinant(Qs)$modulus - determinant(e$Qd)$modulus + 6 * log(s)), 1e-10)
  D <- solve(Qs) - solve(e$Qd)
  expect_lt(max(abs(D[-V, ])), 1e-12)
  expect_lt(max(abs(D[V, V] - (s - 1) * solve(e$Qd[V, V]))), 1e-12)
})

test_that(".sb_lift_matrices decomposition reproduces the lifted precision", {
  Rs <- rw1(12); G3 <- LGMdiag:::.sb_lift_matrices(Rs, 5:7); tau <- 2; s <- 1.7
  Gt <- as.matrix(Rs[, 5:7]) %*% solve(as.matrix(Rs[5:7, 5:7]), as.matrix(Rs[5:7, ]))
  expect_lt(max(abs(as.matrix(tau * (G3$C1 + G3$C2 / s)) -
                      (tau * as.matrix(Rs) + (1 / s - 1) * tau * Gt))), 1e-12)
})

test_that("degeneracy: refitting a block's own scale under pi(s) ~ 1/s gives E[S_m(Q/s)] = 0", {
  set.seed(31)
  res <- vapply(c(1, 6, 40), function(q0) {
    s <- 1 / rgamma(2e6, shape = 6 / 2, rate = q0 / 2)
    mean(sb_score(q0 / s, 6))
  }, 1)
  expect_true(all(abs(res) < 0.02))
})

## ---- constrained (intrinsic) models: the conditional construction ----------

setup_rw1c <- function() {
  set.seed(161026)
  n <- 8L; Q <- 2 * crossprod(diff(Diagonal(n))); Acon <- matrix(1, 1, n)
  E <- qr.Q(qr(t(Acon)), complete = TRUE)[, 2:n, drop = FALSE]
  te <- 4; y <- sin(seq_len(n) / 2) + rnorm(n) / 4
  P <- as.matrix(Q + Diagonal(n, te))
  Sp <- E %*% solve(crossprod(E, P %*% E)) %*% t(E)
  mu <- as.numeric(Sp %*% (te * y))
  list(n = n, Q = Q, Qd = as.matrix(Q), Acon = Acon, E = E, te = te, y = y, Sp = Sp, mu = mu,
       Sd = E %*% solve(crossprod(E, as.matrix(Q) %*% E)) %*% t(E),
       pr = sb_fit_parts(list(Q), list(Q + Diagonal(n, te)), list(mu), 1,
                         constr = Acon, likelihood = "gaussian"))
}

test_that("conditional pivot: identity covariance, independent of the exterior, d = |V| - rank", {
  e <- setup_rw1c(); V <- 3:5
  T <- sb_pivot_map(e$Q[V, V], V, e$Acon, "conditional")$T
  F <- e$Qd[, V] %*% t(T)
  expect_lt(max(abs(t(F) %*% e$Sd %*% F - diag(2))), 1e-8)
  expect_lt(max(abs(t(F) %*% e$Sd[, -V])), 1e-8)
  expect_error(sb_pivot_map(e$Q[3, 3], 3, e$Acon, "conditional"), "no free direction")
  expect_equal(sb_pivot_map(e$Q, seq_len(e$n), e$Acon, "conditional")$d, e$n - 1L)
  cr <- sb_block_core(e$pr, V, pivot = "conditional")
  expect_equal(c(cr$m, cr$size), c(2L, 3L))
  expect_lt(max(abs(cr$b - as.numeric(t(F) %*% e$mu))), 1e-8)
  expect_lt(max(abs(cr$C - t(F) %*% e$Sp %*% F)), 1e-8)
})

test_that("marginal pivot is refused for non-identifying constraints", {
  Q <- ar1(10); A <- matrix(1, 1, 10)
  mu <- numeric(10)
  pr <- sb_fit_parts(list(Q), list(Q + Diagonal(10)), list(mu), 1, constr = A)
  expect_error(strain_test(pr, list(3:5), control = sb_control(pivot = "marginal")), "identifying")
  expect_equal(strain_test(pr, list(3:5))$pivot, "conditional")
})

## ---- cluster identification in strain_test ----------------------------------

test_that("planted shock: cluster flagged as refit candidate", {
  set.seed(40)
  n <- 200; Q <- ar1(n, 0.8, 2); x <- backsolve(chol(as.matrix(Q)), rnorm(n))
  x[101:104] <- x[101:104] + c(3, -3, 3, -3)
  pr <- gauss_parts(Q, x + rnorm(n) * 0.5, 4)
  blocks <- test_windows(1:n, 4)
  res <- strain_test(pr, blocks)
  expect_true(any(res$table$flagged))
  cl <- res$clusters
  expect_true(nrow(cl) > 0)
  expect_true(all(cl$refit_candidate))
})

test_that("null example: no flagged clusters", {
  set.seed(50)
  n <- 100; Q <- ar1(n, 0.7, 2)
  x <- backsolve(chol(as.matrix(Q)), rnorm(n))
  pr <- gauss_parts(Q, x + rnorm(n), 1)
  blocks <- test_windows(1:n, 4)
  res <- strain_test(pr, blocks)
  expect_equal(nrow(res$clusters), 0L)
})

test_that("per-block diagnostic numbers present in table", {
  set.seed(40)
  n <- 200; Q <- ar1(n, 0.8, 2); x <- backsolve(chol(as.matrix(Q)), rnorm(n))
  x[101:104] <- x[101:104] + c(3, -3, 3, -3)
  pr <- gauss_parts(Q, x + rnorm(n) * 0.5, 4)
  blocks <- test_windows(1:n, 4)
  res <- strain_test(pr, blocks)
  tab <- res$table
  expect_true("M" %in% names(tab))
  expect_true("kappa_hat" %in% names(tab))
  expect_true("rho2" %in% names(tab))
  expect_true("p_cert" %in% names(tab))
  expect_true("logBF" %in% names(tab))
  expect_true("flagged" %in% names(tab))
  expect_true("cluster" %in% names(tab))
  cl <- res$clusters
  expect_true("refit_candidate" %in% names(cl))
  expect_true("BF" %in% names(cl))
  expect_true("kappa_hat" %in% names(cl))
})
