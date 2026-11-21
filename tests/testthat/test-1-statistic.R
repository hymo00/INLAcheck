## v17 Steps 1-3: the pivot and the statistic.

test_that("M closed form = Laguerre recursion = raw moments = Monte Carlo", {
  set.seed(1)
  for (m in c(1, 2, 5, 12)) {
    B <- matrix(rnorm(m * m), m)
    C <- diag(m) - 0.25 * diag(runif(m), m) + 0.05 * (B + t(B)) / 2
    A <- diag(m) - C; b <- rnorm(m) * 0.6
    M1 <- M_bA(b, A)
    expect_lt(rel(M1, M_laguerre(b, A)), 1e-10)
    expect_lt(rel(M1, M_moments(b, A)), 1e-8)
    if (m <= 5) {
      ev <- eigen(C, symmetric = TRUE); R <- ev$vectors %*% (sqrt(ev$values) * t(ev$vectors))
      S <- sb_score(colSums((b + R %*% matrix(rnorm(1e6 * m), m))^2), m)
      expect_lt(abs(M1 - mean(S)), 4 * sd(S) / 1e3)
    }
  }
})

test_that("Haar average of the coordinatewise He4 score is 12/(m+2) S_m (prop:haar)", {
  set.seed(5)
  He4 <- function(z) z^4 - 6 * z^2 + 3
  for (m in c(2, 5)) {
    x <- rnorm(m) * 1.3; q <- sum(x^2)
    ## U x for Haar U is sqrt(q) times a uniform direction
    u <- matrix(rnorm(m * 4e5), m); u <- sweep(u, 2, sqrt(colSums(u^2)), "/")
    v <- colSums(He4(sqrt(q) * u))
    expect_lt(abs(mean(v) - 12 / (m + 2) * sb_score(q, m)), 4 * sd(v) / sqrt(4e5))
  }
  expect_equal(4 * sb_score(1.7^2, 1), He4(1.7))
})

test_that("factorization invariance (R3): any square root of Q_VV gives the same M", {
  set.seed(6)
  n <- 30; Q <- ar1(n, 0.6, 2); y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1); V <- 10:14; Qd <- as.matrix(Q); Sig <- solve(as.matrix(pr$Qpost[[1]]))
  Ms <- vapply(list(sym_isqrt(Qd[V, V]), solve(t(chol(Qd[V, V])))), function(H) {
    F <- Qd[, V] %*% t(H); M_bA(as.numeric(t(F) %*% pr$mu[[1]]), diag(5) - t(F) %*% Sig %*% F)
  }, 1)
  cr <- sb_block_core(pr, V)
  expect_lt(abs(Ms[1] - Ms[2]), 1e-10)
  expect_lt(abs(sb_M_node(cr$a, cr$d) - Ms[1]), 1e-10)
})

test_that("M closed form is cancellation-free near the null", {
  expect_lt(rel(sb_M_node(rep(1e-6, 40), rep(0, 40)), 40^2 * 1e-12 / 4 + 40 * 1e-12 / 2), 1e-10)
})

test_that("isotropic block: M = a^2 S_m(W) exactly; rho2 = a^4", {
  set.seed(2)
  for (a0 in c(0.3, 0.8)) {
    bb <- sqrt(a0) * rnorm(4); W <- sum(bb^2) / a0
    expect_lt(rel(M_bA(bb, a0 * diag(4)), a0^2 * sb_score(W, 4)), 1e-12)
  }
  expect_lt(rel(sb_rho2(rep(0.6, 3)), 0.6^4), 1e-12)
})

test_that("pivot X ~ N(0, I) a priori, proper and intrinsic", {
  set.seed(3)
  for (Q in list(ar1(60), rw1(60))) {
    V <- 20:24; X <- sym_isqrt(as.matrix(Q[V, V])) %*% draw_Qx(Q, 2e5)[V, ]
    expect_lt(max(abs(tcrossprod(X) / ncol(X) - diag(5))), 0.03)
    S <- sb_score(colSums(X^2), 5)
    expect_lt(abs(mean(S)), 4 * sd(S) / sqrt(2e5))
    expect_lt(rel(var(S), 17.5), 0.04)
  }
})

test_that("admissibility: interior window accepted; d < 1 detected under constraint", {
  suppressMessages(expect_true(sb_validate_blocks(list(3:6), prior_parts(rw1(10)))$ok))
  pr1 <- prior_parts(rw1(10), constr = matrix(1, 1, 10))
  suppressMessages(val <- sb_validate_blocks(list(5L), pr1))
  expect_false(val$ok)
  expect_true(any(grepl("d < 1", val$problems)))
})

test_that("constrained posterior: C matches dense kriging-corrected computation", {
  set.seed(4)
  n <- 40; Q <- rw1(n, 3); Acon <- matrix(1, 1, n); y <- cumsum(rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1, constr = Acon); V <- 15:18
  Sd <- solve(as.matrix(Q + Diagonal(n, 1)))
  Sc <- Sd - Sd %*% t(Acon) %*% solve(Acon %*% Sd %*% t(Acon), Acon %*% Sd)
  H <- sym_isqrt(as.matrix(Q[V, V])); Cd <- H %*% as.matrix(Q[V, ]) %*% Sc %*% as.matrix(Q[, V]) %*% H
  cr <- sb_block_core(pr, V, pivot = "marginal")
  expect_lt(max(abs(sort(eigen(cr$C, symmetric = TRUE)$values) -
                    sort(eigen(Cd, symmetric = TRUE)$values))), 1e-10)
})
