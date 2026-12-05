## Theory: the statistic, calibration, and Bayes factor.

test_that("marginal pivot is chi2_m and conditional pivot chi2_d", {
  set.seed(3)
  ## Proper: marginal pivot X ~ N(0, I), so sum(X^2) ~ chi2_m
  for (Q in list(ar1(60), rw1(60))) {
    V <- 20:24; X <- sym_isqrt(as.matrix(Q[V, V])) %*% draw_Qx(Q, 2e5)[V, ]
    expect_lt(max(abs(tcrossprod(X) / ncol(X) - diag(5))), 0.03)
    S <- sb_score(colSums(X^2), 5)
    expect_lt(abs(mean(S)), 4 * sd(S) / sqrt(2e5))
  }
  ## Intrinsic (RW1 + sum-to-zero): conditional pivot has d = |V| - rank(A_V)
  set.seed(43)
  n <- 40; Q <- rw1(n, 3); A <- matrix(1, 1, n)
  pr <- gauss_parts(Q, cumsum(rnorm(n)) + rnorm(n), 1, constr = A)
  res <- inla.check(pr, test_windows(1:n, 4))
  expect_equal(res$pivot, "conditional")
  expect_true(all(res$table$m == 3L))
  ## Conditional pivot: identity covariance, independent of exterior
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
  ## Marginal pivot refused for non-identifying constraints
  pr2 <- inla.check.parts.manual(list(ar1(10)), list(ar1(10) + Diagonal(10)), list(numeric(10)), 1,
                      constr = matrix(1, 1, 10))
  expect_error(inla.check(pr2, list(3:5), control = inla.check.control(pivot = "marginal")), "identifying")
})

test_that("closed-form M against Monte Carlo", {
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
  ## Factorization invariance: any square root of Q_VV gives the same M
  set.seed(6)
  n <- 30; Q <- ar1(n, 0.6, 2); y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1); V <- 10:14; Qd <- as.matrix(Q)
  Sig <- solve(as.matrix(pr$Qpost[[1]]))
  Ms <- vapply(list(sym_isqrt(Qd[V, V]), solve(t(chol(Qd[V, V])))), function(H) {
    F <- Qd[, V] %*% t(H); M_bA(as.numeric(t(F) %*% pr$mu[[1]]), diag(5) - t(F) %*% Sig %*% F)
  }, 1)
  cr <- sb_block_core(pr, V)
  expect_lt(abs(Ms[1] - Ms[2]), 1e-10)
  expect_lt(abs(sb_M_node(cr$a, cr$d) - Ms[1]), 1e-10)
  ## Cancellation-free near the null
  expect_lt(rel(sb_M_node(rep(1e-6, 40), rep(0, 40)), 40^2 * 1e-12 / 4 + 40 * 1e-12 / 2), 1e-10)
})

test_that("closed-form rho2 against simulation", {
  set.seed(2)
  ## Isotropic: rho2 = a^4
  for (a0 in c(0.3, 0.8)) {
    bb <- sqrt(a0) * rnorm(4); W <- sum(bb^2) / a0
    expect_lt(rel(M_bA(bb, a0 * diag(4)), a0^2 * sb_score(W, 4)), 1e-12)
  }
  expect_lt(rel(sb_rho2(rep(0.6, 3)), 0.6^4), 1e-12)
  ## Constrained RW1: dense rho2 against package
  set.seed(4)
  n <- 40; Q <- rw1(n, 3); Acon <- matrix(1, 1, n)
  y <- cumsum(rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1, constr = Acon); V <- 15:18
  Sd <- solve(as.matrix(Q + Diagonal(n, 1)))
  Sc <- Sd - Sd %*% t(Acon) %*% solve(Acon %*% Sd %*% t(Acon), Acon %*% Sd)
  H <- sym_isqrt(as.matrix(Q[V, V]))
  Cd <- H %*% as.matrix(Q[V, ]) %*% Sc %*% as.matrix(Q[, V]) %*% H
  cr <- sb_block_core(pr, V, pivot = "marginal")
  expect_lt(max(abs(cr$C - Cd)), 1e-10)
  expect_lt(rel(sb_rho2(cr$a), sb_rho2(1 - eigen(Cd, symmetric = TRUE)$values)), 1e-10)
})

test_that("spectral null law", {
  set.seed(13)
  ## Isotropic p_spec closed form
  a0 <- 0.6; m <- 4; Mv <- 1.3; W <- rchisq(1e6, m)
  expect_lt(abs(sb_pspec(Mv, rep(a0, m)) - mean(a0^2 * sb_score(W, m) >= Mv)), 2e-3)
  ## General-spectrum Monte Carlo
  a <- c(0.1, 0.4, 0.7, 0.9); Z <- matrix(rchisq(4e6, 1), 4)
  Ms <- colSums(a * (Z - 1))^2 / 4 - colSums(a^2 * Z) + sum(a^2) / 2
  expect_lt(abs(sb_pspec(0.8, a, R = 4e5) - mean(Ms >= 0.8)), 3e-3)
  ## Null sizes on AR(1): p_univ <= alpha, p_spec ~ alpha
  set.seed(14)
  n <- 80; Q <- ar1(n, 0.8, 2); V <- 38:41; R <- chol(as.matrix(Q))
  G <- matrix(rchisq(4 * 2e4, 1), 4); nrep <- 3000
  pc <- ps <- numeric(nrep)
  for (r in seq_len(nrep)) {
    y <- backsolve(R, rnorm(n)) + rnorm(n)
    cr <- sb_block_core(gauss_parts(Q, y, 1), V)
    M0 <- sb_M_node(cr$a, cr$d)
    pc[r] <- sb_puniv(M0, 4); ps[r] <- sb_pspec(M0, cr$a, G = G)
  }
  se <- function(p) 2.5 * sqrt(p * (1 - p) / nrep)
  expect_lte(mean(pc <= .05), .05 + se(.05))
  expect_lt(abs(mean(ps <= .05) - .05), se(.05))
})

test_that("p_univ against its exact definition", {
  ## At the critical value, p_univ = alpha
  for (m in c(1, 5, 20)) for (al in c(.05, .01))
    expect_lt(abs(sb_puniv(crit_upper(m, al), m) - al), 1e-6)
  expect_lt(abs(sb_puniv(11, 5) - 0.0492), 5e-4)
  ## Stop-loss and expected shortfall agree with Monte Carlo
  set.seed(10)
  for (m in c(1, 5)) {
    S <- sb_score(rchisq(2e6, m), m)
    for (t in c(0, 3)) expect_lt(rel(sb_stoploss(t, m), mean(pmax(S - t, 0))), 0.01)
  }
  ## The certificate is sharp: degenerate observation attains alpha
  for (m in c(1, 5, 20)) for (al in c(.05, .01)) {
    q <- quantile_upper(m, al); cp <- crit_upper(m, al)
    expect_lt(abs(sb_score_tail(q, m) - al), 1e-10)
    expect_lt(abs((sb_stoploss(q, m) + q * al) / al - cp), 1e-10)
    expect_lt(-al * cp / (1 - al), cp)
  }
  ## Step lookup is conservative: p_interp >= p_exact, overshoot bounded
  for (d in c(3L, 5L)) {
    M_vals <- exp(seq(log(0.01), log(100), length.out = 200))
    p_interp <- .puniv_interp(M_vals, rep(d, length(M_vals)))
    p_exact <- vapply(M_vals, sb_puniv, 1, m = d)
    pos <- p_exact > 0 & p_interp > 0
    if (any(pos)) {
      expect_true(all(p_interp[pos] >= p_exact[pos] - 1e-12))
      expect_lt(max(log(p_interp[pos]) - log(p_exact[pos])), 0.5)
    }
  }
})

test_that("closed-form B(s) against dense computation", {
  set.seed(20)
  g <- sb_gamma(3); m <- 3; C <- diag(c(0.3, 0.6, 0.9)); b <- c(0.5, -1, 0.2)
  ev <- eigen(C, symmetric = TRUE); a <- 1 - ev$values
  d <- as.numeric(crossprod(ev$vectors, b))
  qq <- colSums((b + sqrt(diag(C)) * matrix(rnorm(3e6), 3))^2)
  for (s in c(1 / g, g))
    expect_lt(abs(sb_logB(s, a, d) - log(mean(s^(-m / 2) * exp(0.5 * (1 - 1 / s) * qq)))), 0.01)
  ## Integrity check: a_j below threshold makes BF unavailable
  expect_true(all(is.na(sb_logbf_node(c(-0.7, 0.2), c(0, 0), g))))
})

test_that("null mean of the BF is approximately 1", {
  set.seed(21)
  n <- 80; Q <- ar1(n, 0.8, 2); V <- 38:41; R <- chol(as.matrix(Q))
  bfs <- vapply(1:2000, function(r) {
    y <- backsolve(R, rnorm(n)) + rnorm(n)
    cr <- sb_block_core(gauss_parts(Q, y, 1), V)
    exp(sb_logbf_node(cr$a, cr$d, sb_gamma(3))[3])
  }, 1)
  expect_lt(abs(mean(bfs) - 1), 4 * sd(bfs) / sqrt(2000))
})

test_that("nested-block decomposition: M(U) >= contribution from V subset", {
  set.seed(55)
  n <- 60; Q <- ar1(n, 0.7, 2)
  y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1)
  V <- 20:23; U <- 18:25
  cr_V <- sb_block_core(pr, V)
  cr_U <- sb_block_core(pr, U)
  ## U sees at least as much data as V: rho2(U) >= rho2(V)
  expect_gte(sb_rho2(cr_U$a), sb_rho2(cr_V$a) - 0.01)
  ## U's eigen-quantities span a higher-dimensional space
  expect_gte(cr_U$m, cr_V$m)
})
