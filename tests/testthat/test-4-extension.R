## v17 Steps 11-13: lift, tilt, handoff -- all against dense brute force.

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

test_that("conjugate tilt: means, covariances and log B(s) are exact (Gaussian likelihood)", {
  e <- setup_chain(); V <- 12:17; s <- 2.7
  Qs <- e$Qd + (1 / s - 1) * GV_dense(e$Qd, V); Ps <- Qs + e$tau_e * diag(e$n)
  st <- sb_stack(e$pr, list(V), 1); tl <- sb_tilt(st, s)
  mu_t <- e$pr$mu[[1]] - as.numeric(st$W %*% (tl$Xi %*% st$b))
  Sg <- solve(as.matrix(e$Q + Diagonal(e$n, e$tau_e))) - st$W %*% tl$Xi %*% t(st$W)
  expect_lt(max(abs(mu_t - solve(Ps, e$tau_e * e$y))), 1e-12)
  expect_lt(max(abs(Sg - solve(Ps))), 1e-12)
  expect_lt(abs(tl$logB - (lml_dense(Qs, e$y, e$tau_e) - lml_dense(e$Qd, e$y, e$tau_e))), 1e-10)
  cr <- sb_block_core(e$pr, V)
  expect_lt(abs(tl$logB - sb_logB(s, cr$a, cr$d)), 1e-10)
})

test_that("joint tilt of two non-adjacent blocks is exact", {
  e <- setup_chain(); V <- 12:17; V2 <- 3:6; s2 <- c(0.5, 2)
  Qs2 <- e$Qd + (1 / s2[1] - 1) * GV_dense(e$Qd, V) + (1 / s2[2] - 1) * GV_dense(e$Qd, V2)
  st <- sb_stack(e$pr, list(V, V2), 1); tl <- sb_tilt(st, s2)
  expect_lt(abs(tl$logB - (lml_dense(Qs2, e$y, e$tau_e) - lml_dense(e$Qd, e$y, e$tau_e))), 1e-10)
  mu2 <- e$pr$mu[[1]] - as.numeric(st$W %*% (tl$Xi %*% st$b))
  expect_lt(max(abs(mu2 - solve(Qs2 + e$tau_e * diag(e$n), e$tau_e * e$y))), 1e-12)
})

test_that("adjacent blocks are merged before tilting", {
  e <- setup_chain()
  ex <- sb_extend(e$pr, list(10:12, 13:15, 25:27))
  expect_equal(ex$blocks, list(10:15, 25:27))
})

test_that("handoff: P(H1|Y) formula, extended marginals and sub-blocks match dense model average", {
  e <- setup_chain(); V <- 12:17; U <- 12:14
  cr <- sb_block_core(e$pr, V); BF <- exp(sb_logbf_node(cr$a, cr$d, sb_gamma(3))[3])
  ex <- sb_extend(e$pr, list(V), pi1 = 0.5, report_idx = V, subblocks = list(U))
  expect_lt(abs(ex$P_H1 - BF / (1 + BF)), 1e-12)
  ## refit-free log B per atom, for Delta_s (eq:Delta)
  expect_lt(max(abs(ex$logB - vapply(ex$atoms, sb_logB, 1, a = cr$a, d = cr$d))), 1e-10)
  expect_equal(sb_delta_s(ex$logB[3], 0, ex$logB[3])$Delta, 0)
  g <- sb_gamma(3); atoms <- c(1 / g, 1, g); f <- c(0.5 * g / (g + 1), 0.5, 0.5 / (g + 1))
  GV <- GV_dense(e$Qd, V); lw <- mu_m <- v_m <- Mu <- numeric(0); mu_m <- v_m <- list()
  for (r in 1:3) {
    Qr <- e$Qd + (1 / atoms[r] - 1) * GV; Pr <- Qr + e$tau_e * diag(e$n)
    mr <- solve(Pr, e$tau_e * e$y); Sr <- solve(Pr)
    lw[r] <- log(f[r]) + lml_dense(Qr, e$y, e$tau_e) - lml_dense(e$Qd, e$y, e$tau_e)
    mu_m[[r]] <- mr[V]; v_m[[r]] <- diag(Sr)[V]
    HU <- sym_isqrt(Qr[U, U])                       # sub-block pivot under Q(s)
    bU <- HU %*% (Qr %*% mr)[U]; CU <- HU %*% Qr[U, ] %*% Sr %*% Qr[, U] %*% HU
    Mu[r] <- M_bA(as.numeric(bU), diag(3) - CU)
  }
  wr <- exp(lw - logsumexp(lw))
  mm <- Reduce(`+`, Map(`*`, wr, mu_m))
  vv <- Reduce(`+`, Map(function(w, v, m) w * (v + m^2), wr, v_m, mu_m)) - mm^2
  expect_lt(max(abs(ex$marginals$mean_ext - mm)), 1e-10)
  expect_lt(max(abs(ex$marginals$sd_ext - sqrt(vv))), 1e-10)
  expect_lt(abs(ex$subblocks$M_ext - sum(wr * Mu)), 1e-10)
})

test_that("degeneracy: refitting a block's own scale under pi(s) ~ 1/s gives E[S_m(Q/s)] = 0", {
  set.seed(31)
  ## posterior of s given Q = q0 is inverse-gamma(m/2, q0/2)  (prop:degenerate i)
  res <- vapply(c(1, 6, 40), function(q0) {
    s <- 1 / rgamma(2e6, shape = 6 / 2, rate = q0 / 2)
    mean(sb_score(q0 / s, 6))
  }, 1)
  expect_true(all(abs(res) < 0.02))
})

test_that("generic3 decomposition reproduces the lifted precision", {
  Rs <- rw1(12); G3 <- sb_generic3(Rs, 5:7); tau <- 2; s <- 1.7
  Gt <- as.matrix(Rs[, 5:7]) %*% solve(as.matrix(Rs[5:7, 5:7]), as.matrix(Rs[5:7, ]))
  expect_lt(max(abs(as.matrix(tau * (G3$C1 + G3$C2 / s)) -
                      (tau * as.matrix(Rs) + (1 / s - 1) * tau * Gt))), 1e-12)
})

## ---- constrained (intrinsic) models: the conditional construction ----------

setup_rw1c <- function() {
  set.seed(161026)
  n <- 8L; Q <- 2 * crossprod(diff(Diagonal(n))); Acon <- matrix(1, 1, n)
  E <- qr.Q(qr(t(Acon)), complete = TRUE)[, 2:n, drop = FALSE]      # basis of {A x = 0}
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

test_that("conditional lift: tilt exact on the constrained support, exterior law preserved", {
  e <- setup_rw1c(); V <- 3:5; s <- 2.1
  T <- sb_pivot_map(e$Q[V, V], V, e$Acon, "conditional")$T; F <- e$Qd[, V] %*% t(T)
  Qs <- e$Qd + (1 / s - 1) * F %*% t(F)
  Ss <- e$E %*% solve(crossprod(e$E, Qs %*% e$E) + e$te * diag(e$n - 1)) %*% t(e$E)
  st <- sb_stack(e$pr, list(V), 1); tl <- sb_tilt(st, s)
  expect_lt(max(abs(Ss %*% (e$te * e$y) - (e$mu - st$W %*% (tl$Xi %*% st$b)))), 1e-8)
  expect_lt(max(abs(Ss - (e$Sp - st$W %*% tl$Xi %*% t(st$W)))), 1e-8)
  Sds <- e$E %*% solve(crossprod(e$E, Qs %*% e$E)) %*% t(e$E)
  expect_lt(max(abs(e$Sd[-V, -V] - Sds[-V, -V])), 1e-8)
  ld <- function(M) determinant(crossprod(e$E, M %*% e$E))$modulus
  expect_lt(abs(ld(Qs) - ld(e$Qd) + 2 * log(s)), 1e-9)
})

test_that("constrained extension: sub-block statistics match a dense re-whitened computation", {
  e <- setup_rw1c(); V <- 3:6; U <- 3:5
  ex <- sb_extend(e$pr, list(V), subblocks = list(U), report_idx = V)
  expect_equal(c(ex$subblocks$u, ex$subblocks$size), c(2L, 3L))
  T <- sb_pivot_map(e$Q[V, V], V, e$Acon, "conditional")$T; F <- e$Qd[, V] %*% t(T)
  g <- sb_gamma(3); atoms <- c(1 / g, 1, g); f <- c(0.5 * g / (g + 1), 0.5, 0.5 / (g + 1))
  lw <- Mu <- numeric(3)
  for (r in 1:3) {
    Qr <- e$Qd + (1 / atoms[r] - 1) * F %*% t(F)
    Pr <- e$E %*% solve(crossprod(e$E, (Qr + e$te * diag(e$n)) %*% e$E)) %*% t(e$E)
    mr <- as.numeric(Pr %*% (e$te * e$y))
    TU <- sb_pivot_map(Qr[U, U], U, e$Acon, "conditional")$T
    bU <- TU %*% (Qr %*% mr)[U]; CU <- TU %*% Qr[U, ] %*% Pr %*% Qr[, U] %*% t(TU)
    Mu[r] <- M_bA(as.numeric(bU), diag(2) - CU)
    st <- sb_stack(e$pr, list(V), 1); lw[r] <- log(f[r]) + sb_tilt(st, atoms[r])$logB
  }
  wr <- exp(lw - logsumexp(lw))
  expect_lt(abs(ex$subblocks$M_ext - sum(wr * Mu)), 1e-8)
  expect_lt(max(abs(ex$marginals$mean_null - e$mu[V])), 1e-8)
  expect_lt(max(abs(ex$marginals$sd_null - sqrt(diag(e$Sp)[V]))), 1e-8)
})

test_that("marginal pivot is refused for non-identifying constraints", {
  Q <- ar1(10); A <- matrix(1, 1, 10)     # proper Q: the constraint is not identifying
  mu <- numeric(10)
  pr <- sb_fit_parts(list(Q), list(Q + Diagonal(10)), list(mu), 1, constr = A)
  expect_error(strain_test(pr, list(3:5), pivot = "marginal"), "identifying")
  expect_equal(strain_test(pr, list(3:5))$pivot, "conditional")
})
