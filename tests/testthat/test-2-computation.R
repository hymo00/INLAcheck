## Computation: paths, selinv, chunking, unobserved blocks, triplets, dense rho2.

test_that("identity path against solve path, with and without constraints", {
  ## Unconstrained AR1
  set.seed(60)
  n <- 40; Q <- ar1(n, 0.7, 2)
  y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1)
  Si <- as(solve(as.matrix(pr$Qpost[[1]])), "CsparseMatrix")
  bl <- test_windows(1:n, 4)
  for (i in seq_along(bl)) {
    V <- bl[[i]]
    Psi <- oracle_block_psi(pr, V, 1, Si)
    cr_id <- sb_block_core(pr, V, 1, "marginal", Psi = Psi, need_W = FALSE)
    cr_sq <- sb_block_core(pr, V, 1, "marginal", need_W = TRUE)
    expect_lt(max(abs(cr_sq$a - cr_id$a)), 1e-10)
    expect_lt(abs(sb_M_node(cr_sq$a, cr_sq$d) - sb_M_node(cr_id$a, cr_id$d)), 1e-10)
  }
  ## Heterogeneous D with unobserved nodes
  set.seed(61)
  tau_e <- runif(n, 0.5, 3); tau_e[sample(n, 8)] <- 0
  Qp <- Q + Diagonal(n, tau_e)
  mu <- as.numeric(solve(Qp, rnorm(n) * sqrt(tau_e)))
  pr2 <- inla.check.parts.manual(list(Q), list(Qp), list(mu), 1, likelihood = "gaussian")
  Si2 <- as(solve(as.matrix(Qp)), "CsparseMatrix")
  for (i in seq_along(bl)) {
    V <- bl[[i]]
    Psi <- oracle_block_psi(pr2, V, 1, Si2)
    cr_id <- sb_block_core(pr2, V, 1, "marginal", Psi = Psi, need_W = FALSE)
    cr_sq <- sb_block_core(pr2, V, 1, "marginal", need_W = TRUE)
    expect_lt(max(abs(cr_sq$C - cr_id$C)), 1e-10)
  }
  ## Constrained RW1 + sum-to-zero
  set.seed(62)
  n2 <- 40; Q2 <- rw1(n2, 3); A <- matrix(1, 1, n2)
  pr3 <- gauss_parts(Q2, cumsum(rnorm(n2)) + rnorm(n2), 1, constr = A)
  Si3 <- as(solve(as.matrix(pr3$Qpost[[1]])), "CsparseMatrix")
  bl2 <- test_windows(1:n2, 4)
  for (i in seq_along(bl2)) {
    V <- bl2[[i]]
    Psi <- oracle_block_psi(pr3, V, 1, Si3)
    cr_id <- sb_block_core(pr3, V, 1, "conditional", Psi = Psi, need_W = FALSE)
    cr_sq <- sb_block_core(pr3, V, 1, "conditional", need_W = TRUE)
    expect_lt(max(abs(cr_sq$C - cr_id$C)), 1e-10)
    expect_lt(max(abs(cr_sq$a - cr_id$a)), 1e-10)
  }
  ## Full inla.check tables match (identity via dense Sigma as selinv)
  set.seed(63)
  tab_sq <- local({
    local_mocked_bindings(sb_selinv = function(...) NULL, .package = "INLAcheck")
    inla.check(pr, bl)$table
  })
  tab_id <- local({
    local_mocked_bindings(
      sb_selinv = function(P, Fsets, MF = NULL, constr = NULL)
        as(solve(as.matrix(P)), "CsparseMatrix"),
      .package = "INLAcheck")
    inla.check(pr, bl)$table
  })
  expect_lt(max(abs(tab_sq$M - tab_id$M)), 1e-10)
  expect_lt(max(abs(tab_sq$logBF - tab_id$logBF), na.rm = TRUE), 1e-10)
  expect_identical(tab_sq$p_spec, tab_id$p_spec)
  ## Two-component model: Q-route vs dense solve
  set.seed(70)
  n1 <- 15; n2 <- 12; n_mc <- n1 + n2
  Q1 <- ar1(n1, 0.6, 2); Q2 <- rw1(n2, 3)
  Q_mc <- bdiag(Q1, Q2)
  tau_mc <- c(runif(n1, 0.5, 2), runif(n2, 0.5, 2))
  Qp_mc <- Q_mc + Diagonal(n_mc, tau_mc)
  mu_mc <- as.numeric(solve(Qp_mc, rnorm(n_mc)))
  pr_mc <- inla.check.parts.manual(list(Q_mc), list(Qp_mc), list(mu_mc), 1, likelihood = "gaussian")
  bl_mc <- c(test_windows(1:n1, 3), test_windows(n1 + 1:n2, 3))
  Sig_mc <- solve(as.matrix(Qp_mc))
  for (i in seq_along(bl_mc)) {
    V <- bl_mc[[i]]
    H <- sym_isqrt(as.matrix(Q_mc[V, V]))
    Psi_d <- as.matrix(Q_mc[V, ]) %*% Sig_mc %*% as.matrix(Q_mc[, V])
    a_dense <- sort(1 - eigen(H %*% Psi_d %*% H, symmetric = TRUE)$values)
    a_pkg <- sort(sb_block_core(pr_mc, V, 1, "marginal")$a)
    expect_lt(max(abs(a_pkg - a_dense)), 1e-10)
  }
})

test_that("augmented-pattern selected inverse returns needed Sigma entries", {
  n <- 10; Q <- ar1(n, 0.9, 1); P <- Q + Diagonal(n, 1)
  Fsets <- list(c(1L, 2L, 3L), c(3L, 4L, 5L), c(8L, 9L, 10L))
  P_aug <- sb_augmented_pattern(P, Fsets)
  expect_s4_class(P_aug, "dsTMatrix")
  for (Fv in Fsets) {
    for (i in Fv) for (j in Fv) {
      if (i <= j) {
        idx <- which(P_aug@i == (i - 1L) & P_aug@j == (j - 1L))
        expect_true(length(idx) > 0, info = paste("pair", i, j, "missing"))
      }
    }
  }
})

test_that("chunking invariance", {
  set.seed(90)
  n <- 60; Q <- ar1(n, 0.7, 2)
  y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1)
  bl <- test_windows(1:n, 4, step = 2)
  res_big   <- inla.check(pr, bl, control = inla.check.control(chunk = 1e9L))
  res_small <- inla.check(pr, bl, control = inla.check.control(chunk = 7L))
  expect_lt(max(abs(res_big$table$M - res_small$table$M)), 1e-12)
  expect_lt(max(abs(res_big$table$logBF - res_small$table$logBF), na.rm = TRUE), 1e-12)
  expect_lt(max(abs(res_big$table$rho2 - res_small$table$rho2)), 1e-12)
  expect_identical(res_big$table$flagged, res_small$table$flagged)
})

test_that("unobserved blocks give rho2 ~ 0 and paths agree on C", {
  n <- 20; Q <- ar1(n, 0.7, 2)
  Qp <- Q + Diagonal(n, 0)
  Qp[1:5, 1:5] <- Qp[1:5, 1:5] + Diagonal(5, 2)
  mu <- as.numeric(solve(Qp, rep(0.1, n)))
  pr <- inla.check.parts.manual(list(Q), list(Qp), list(mu), 1)
  V_unobs <- 15:18
  expect_true(all(Matrix::diag(pr$D[[1]])[V_unobs] == 0))
  ## Identity path
  Sig <- solve(as.matrix(Qp))
  Psi <- oracle_block_psi(pr, V_unobs, 1, as(Sig, "CsparseMatrix"))
  cr_id <- sb_block_core(pr, V_unobs, 1, "marginal", Psi = Psi, need_W = FALSE)
  expect_lt(sb_rho2(cr_id$a), 1e-6)
  ## SQ path: agrees on C
  cr <- sb_block_core(pr, V_unobs, 1, "marginal")
  expect_lt(sb_rho2(cr$a), 1e-6)
  expect_lt(max(abs(cr$C - cr_id$C)), 1e-6)
})

test_that("triplet gather correctness", {
  set.seed(80)
  n <- 30; Q <- ar1(n, 0.7, 2)
  tr <- .sym_triplets(Q)
  blocks <- list(c(1L, 2L, 3L), c(10L, 11L, 12L, 13L), c(28L, 29L, 30L))
  mats <- .gather_blocks(tr, blocks, blocks)
  for (i in seq_along(blocks)) {
    V <- blocks[[i]]
    expect_lt(max(abs(mats[[i]] - as.matrix(Q[V, V]))), 1e-15)
  }
  Fsets <- list(1L:4L, 9L:14L, 27L:30L)
  dfv <- .gather_blocks(tr, Fsets, blocks)
  for (i in seq_along(blocks))
    expect_lt(max(abs(dfv[[i]] - as.matrix(Q[Fsets[[i]], blocks[[i]]]))), 1e-15)
  ## drop0 tolerance prevents F(V) inflation
  set.seed(65)
  n2 <- 20; Qp <- ar1(n2, 0.7, 2) + Diagonal(n2, 1)
  mu <- as.numeric(solve(Qp, rnorm(n2)))
  Qp_noisy <- Qp; Qp_noisy@x <- Qp_noisy@x + rnorm(length(Qp_noisy@x)) * 1e-17
  Qp_noisy <- forceSymmetric(Qp_noisy)
  pr <- inla.check.parts.manual(list(ar1(n2, 0.7, 2)), list(Qp_noisy), list(mu), 1)
  expect_equal(oracle_Fset(pr$D[[1]], 5:8), sort(5:8))
})

test_that("D = 0 when Qprior == Qpost", {
  n <- 10; Q <- ar1(n, 0.7)
  pr <- inla.check.parts.manual(list(Q), list(Q), list(numeric(n)), 1)
  expect_equal(length(pr$D[[1]]@x), 0L)
})

test_that("dense against package rho2 for a constrained RW1 block", {
  set.seed(4)
  n <- 40; Q <- rw1(n, 3); Acon <- matrix(1, 1, n)
  y <- cumsum(rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1, constr = Acon); V <- 15:18
  Sd <- solve(as.matrix(Q + Diagonal(n, 1)))
  Sc <- Sd - Sd %*% t(Acon) %*% solve(Acon %*% Sd %*% t(Acon), Acon %*% Sd)
  H <- sym_isqrt(as.matrix(Q[V, V]))
  Cd_dense <- H %*% as.matrix(Q[V, ]) %*% Sc %*% as.matrix(Q[, V]) %*% H
  a_dense <- 1 - eigen(Cd_dense, symmetric = TRUE)$values
  cr <- sb_block_core(pr, V, pivot = "marginal")
  expect_lt(rel(sb_rho2(cr$a), sb_rho2(a_dense)), 1e-10)
})

test_that(".score_batch matches per-node oracles", {
  set.seed(80)
  n <- 20; Q <- ar1(n, 0.7, 2)
  pr <- gauss_parts(Q, rnorm(n), 1)
  bl <- test_windows(1:n, 4)
  gamma <- sb_gamma(3)
  for (V in bl) {
    cr <- sb_block_core(pr, V)
    a_mat <- matrix(cr$a, ncol = 1)
    d_mat <- matrix(cr$d, ncol = 1)
    sc <- INLAcheck:::.score_batch(a_mat, d_mat, gamma)
    expect_lt(abs(sc$M - sb_M_node(cr$a, cr$d)), 1e-10)
    expect_lt(abs(sc$rho2 - sb_rho2(cr$a)), 1e-10)
    bf_node <- sb_logbf_node(cr$a, cr$d, gamma)
    if (!is.na(bf_node[1])) {
      expect_lt(abs(sc$logB_lo - bf_node[1]), 1e-10)
      expect_lt(abs(sc$logB_hi - bf_node[2]), 1e-10)
    }
  }
})

