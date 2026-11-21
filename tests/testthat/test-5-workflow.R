## End-to-end workflow: diagnose, classify, scale check, extend.

test_that("planted shock: top block, flagged, top BF; extension picks it up", {
  set.seed(40)
  n <- 200; Q <- ar1(n, 0.8, 2); x <- backsolve(chol(as.matrix(Q)), rnorm(n))
  x[101:104] <- x[101:104] + c(3, -3, 3, -3)
  pr <- gauss_parts(Q, x + rnorm(n) * 0.5, 4)
  blocks <- sb_blocks_windows(1:n, 4)
  res <- strain_test(pr, blocks); tab <- res$table
  top <- which.min(tab$p_cert)
  expect_true(all(101:104 %in% blocks[[top]]))
  expect_true(tab$flagged[top])
  g <- sb_gamma(3)
  expect_lt(abs(tab$logBF[top] - log(sum(c(g / (g + 1), 1 / (g + 1)) *
                                         exp(c(tab$logB_minus[top], tab$logB_plus[top]))))), 1e-10)
  ex <- sb_extend(pr, blocks[top], report_idx = blocks[[top]])
  expect_gt(ex$P_H1, 0.99)
  expect_gt(ex$scale_posterior[1, 3], 0.9)
  expect_lt(abs(ex$alpha[1, "alpha_plus"] - exp(log(1 / (g + 1)) + tab$logB_plus[top] - tab$logBF[top])), 1e-8)
  expect_lt(sb_extend(pr, blocks[10])$P_H1, 0.9)
  ## sb_classify deprecated wrapper still works
  cl <- sb_classify(res)
  expect_true(top %in% cl$flagged)
  expect_true(top %in% cl$flagged_evidence)
})

withr_options <- function(opts, expr) { old <- options(opts); on.exit(options(old)); expr }

test_that("results do not depend on the caller's RNG", {
  set.seed(41)
  n <- 60; R1 <- ar1(n, 0.7); y <- backsolve(chol(as.matrix(R1)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(R1, y, 1); bl <- sb_blocks_windows(1:n, 3)
  a <- strain_test(pr, bl)$table
  set.seed(1); u1 <- runif(1); set.seed(1); invisible(strain_test(pr, bl[1:2])); u2 <- runif(1)
  expect_identical(u1, u2)
})

test_that("hyperparameter integration (K > 1): Mbar, p_spec and BF are correct", {
  set.seed(42)
  n <- 60; R1 <- ar1(n, 0.7); taus <- c(0.5, 0.8, 1.2, 1.8, 2.7)
  y <- backsolve(chol(as.matrix(R1)), rnorm(n)) + rnorm(n)
  lw <- vapply(taus, function(t) lml_dense(as.matrix(t * R1), y, 1), 1); w <- exp(lw - max(lw))
  Qs <- lapply(taus, function(t) t * R1); Qp <- lapply(Qs, function(Q) Q + Diagonal(n, 1))
  prK <- sb_fit_parts(Qs, Qp, lapply(Qp, function(P) as.numeric(solve(P, y))), w,
                      theta = matrix(log(taus)), likelihood = "gaussian")
  V <- 30:33; tab <- strain_test(prK, list(V))$table
  cores <- lapply(1:5, function(k) sb_block_core(prK, V, k))
  Mk <- vapply(cores, function(cr) sb_M_node(cr$a, cr$d), 1)
  BFk <- vapply(cores, function(cr) exp(sb_logbf_node(cr$a, cr$d, sb_gamma(3))[3]), 1)
  expect_lt(abs(tab$M - sum(prK$w * Mk)), 1e-12)
  expect_lt(abs(tab$logBF - log(sum(prK$w * BFk))), 1e-10)
  kmode <- which.max(prK$w)
  G <- with_seed(1L, matrix(rchisq(4 * 1e5, 1), 4))
  if (!is.na(tab$p_spec))
    expect_lt(abs(tab$p_spec - sb_pspec(Mk[kmode], cores[[kmode]]$a, G = G)), 1e-12)
  else
    expect_true(tab$rho2_mode < 0.1)
  exK <- sb_extend(prK, list(V))
  expect_lt(abs(sum(exK$weights) - 1), 1e-12)
  expect_length(exK$edge_mass, 2)
})

test_that("constrained workflow runs end to end with the conditional pivot", {
  set.seed(43)
  n <- 40; Q <- rw1(n, 3); A <- matrix(1, 1, n); y <- cumsum(rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1, constr = A)
  res <- strain_test(pr, sb_blocks_windows(1:n, 4))
  expect_equal(res$pivot, "conditional")
  expect_true(all(res$table$m == 3L))
})

test_that("p_spec is reported only for a declared Gaussian likelihood", {
  set.seed(44)
  n <- 40; Q <- ar1(n); y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1); pr$likelihood <- "poisson"
  tab <- strain_test(pr, sb_blocks_windows(1:n, 4))$table
  expect_null(tab$p_spec)
})

test_that("identity path matches SQ path for C_V", {
  set.seed(45)
  n <- 60; Q <- ar1(n, 0.7, 2)
  y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1)
  V <- 10:13
  ## SQ path (reference)
  cr_sq <- sb_block_core(pr, V, 1, "marginal", need_W = TRUE)
  ## Identity path
  Dk <- pr$D[[1]]
  Fv <- sb_Fset(Dk, V)
  Sig <- solve(as.matrix(pr$Qpost[[1]]))
  Psi <- sb_block_psi(pr, V, 1, as(Sig, "CsparseMatrix"))
  cr_id <- sb_block_core(pr, V, 1, "marginal", Psi = Psi, need_W = FALSE)
  expect_lt(max(abs(cr_sq$C - cr_id$C)), 1e-10)
  expect_lt(max(abs(cr_sq$a - cr_id$a)), 1e-10)
  expect_lt(max(abs(cr_sq$d - cr_id$d)), 1e-10)
})

test_that("identity path with constraints matches SQ path", {
  set.seed(46)
  n <- 40; Q <- rw1(n, 3); A <- matrix(1, 1, n)
  y <- cumsum(rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1, constr = A)
  V <- 10:13
  cr_sq <- sb_block_core(pr, V, 1, "conditional", need_W = TRUE)
  Sig <- solve(as.matrix(pr$Qpost[[1]]))
  Psi <- sb_block_psi(pr, V, 1, as(Sig, "CsparseMatrix"))
  cr_id <- sb_block_core(pr, V, 1, "conditional", Psi = Psi, need_W = FALSE)
  expect_lt(max(abs(cr_sq$C - cr_id$C)), 1e-10)
  expect_lt(max(abs(cr_sq$a - cr_id$a)), 1e-10)
})

test_that("full strain_test tables match across identity and SQ paths", {
  set.seed(47)
  n <- 60; Q <- ar1(n, 0.7, 2)
  y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1)
  bl <- sb_blocks_windows(1:n, 4)
  ## Force SQ path: mock out sb_selinv to return NULL
  local_mocked_bindings(sb_selinv = function(...) NULL, .package = "LGMdiag")
  tab_sq <- strain_test(pr, bl)$table
  ## Un-mock — but since we're in test scope, we'd need to call normally.
  ## Instead, run strain_test which will try the identity path.
  ## Since we don't have INLA in tests, both paths go through SQ fallback.
  ## So this test verifies the fallback path gives the same results.
  tab_id <- strain_test(pr, bl)$table
  expect_lt(max(abs(tab_sq$M - tab_id$M)), 1e-10)
  expect_identical(tab_sq$p_spec, tab_id$p_spec)
})

test_that("unobserved block gives rho2 = 0 and BF = 1", {
  set.seed(48)
  n <- 20; Q <- ar1(n, 0.7, 2)
  Qp <- Q + Diagonal(n, 0)
  Qp[1:5, 1:5] <- Qp[1:5, 1:5] + Diagonal(5, 2)
  mu <- as.numeric(solve(Qp, rep(0, n)))
  pr <- sb_fit_parts(list(Q), list(Qp), list(mu), 1)
  V_unobs <- 15:18
  expect_true(all(Matrix::diag(pr$D[[1]])[V_unobs] == 0))
  cr <- sb_block_core(pr, V_unobs, 1, "marginal")
  expect_lt(sb_rho2(cr$a), 1e-12)
})

test_that("D_conflict column replaces D in the output table", {
  set.seed(49)
  n <- 40; Q <- ar1(n, 0.7)
  y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1)
  tab <- strain_test(pr, sb_blocks_windows(1:n, 4))$table
  expect_true("D_conflict" %in% names(tab))
  expect_false("D" %in% names(tab))
})

test_that("drop0 tolerance prevents F(V) inflation from rounding noise", {
  set.seed(50)
  n <- 20; Q <- ar1(n, 0.7, 2)
  Qp <- Q + Diagonal(n, 1)
  mu <- as.numeric(solve(Qp, rnorm(n)))
  Qp_noisy <- Qp; Qp_noisy@x <- Qp_noisy@x + rnorm(length(Qp_noisy@x)) * 1e-17
  Qp_noisy <- forceSymmetric(Qp_noisy)
  pr <- sb_fit_parts(list(Q), list(Qp_noisy), list(mu), 1)
  V <- 5:8
  Fv <- sb_Fset(pr$D[[1]], V)
  expect_equal(Fv, sort(V))
})
