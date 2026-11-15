## End-to-end workflow: diagnose, classify, scale check, extend.

test_that("planted shock: top block, only one certified, flagged, top BF; extension picks it up", {
  set.seed(40)
  n <- 200; Q <- ar1(n, 0.8, 2); x <- backsolve(chol(as.matrix(Q)), rnorm(n))
  x[101:104] <- x[101:104] + c(3, -3, 3, -3)
  pr <- gauss_parts(Q, x + rnorm(n) * 0.5, 4)
  blocks <- sb_blocks_windows(1:n, 4)
  res <- strain_test(pr, blocks); tab <- res$table
  top <- which.min(tab$p_cert); cl <- sb_classify(res, B = 1)
  expect_true(all(101:104 %in% blocks[[top]]))
  expect_identical(cl$certified, top)
  expect_true(top %in% cl$flagged && cl$evidence_ranked[1] == top)
  g <- sb_gamma(3)
  expect_lt(abs(tab$logBF[top] - log(sum(c(g / (g + 1), 1 / (g + 1)) *
                                         exp(c(tab$logB_minus[top], tab$logB_plus[top]))))), 1e-10)
  ex <- sb_extend(pr, blocks[top], subblocks = sb_subblocks(blocks[[top]], 2),
                  report_idx = blocks[[top]])
  expect_gt(ex$P_H1, 0.99)
  expect_gt(ex$scale_posterior[1, 3], 0.9)
  expect_lt(abs(ex$alpha[1, "alpha_plus"] - exp(log(1 / (g + 1)) + tab$logB_plus[top] - tab$logBF[top])), 1e-8)
  expect_lt(sb_extend(pr, blocks[10])$P_H1, 0.9)
  ## "double" flag rule is never more liberal than "raw"
  expect_true(all(sb_classify(res, flag_rule = "double")$flagged %in% cl$flagged))
})

withr_options <- function(opts, expr) { old <- options(opts); on.exit(options(old)); expr }

test_that("results do not depend on the solve-sharing path or the caller's RNG", {
  set.seed(41)
  n <- 60; R1 <- ar1(n, 0.7); y <- backsolve(chol(as.matrix(R1)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(R1, y, 1); bl <- sb_blocks_windows(1:n, 3)
  a <- strain_test(pr, bl)$table
  b <- withr_options(list(LGMdiag.share_limit = 0), strain_test(pr, bl)$table)
  expect_lt(max(abs(a$M - b$M)), 1e-10)
  expect_identical(a$pbar_spec, b$pbar_spec)          # same seed -> same Monte Carlo
  set.seed(1); u1 <- runif(1); set.seed(1); invisible(strain_test(pr, bl[1:2])); u2 <- runif(1)
  expect_identical(u1, u2)                            # caller's stream untouched
})

test_that("hyperparameter integration (K > 1): Mbar, pbar_spec and BF are omega-averages", {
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
  G <- with_seed(1L, matrix(rchisq(4 * 1e5, 1), 4))
  pk <- mapply(function(cr, M) sb_pspec(M, cr$a, G = G), cores, Mk)
  expect_lt(abs(tab$pbar_spec - sum(prK$w * pk)), 1e-12)
  exK <- sb_extend(prK, list(V))
  expect_lt(abs(sum(exK$weights) - 1), 1e-12)
  expect_length(exK$edge_mass, 2)
})

test_that("region scale check recovers the region scale and absorbs the strain", {
  set.seed(5)
  n <- 120; Q <- ar1(n, 0.5, 1); Rg <- 41:80
  x <- backsolve(chol(as.matrix(Q)), rnorm(n)); Hh <- sym_sqrt(solve(as.matrix(Q[Rg, Rg])))
  X <- sym_isqrt(as.matrix(Q[Rg, Rg])) %*% (Q %*% x)[Rg]
  x[Rg] <- x[Rg] + (sqrt(4) - 1) * as.numeric(Hh %*% X)          # region variance x 4
  prS <- gauss_parts(Q, x + rnorm(n) * 0.3, 1 / 0.09)
  blk <- sb_blocks_windows(Rg, 10); res0 <- strain_test(prS, blk)
  sc <- sb_scale_check(prS, Rg, blk, half_width = log(8), J = 13, sd_log = 1)
  expect_lt(abs(sc$region_scale[1] - log(4 * sum(X^2) / length(Rg))), 0.3)
  expect_gt(min(sc$blocks$pbar_spec), min(res0$table$pbar_spec))
  expect_lte(sum(sc$blocks$pbar_spec < .01), sum(res0$table$pbar_spec < .01))
  expect_error(sb_scale_check(prS, Rg, list(Rg)), "degenerate")
})

test_that("constrained workflow runs end to end with the conditional pivot", {
  set.seed(43)
  n <- 40; Q <- rw1(n, 3); A <- matrix(1, 1, n); y <- cumsum(rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1, constr = A)
  res <- strain_test(pr, sb_blocks_windows(1:n, 4))
  expect_equal(res$pivot, "conditional")
  expect_true(all(res$table$m == 3L))                 # d = |V| - rank = 4 - 1
  sc <- sb_scale_check(pr, 9:24, sb_blocks_windows(9:24, 4), J = 5)
  expect_true(all(is.finite(sc$blocks$M_ext)))
})

test_that("pbar_spec is reported only for a declared Gaussian likelihood (v17 Sec. studyB)", {
  set.seed(44)
  n <- 40; Q <- ar1(n); y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1); pr$likelihood <- "poisson"
  tab <- strain_test(pr, sb_blocks_windows(1:n, 4))$table
  expect_null(tab$pbar_spec)
  expect_length(sb_classify(strain_test(pr, sb_blocks_windows(1:n, 4)))$flagged, 0)
})
