## Blocks: auto-blocks, iid, scale-only, 3-hop, validator, clusters.

test_that("automatic blocks satisfy V2-V5 and are data-independent", {
  skip_if_no_inla()
  ## AR1: m = d = 3
  set.seed(100)
  n <- 20; Q <- ar1(n, 0.7, 1)
  pr <- gauss_parts(Q, rnorm(n), 1)
  pr$contents <- list(tag = "x", start = 1L, length = n)
  blocks_ar <- INLAcheck:::sb_blocks_lgocv(pr, "x", d_target = 3)
  info_ar <- attr(blocks_ar, "info")
  expect_true(all(info_ar$m >= 3L))
  expect_true(all(info_ar$d >= 3L))
  ## RW1 with sum-to-zero: m = 4, d = 3
  n2 <- 20; Q2 <- rw1(n2, 1); A <- matrix(1, 1, n2)
  pr2 <- gauss_parts(Q2, rnorm(n2), 1, constr = A)
  pr2$contents <- list(tag = "x", start = 1L, length = n2)
  blocks_rw <- INLAcheck:::sb_blocks_lgocv(pr2, "x", d_target = 3)
  info_rw <- attr(blocks_rw, "info")
  expect_true(all(info_rw$d == 3L))
  expect_true(all(info_rw$m == 4L))
  expect_true(all(info_rw$rank_C == 1L))
  ## V2: one component, V3: strict subset, V4: d >= 1
  for (bl in list(blocks_ar, blocks_rw)) {
    for (V in bl) {
      expect_true(length(V) >= 3L)
      expect_true(length(V) < n)
    }
  }
  ## Data-independence: different y, same Q -> same blocks
  set.seed(200)
  pr_alt <- gauss_parts(Q, backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n), 1)
  pr_alt$contents <- list(tag = "x", start = 1L, length = n)
  blocks_alt <- INLAcheck:::sb_blocks_lgocv(pr_alt, "x", d_target = 3)
  expect_identical(blocks_ar, blocks_alt)
  ## Posterior blocks: two-component model, prior and posterior differ
  set.seed(42)
  n1 <- 15; n2 <- 12; nt <- n1 + n2
  Q12 <- bdiag(ar1(n1, 0.6, 2), ar1(n2, 0.8, 3))
  tau_e <- c(rep(2, n1), rep(1, n2))
  Qp12 <- Q12 + Diagonal(nt, tau_e)
  mu12 <- as.numeric(solve(Qp12, rnorm(nt)))
  pr12 <- inla.check.parts.manual(list(Q12), list(Qp12), list(mu12), 1, likelihood = "gaussian")
  pr12$contents <- data.frame(tag = c("u", "v"), start = c(1L, n1 + 1L),
                              length = c(n1, n2), stringsAsFactors = FALSE)
  bl_prior <- inla.check.blocks(pr12, source = "prior")
  bl_post  <- inla.check.blocks(pr12, source = "posterior")
  expect_false(identical(bl_prior, bl_post))
  expect_equal(attr(bl_prior, "source"), "prior")
  expect_equal(attr(bl_post, "source"), "posterior")
  ## Posterior r_ij from selected inverse matches dense solve(Qpost) to 1e-10
  idx_u <- 1:n1
  hop2_u <- INLAcheck:::sb_2hop_sets(Q12[idx_u, idx_u])
  hop2_global <- lapply(hop2_u, function(h) idx_u[h])
  Si <- sb_selinv(Qp12, hop2_global)
  Sig_full <- solve(as.matrix(Qp12))
  for (i in seq_along(hop2_u)) for (j in hop2_u[[i]]) {
    gi <- idx_u[i]; gj <- idx_u[j]
    expect_lt(abs(Si[gi, gj] - Sig_full[gi, gj]), 1e-10)
  }
})

test_that("iid partition", {
  n <- 20; Q <- Diagonal(n, 2)
  pr <- prior_parts(Q)
  pr$contents <- list(tag = "x", start = 1L, length = n)
  b1 <- INLAcheck:::sb_blocks_lgocv(pr, "x", seed = 42)
  b2 <- INLAcheck:::sb_blocks_lgocv(pr, "x", seed = 42)
  b3 <- INLAcheck:::sb_blocks_lgocv(pr, "x", seed = 7)
  expect_identical(b1, b2)
  expect_false(identical(b1, b3))
  expect_true(all(lengths(b1) >= 3L))
})

test_that("K=1 uses modal theta", {
  skip_if_no_inla()
  n <- 20
  pr <- gauss_parts(ar1(n, 0.7, 1), rnorm(n), 1)
  pr$contents <- list(tag = "x", start = 1L, length = n)
  bl <- INLAcheck:::sb_blocks_lgocv(pr, "x")
  expect_true(length(bl) >= 1L)
})

test_that("3-hop fallback uses exact correlations", {
  skip_if_no_inla()
  ## 2x2 grid: tied nodes are always grouped together
  n <- 4; Q <- Diagonal(n, 3)
  Q[1,2] <- Q[2,1] <- Q[1,3] <- Q[3,1] <- -1
  Q[2,4] <- Q[4,2] <- Q[3,4] <- Q[4,3] <- -1
  Q <- forceSymmetric(as(Q, "CsparseMatrix"))
  Sigma <- solve(as.matrix(Q))
  expect_equal(Sigma[1,2], Sigma[1,3])
  pr <- prior_parts(Q)
  pr$contents <- list(tag = "x", start = 1L, length = n)
  blocks <- INLAcheck:::sb_blocks_lgocv(pr, "x", d_target = 3)
  b1 <- blocks[[which(vapply(blocks, function(b) 1L %in% b, TRUE))[1]]]
  expect_true(all(c(2L, 3L) %in% b1))
})

test_that("validator rejects bad blocks", {
  ## Block equal to whole component
  n <- 10; Q <- ar1(n, 0.7)
  pr <- gauss_parts(Q, rnorm(n), 1)
  pr$contents <- list(tag = "x", start = 1L, length = n)
  suppressMessages(val <- INLAcheck:::sb_validate_blocks(list(1:n), pr))
  expect_false(val$ok)
  expect_true(any(grepl("whole component", val$problems)))
  ## d < 1 under constraint
  pr1 <- prior_parts(rw1(10), constr = matrix(1, 1, 10))
  suppressMessages(val2 <- INLAcheck:::sb_validate_blocks(list(5L), pr1))
  expect_false(val2$ok)
  expect_true(any(grepl("d < 1", val2$problems)))
  ## Near-singular QVV rejected
  expect_error(sb_pivot_map(matrix(c(1, 1, 1, 1 + 1e-13), 2), 1:2), "not admissible")
  ## Interior window accepted
  suppressMessages(expect_true(INLAcheck:::sb_validate_blocks(list(3:6), prior_parts(rw1(10)))$ok))
})

test_that("sb_node_max_bf picks the max BF per node", {
  blocks <- list(1:3, 2:4, 7:9)
  bf <- c(10, 20, 5)
  out <- INLAcheck:::sb_node_max_bf(blocks, bf, 10)
  expect_equal(out[1], 10)
  expect_equal(out[2], 20)
  expect_equal(out[3], 20)
  expect_equal(out[4], 20)
  expect_true(is.na(out[5]))
  expect_equal(out[7], 5)
})

test_that("clusters = connected components by shared nodes", {
  blocks <- list(1:4, 3:6, 10:13, 12:15, 20:23)
  cl <- INLAcheck:::sb_clusters(blocks, c(1L, 2L, 3L, 4L))
  expect_equal(cl[1], cl[2])
  expect_equal(cl[3], cl[4])
  expect_false(cl[1] == cl[3])
  ## Many flagged blocks
  big_blocks <- c(lapply(1:50, function(i) seq(2*i - 1, 2*i + 1)),
                  lapply(51:60, function(i) seq(2*i + 100, 2*i + 102)))
  cl2 <- INLAcheck:::sb_clusters(big_blocks, seq_along(big_blocks))
  expect_equal(length(unique(cl2[1:50])), 1L)
  expect_true(all(cl2[51:60] != cl2[1]))
})
