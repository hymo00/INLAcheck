## sb_blocks_lgocv: correlation-based block builder.

test_that("sb_blocks_lgocv gives identical blocks for different y", {
  skip_if_not_installed("INLA")
  n <- 30; Q <- ar1(n, 0.8, 2)
  set.seed(100); y1 <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  set.seed(200); y2 <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr1 <- gauss_parts(Q, y1, 1); pr2 <- gauss_parts(Q, y2, 1)
  ct <- list(tag = "x", start = 1L, length = n)
  pr1$contents <- ct; pr2$contents <- ct
  b1 <- LGMdiag:::sb_blocks_lgocv(pr1, "x", d_target = 3, Qprior0 = Q)
  b2 <- LGMdiag:::sb_blocks_lgocv(pr2, "x", d_target = 3, Qprior0 = Q)
  expect_identical(b1, b2)
})

test_that("RW1 with sum-to-zero gives blocks with m = 4, d = 3", {
  skip_if_not_installed("INLA")
  n <- 20; Q <- rw1(n, 1); A <- matrix(1, 1, n)
  pr <- gauss_parts(Q, rnorm(n), 1, constr = A)
  pr$contents <- list(tag = "x", start = 1L, length = n)
  blocks <- LGMdiag:::sb_blocks_lgocv(pr, "x", d_target = 3, Qprior0 = Q)
  info <- attr(blocks, "info")
  expect_true(all(info$d == 3L))
  expect_true(all(info$m == 4L))
  expect_true(all(info$rank_C == 1L))
})

test_that("AR1 gives m = 3 (no constraints)", {
  skip_if_not_installed("INLA")
  n <- 20; Q <- ar1(n, 0.7, 1)
  pr <- gauss_parts(Q, rnorm(n), 1)
  pr$contents <- list(tag = "x", start = 1L, length = n)
  blocks <- LGMdiag:::sb_blocks_lgocv(pr, "x", d_target = 3, Qprior0 = Q)
  info <- attr(blocks, "info")
  expect_true(all(info$m == 3L))
  expect_true(all(info$d == 3L))
})

test_that("iid partition is reproducible from the seed", {
  n <- 20; Q <- Diagonal(n, 2)
  pr <- prior_parts(Q)
  pr$contents <- list(tag = "x", start = 1L, length = n)
  b1 <- LGMdiag:::sb_blocks_lgocv(pr, "x", seed = 42, Qprior0 = Q)
  b2 <- LGMdiag:::sb_blocks_lgocv(pr, "x", seed = 42, Qprior0 = Q)
  b3 <- LGMdiag:::sb_blocks_lgocv(pr, "x", seed = 7, Qprior0 = Q)
  expect_identical(b1, b2)
  expect_false(identical(b1, b3))
  expect_true(all(lengths(b1) >= 3L))
})

test_that("tied nodes are always added together", {
  skip_if_not_installed("INLA")
  ## 2x2 grid: node 1 connected to 2 and 3 symmetrically
  n <- 4; Q <- Diagonal(n, 3)
  Q[1,2] <- Q[2,1] <- Q[1,3] <- Q[3,1] <- -1
  Q[2,4] <- Q[4,2] <- Q[3,4] <- Q[4,3] <- -1
  Q <- forceSymmetric(as(Q, "CsparseMatrix"))
  Sigma <- solve(as.matrix(Q))
  expect_equal(Sigma[1,2], Sigma[1,3])
  pr <- prior_parts(Q)
  pr$contents <- list(tag = "x", start = 1L, length = n)
  blocks <- LGMdiag:::sb_blocks_lgocv(pr, "x", d_target = 3, Qprior0 = Q)
  b1 <- blocks[[which(vapply(blocks, function(b) 1L %in% b, TRUE))[1]]]
  expect_true(all(c(2L, 3L) %in% b1))
})

test_that("a block equal to the whole component is rejected by validate", {
  n <- 10; Q <- ar1(n, 0.7)
  pr <- gauss_parts(Q, rnorm(n), 1)
  pr$contents <- list(tag = "x", start = 1L, length = n)
  suppressMessages(val <- LGMdiag:::sb_validate_blocks(list(1:n), pr))
  expect_false(val$ok)
  expect_true(any(grepl("whole component", val$problems)))
})

test_that("K=1 without Qprior0 stops with a message", {
  n <- 20; Q <- ar1(n, 0.7, 1)
  pr <- gauss_parts(Q, rnorm(n), 1)
  pr$contents <- list(tag = "x", start = 1L, length = n)
  expect_error(LGMdiag:::sb_blocks_lgocv(pr, "x"), "cannot verify scale-only")
})

test_that("sb_clusters groups overlapping flagged blocks", {
  blocks <- list(1:4, 3:6, 10:13, 12:15, 20:23)
  cl <- LGMdiag:::sb_clusters(blocks, c(1L, 2L, 3L, 4L))
  expect_equal(cl[1], cl[2])    # blocks 1,2 overlap
  expect_equal(cl[3], cl[4])    # blocks 3,4 overlap
  expect_false(cl[1] == cl[3])  # group 1-2 separate from 3-4
})

test_that("sb_node_max_bf picks the max BF per node", {
  blocks <- list(1:3, 2:4, 7:9)
  bf <- c(10, 20, 5)
  out <- LGMdiag:::sb_node_max_bf(blocks, bf, 10)
  expect_equal(out[1], 10)
  expect_equal(out[2], 20)
  expect_equal(out[3], 20)
  expect_equal(out[4], 20)
  expect_true(is.na(out[5]))
  expect_equal(out[7], 5)
})

test_that("sb_is_scale_only detects tau*R + c*I pattern (C1)", {
  n <- 20; R <- rw1(n, 1)
  Q1 <- 2 * R + Diagonal(n, 1e-5)
  Q2 <- 5 * R + Diagonal(n, 3e-5)
  expect_true(sb_is_scale_only(Q1, Q2))
  Q3 <- Q2; Q3[1, 2] <- Q3[2, 1] <- -99
  Q3 <- forceSymmetric(Q3)
  expect_false(sb_is_scale_only(Q1, Q3))
  expect_true(sb_is_scale_only(Diagonal(n, 2), Diagonal(n, 5)))
})

test_that("sb_is_scale_only still detects pure scalar multiples", {
  n <- 15; Q <- ar1(n, 0.7, 1)
  expect_true(sb_is_scale_only(Q, 3.14 * Q))
})

test_that("D computation handles zero matrix (C6)", {
  n <- 10; Q <- ar1(n, 0.7)
  pr <- sb_fit_parts(list(Q), list(Q), list(numeric(n)), 1)
  expect_equal(length(pr$D[[1]]@x), 0L)
})

test_that("sb_clusters handles many flagged blocks efficiently (S8)", {
  blocks <- c(lapply(1:50, function(i) seq(2*i - 1, 2*i + 1)),
              lapply(51:60, function(i) seq(2*i + 100, 2*i + 102)))
  flagged <- seq_along(blocks)
  cl <- LGMdiag:::sb_clusters(blocks, flagged)
  expect_equal(length(unique(cl[1:50])), 1L)
  expect_true(all(cl[51:60] != cl[1]))
})
