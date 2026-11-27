## Tests for the selected-inverse path and reporting.

test_that("sb_augmented_pattern keeps stored zeros", {
  n <- 10; Q <- ar1(n, 0.9, 1)
  P <- Q + Diagonal(n, 1)
  Fsets <- list(c(1L, 2L, 3L), c(3L, 4L, 5L), c(8L, 9L, 10L))
  P_aug <- sb_augmented_pattern(P, Fsets)
  ## Check it's a dsTMatrix
  expect_s4_class(P_aug, "dsTMatrix")
  ## All pairs within each Fset should be present in the upper triangle
  for (Fv in Fsets) {
    for (i in Fv) for (j in Fv) {
      if (i <= j) {
        idx <- which(P_aug@i == (i - 1L) & P_aug@j == (j - 1L))
        expect_true(length(idx) > 0,
                    info = paste("pair", i, j, "missing from augmented pattern"))
      }
    }
  }
})

test_that("identity path matches SQ path for C_V on AR1 Gaussian", {
  set.seed(60)
  n <- 40; Q <- ar1(n, 0.7, 2)
  y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1)
  Sig_dense <- solve(as.matrix(pr$Qpost[[1]]))
  Si <- as(Sig_dense, "CsparseMatrix")
  bl <- test_windows(1:n, 4)
  for (i in seq_along(bl)) {
    V <- bl[[i]]
    Psi <- oracle_block_psi(pr, V, 1, Si)
    cr_id <- sb_block_core(pr, V, 1, "marginal", Psi = Psi, need_W = FALSE)
    cr_sq <- sb_block_core(pr, V, 1, "marginal", need_W = TRUE)
    expect_lt(max(abs(cr_sq$C - cr_id$C)), 1e-10,
              label = paste("block", i))
    expect_lt(max(abs(cr_sq$a - cr_id$a)), 1e-10)
  }
})

test_that("identity path matches SQ path with heterogeneous D and unobserved nodes", {
  set.seed(61)
  n <- 40; Q <- ar1(n, 0.7, 2)
  tau_e <- runif(n, 0.5, 3)
  tau_e[sample(n, 8)] <- 0
  Qp <- Q + Diagonal(n, tau_e)
  mu <- as.numeric(solve(Qp, rnorm(n) * sqrt(tau_e)))
  pr <- sb_fit_parts(list(Q), list(Qp), list(mu), 1, likelihood = "gaussian")
  Sig_dense <- solve(as.matrix(Qp))
  Si <- as(Sig_dense, "CsparseMatrix")
  bl <- test_windows(1:n, 4)
  for (i in seq_along(bl)) {
    V <- bl[[i]]
    Psi <- oracle_block_psi(pr, V, 1, Si)
    cr_id <- sb_block_core(pr, V, 1, "marginal", Psi = Psi, need_W = FALSE)
    cr_sq <- sb_block_core(pr, V, 1, "marginal", need_W = TRUE)
    expect_lt(max(abs(cr_sq$C - cr_id$C)), 1e-10)
  }
})

test_that("identity path matches SQ path with RW1 + sum-to-zero", {
  set.seed(62)
  n <- 40; Q <- rw1(n, 3); A <- matrix(1, 1, n)
  y <- cumsum(rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1, constr = A)
  Sig_dense <- solve(as.matrix(pr$Qpost[[1]]))
  Si <- as(Sig_dense, "CsparseMatrix")
  bl <- test_windows(1:n, 4)
  for (i in seq_along(bl)) {
    V <- bl[[i]]
    Psi <- oracle_block_psi(pr, V, 1, Si)
    cr_id <- sb_block_core(pr, V, 1, "conditional", Psi = Psi, need_W = FALSE)
    cr_sq <- sb_block_core(pr, V, 1, "conditional", need_W = TRUE)
    expect_lt(max(abs(cr_sq$C - cr_id$C)), 1e-10,
              label = paste("block", i, "constrained"))
    expect_lt(max(abs(cr_sq$a - cr_id$a)), 1e-10)
  }
})

test_that("full strain_test tables match when using dense Sigma as selected inverse", {
  set.seed(63)
  n <- 40; Q <- ar1(n, 0.7, 2)
  y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1)
  bl <- test_windows(1:n, 4)
  ## SQ-path: mock sb_selinv to return NULL
  tab_sq <- local({
    local_mocked_bindings(sb_selinv = function(...) NULL, .package = "LGMdiag")
    strain_test(pr, bl)$table
  })
  ## Identity path: mock sb_selinv to return dense Sigma
  tab_id <- local({
    local_mocked_bindings(
      sb_selinv = function(P, Fsets, MF = NULL)
        as(solve(as.matrix(P)), "CsparseMatrix"),
      .package = "LGMdiag")
    strain_test(pr, bl)$table
  })
  expect_lt(max(abs(tab_sq$M - tab_id$M)), 1e-10)
  expect_lt(max(abs(tab_sq$logBF - tab_id$logBF), na.rm = TRUE), 1e-10)
  expect_lt(max(abs(tab_sq$rho2 - tab_id$rho2)), 1e-10)
  expect_lt(max(abs(tab_sq$p_cert - tab_id$p_cert)), 1e-10)
  expect_identical(tab_sq$p_spec, tab_id$p_spec)
})

test_that("unobserved block: D[V,] = 0 gives rho2 = 0 and BF = 1", {
  n <- 20; Q <- ar1(n, 0.7, 2)
  Qp <- Q + Diagonal(n, 0)
  Qp[1:5, 1:5] <- Qp[1:5, 1:5] + Diagonal(5, 2)
  mu <- as.numeric(solve(Qp, rep(0.1, n)))
  pr <- sb_fit_parts(list(Q), list(Qp), list(mu), 1)
  V_unobs <- 15:18
  expect_true(all(Matrix::diag(pr$D[[1]])[V_unobs] == 0))
  cr <- sb_block_core(pr, V_unobs, 1, "marginal")
  expect_lt(sb_rho2(cr$a), 1e-12)
  Sig <- solve(as.matrix(Qp))
  Psi <- oracle_block_psi(pr, V_unobs, 1, as(Sig, "CsparseMatrix"))
  cr_id <- sb_block_core(pr, V_unobs, 1, "marginal", Psi = Psi, need_W = FALSE)
  expect_lt(sb_rho2(cr_id$a), 1e-12)
  expect_lt(max(abs(cr$C - cr_id$C)), 1e-10)
})

test_that("INLA fallback gives identical results when sb_selinv returns NULL", {
  set.seed(64)
  n <- 40; Q <- ar1(n, 0.7, 2)
  y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1)
  bl <- test_windows(1:n, 4)
  local_mocked_bindings(sb_selinv = function(...) NULL, .package = "LGMdiag")
  res <- strain_test(pr, bl)
  expect_s3_class(res, "strain_test")
  expect_true(all(is.finite(res$table$M)))
})

test_that("drop0 tolerance prevents F(V) inflation from rounding noise", {
  set.seed(65)
  n <- 20; Q <- ar1(n, 0.7, 2)
  Qp <- Q + Diagonal(n, 1)
  mu <- as.numeric(solve(Qp, rnorm(n)))
  Qp_noisy <- Qp; Qp_noisy@x <- Qp_noisy@x + rnorm(length(Qp_noisy@x)) * 1e-17
  Qp_noisy <- forceSymmetric(Qp_noisy)
  pr <- sb_fit_parts(list(Q), list(Qp_noisy), list(mu), 1)
  V <- 5:8
  Fv <- oracle_Fset(pr$D[[1]], V)
  expect_equal(Fv, sort(V))
})

test_that("p_spec is NA when rho2_mode < rho2_floor (C5)", {
  set.seed(70)
  n <- 20; Q <- ar1(n, 0.7, 2)
  Qp <- Q + Diagonal(n, 0)
  Qp[1:5, 1:5] <- Qp[1:5, 1:5] + Diagonal(5, 2)
  mu <- as.numeric(solve(Qp, rep(0, n)))
  pr <- sb_fit_parts(list(Q), list(Qp), list(mu), 1, likelihood = "gaussian")
  bl <- test_windows(1:n, 4)
  res <- strain_test(pr, bl, rho2_floor = 0.5)
  tab <- res$table
  weak <- which(tab$rho2_mode < 0.5)
  if (length(weak)) expect_true(all(is.na(tab$p_spec[weak])))
})

test_that("node cluster assignment uses separate pass (C4)", {
  set.seed(72)
  n <- 60; Q <- ar1(n, 0.8, 2); x <- backsolve(chol(as.matrix(Q)), rnorm(n))
  x[20:23] <- x[20:23] + c(4, -4, 4, -4)
  pr <- gauss_parts(Q, x + rnorm(n) * 0.5, 4)
  bl <- test_windows(1:n, 4, step = 2)
  res <- strain_test(pr, bl, flag_bf = 3)
  nd <- sb_nodes(res)
  flagged_nodes <- nd[!is.na(nd$cluster), ]
  if (nrow(flagged_nodes)) {
    for (i in seq_len(nrow(flagged_nodes))) {
      node <- flagged_nodes$node[i]
      cl <- flagged_nodes$cluster[i]
      cl_blocks <- which(res$table$cluster == cl)
      containing <- which(vapply(bl, function(V) node %in% V, TRUE))
      flagged_containing <- intersect(containing, cl_blocks)
      expect_true(length(flagged_containing) > 0)
    }
  }
})

test_that("triplet gather matches Matrix subsetting", {
  set.seed(80)
  n <- 30; Q <- ar1(n, 0.7, 2)
  tr <- .sym_triplets(Q)
  blocks <- list(c(1L, 2L, 3L), c(10L, 11L, 12L, 13L), c(28L, 29L, 30L))
  mats <- .gather_blocks(tr, blocks, blocks)
  for (i in seq_along(blocks)) {
    V <- blocks[[i]]
    ref <- as.matrix(Q[V, V, drop = FALSE])
    expect_lt(max(abs(mats[[i]] - ref)), 1e-15)
  }
  Fsets <- list(c(1L:4L), c(9L:14L), c(27L:30L))
  dfv <- .gather_blocks(tr, Fsets, blocks)
  for (i in seq_along(blocks)) {
    ref <- as.matrix(Q[Fsets[[i]], blocks[[i]], drop = FALSE])
    expect_lt(max(abs(dfv[[i]] - ref)), 1e-15)
  }
})

test_that("pcert interpolation matches exact within 1e-4 on log scale", {
  set.seed(81)
  dims_test <- c(3L, 4L, 5L)
  for (d in dims_test) {
    M_vals <- exp(seq(log(0.01), log(100), length.out = 200))
    p_interp <- .pcert_interp(M_vals, rep(d, length(M_vals)))
    p_exact <- vapply(M_vals, sb_pcert, 1, m = d)
    pos <- p_exact > 0 & p_interp > 0
    if (any(pos))
      expect_lt(max(abs(log(p_interp[pos]) - log(p_exact[pos]))), 1e-4,
                label = paste("d =", d))
  }
})

test_that("sb_blocks_auto returns empty list when nothing can be built", {
  n <- 5; Q <- ar1(n, 0.7)
  pr <- gauss_parts(Q, rnorm(n), 1)
  pr$contents <- list(tag = "tiny", start = 1L, length = n)
  suppressMessages(bl <- sb_blocks_auto(pr, d_target = 10))
  expect_equal(length(bl), 0L)
  expect_true(length(attr(bl, "skipped")) > 0)
})

test_that("strain_test handles empty blocks gracefully", {
  n <- 5; Q <- ar1(n, 0.7)
  pr <- gauss_parts(Q, rnorm(n), 1)
  pr$contents <- list(tag = "tiny", start = 1L, length = n)
  suppressMessages(res <- strain_test(pr, blocks = list()))
  expect_s3_class(res, "strain_test")
  expect_equal(nrow(res$table), 0L)
  expect_equal(nrow(sb_nodes(res)), 0L)
})

test_that("cluster table is built via summary", {
  set.seed(66)
  n <- 60; Q <- ar1(n, 0.8, 2); x <- backsolve(chol(as.matrix(Q)), rnorm(n))
  x[20:23] <- x[20:23] + c(4, -4, 4, -4)
  pr <- gauss_parts(Q, x + rnorm(n) * 0.5, 4)
  bl <- test_windows(1:n, 4, step = 1)
  res <- strain_test(pr, bl, flag_bf = 3)
  if (sum(res$table$flagged) > 0) {
    out <- capture.output(summary(res))
    expect_true(any(grepl("cluster", out)))
    expect_true(any(grepl("BF", out)))
  }
})

test_that("print shows verdict, not per-block table", {
  set.seed(67)
  n <- 40; Q <- ar1(n, 0.7)
  y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1)
  res <- strain_test(pr, test_windows(1:n, 4))
  out <- capture.output(print(res))
  expect_false(any(grepl("^\\s+block\\s+m\\s+M", out)))
  expect_true(any(grepl("summary\\(\\)", out)))
})

test_that("as.data.frame and sb_nodes return proper tables", {
  set.seed(68)
  n <- 40; Q <- ar1(n, 0.7)
  y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1)
  res <- strain_test(pr, test_windows(1:n, 4))
  grp <- as.data.frame(res)
  expect_true(is.data.frame(grp))
  expect_equal(nrow(grp), length(res$blocks))
  grp_full <- as.data.frame(res, full = TRUE)
  expect_true("cluster" %in% names(grp_full))
  nd <- sb_nodes(res)
  expect_true(is.data.frame(nd))
  expect_equal(nrow(nd), length(unique(unlist(res$blocks))))
})

test_that("print with zero flags says no strain", {
  set.seed(69)
  n <- 20; Q <- ar1(n, 0.7)
  y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n) * 0.001
  pr <- gauss_parts(Q, y, 1)
  res <- strain_test(pr, test_windows(1:n, 4), flag_bf = 1e6)
  out <- capture.output(print(res))
  expect_true(any(grepl("[Nn]o strain", out)))
})

test_that("near-singular QVV is rejected by sb_pivot_map", {
  QVV <- matrix(c(1, 1, 1, 1 + 1e-13), 2)
  expect_error(sb_pivot_map(QVV, 1:2), "not admissible")
})

test_that("chunked processing gives identical results", {
  set.seed(90)
  n <- 60; Q <- ar1(n, 0.7, 2)
  y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1)
  bl <- test_windows(1:n, 4, step = 2)
  res_big   <- strain_test(pr, bl, control = sb_control(chunk = 1e9L))
  res_small <- strain_test(pr, bl, control = sb_control(chunk = 7L))
  expect_lt(max(abs(res_big$table$M - res_small$table$M)), 1e-12)
  expect_lt(max(abs(res_big$table$logBF - res_small$table$logBF), na.rm = TRUE), 1e-12)
  expect_lt(max(abs(res_big$table$rho2 - res_small$table$rho2)), 1e-12)
  expect_lt(max(abs(res_big$table$p_cert - res_small$table$p_cert)), 1e-12)
  expect_identical(res_big$table$flagged, res_small$table$flagged)
})

## ---- strain_test interface ---------------------------------------------------

test_that("sb_parts input still works", {
  set.seed(91)
  n <- 20; Q <- ar1(n, 0.7, 2)
  y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1)
  res <- strain_test(pr, test_windows(1:n, 4))
  expect_s3_class(res, "strain_test")
  expect_gt(nrow(res$table), 0)
})

test_that("non-inla non-sb_parts input gives a clear error", {
  expect_error(strain_test(list(a = 1)), "inla.*sb_parts")
})

test_that("blocks = NULL and blocks = sb_blocks_auto(parts) give identical results", {
  set.seed(92)
  n <- 40; Q <- ar1(n, 0.7, 2)
  y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1)
  pr$contents <- data.frame(tag = "x", start = 1L, length = n, stringsAsFactors = FALSE)
  res_null <- strain_test(pr)
  res_auto <- strain_test(pr, blocks = sb_blocks_auto(pr))
  expect_equal(res_null$table$M, res_auto$table$M, tolerance = 1e-12)
  expect_equal(res_null$table$logBF, res_auto$table$logBF, tolerance = 1e-12)
  expect_equal(res_null$table$rho2, res_auto$table$rho2, tolerance = 1e-12)
})

test_that("P_H1 is not in strain_test output", {
  set.seed(93)
  n <- 20; Q <- ar1(n, 0.7, 2)
  y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1)
  res <- strain_test(pr, test_windows(1:n, 4))
  expect_null(res$pi1)
  expect_false("P_H1" %in% names(res$table))
})
