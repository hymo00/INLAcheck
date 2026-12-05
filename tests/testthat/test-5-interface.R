## Interface: error messages, sb_parts input, blocks=NULL, skipped, print snapshots.

test_that("inla fit without config gives informative error", {
  fake_fit <- structure(list(misc = list(configs = NULL)), class = "inla")
  expect_error(inla.check(fake_fit), "config")
  ## Non-inla non-sb_parts input
  expect_error(inla.check(list(a = 1)), "inla.*sb_parts")
})

test_that("sb_parts input works", {
  set.seed(91)
  n <- 20; Q <- ar1(n, 0.7, 2)
  y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1)
  res <- inla.check(pr, test_windows(1:n, 4))
  expect_s3_class(res, "inla.check")
  expect_gt(nrow(res$table), 0)
  ## blocks = "prior" and "posterior" string shortcuts
  pr$contents <- list(tag = "x", start = 1L, length = n)
  res_pr <- inla.check(pr, blocks = "prior")
  res_po <- inla.check(pr, blocks = "posterior")
  expect_equal(res_pr$block_source, "prior")
  expect_equal(res_po$block_source, "posterior")
})

test_that("blocks = NULL gives same result as inla.check.blocks", {
  set.seed(92)
  n <- 40; Q <- ar1(n, 0.7, 2)
  y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1)
  pr$contents <- data.frame(tag = "x", start = 1L, length = n, stringsAsFactors = FALSE)
  res_null <- inla.check(pr)
  res_auto <- inla.check(pr, blocks = inla.check.blocks(pr))
  expect_equal(res_null$table$M, res_auto$table$M, tolerance = 1e-12)
  expect_equal(res_null$table$logBF, res_auto$table$logBF, tolerance = 1e-12)
})

test_that("not assessed is reported for skipped components", {
  set.seed(93)
  n <- 5; Q <- ar1(n, 0.7)
  pr <- gauss_parts(Q, rnorm(n), 1)
  pr$contents <- list(tag = "tiny", start = 1L, length = n)
  suppressMessages(bl <- inla.check.blocks(pr, d_target = 10))
  expect_equal(length(bl), 0L)
  expect_true(length(attr(bl, "skipped")) > 0)
  suppressMessages(res <- inla.check(pr, blocks = list()))
  expect_s3_class(res, "inla.check")
  expect_equal(nrow(res$table), 0L)
})

test_that("print and summary snapshots", {
  withr::local_options(cli.num_colors = 1L)
  ## Flagged clusters (Gaussian)
  set.seed(40)
  n <- 200; Q <- ar1(n, 0.8, 2)
  x <- backsolve(chol(as.matrix(Q)), rnorm(n))
  x[101:104] <- x[101:104] + c(3, -3, 3, -3)
  pr <- gauss_parts(Q, x + rnorm(n) * 0.5, 4)
  pr$contents <- list(tag = "idx", start = 1L, length = n)
  res <- inla.check(pr, test_windows(1:n, 4))
  expect_snapshot(print(res))
  expect_snapshot(summary(res))
  ## No flags, some weakly informed
  set.seed(80)
  n2 <- 40; Q2 <- ar1(n2, 0.9, 10)
  Qp2 <- Q2 + Diagonal(n2, 0.01)
  mu2 <- as.numeric(solve(Qp2, rnorm(n2) * 0.01))
  pr2 <- inla.check.parts.manual(list(Q2), list(Qp2), list(mu2), 1, likelihood = "gaussian")
  pr2$contents <- list(tag = "x", start = 1L, length = n2)
  res2 <- inla.check(pr2, test_windows(1:n2, 4), rho2_floor = 0.5)
  expect_snapshot(print(res2))
  ## Skipped random effect + fixed effect
  set.seed(90)
  n3 <- 60; Q3 <- ar1(n3 + 4L, 0.7, 2)
  x3 <- backsolve(chol(as.matrix(Q3)), rnorm(n3 + 4L))
  pr3 <- gauss_parts(Q3, x3 + rnorm(n3 + 4L) * 0.5, 4)
  pr3$contents <- list(tag = c("u", "(Intercept)", "v"),
                       start = c(1L, n3 + 1L, n3 + 2L),
                       length = c(n3, 1L, 3L))
  blocks3 <- test_windows(1:n3, 4)
  attr(blocks3, "component") <- rep("u", length(blocks3))
  res3 <- inla.check(pr3, blocks3)
  res3$skipped <- c(v = "too few nodes")
  expect_snapshot(print(res3))
  ## Non-Gaussian summary (p_approx instead of p_spec)
  res_ng <- res
  res_ng$likelihood <- "poisson"
  res_ng$table$p_approx <- res_ng$table$p_spec
  res_ng$table$p_spec <- NULL
  expect_snapshot(summary(res_ng))
})

test_that("as.data.frame columns and full mode", {
  set.seed(40)
  n <- 200; Q <- ar1(n, 0.8, 2)
  x <- backsolve(chol(as.matrix(Q)), rnorm(n))
  x[101:104] <- x[101:104] + c(3, -3, 3, -3)
  pr <- gauss_parts(Q, x + rnorm(n) * 0.5, 4)
  pr$contents <- list(tag = "idx", start = 1L, length = n)
  res <- inla.check(pr, test_windows(1:n, 4))
  df <- as.data.frame(res)
  expected_cols <- c("block", "component", "nodes", "BF", "ρ²", "p_univ",
                     "reading", "cluster", "kappa_hat", "p_spec")
  expect_equal(names(df), expected_cols)
  expect_true(is.character(df$nodes))
  ## full = TRUE adds technical columns, keeping default columns first
  df_full <- as.data.frame(res, full = TRUE)
  expect_equal(names(df_full)[seq_along(expected_cols)], expected_cols)
  expect_true("M" %in% names(df_full))
  expect_true("logB_minus" %in% names(df_full))
  expect_true("min_a" %in% names(df_full))
  expect_gt(ncol(df_full), ncol(df))
  ## Non-Gaussian: p_approx column, non-NA on flagged blocks
  res_ng <- res; res_ng$likelihood <- "poisson"
  res_ng$table$p_approx <- res_ng$table$p_spec
  res_ng$table$p_spec <- NULL
  df_ng <- as.data.frame(res_ng)
  expect_true("p_approx" %in% names(df_ng))
  expect_false("p_spec" %in% names(df_ng))
  expect_true(all(!is.na(df_ng$p_approx[df_ng$reading == "strain"])))
  expect_true(all(is.na(df_ng$p_approx[df_ng$reading != "strain"])))
  ## flagged = TRUE filter
  df_flag <- as.data.frame(res, flagged = TRUE)
  expect_true(all(df_flag$reading == "strain"))
  ## BF unavailable: force NA logBF via two theta nodes, one with broken BF
  set.seed(41)
  n2 <- 20; Q2 <- ar1(n2, 0.5, 2)
  tau_e2 <- rep(1, n2)
  Qp2 <- Q2 + Diagonal(n2, tau_e2)
  mu2 <- as.numeric(solve(Qp2, rnorm(n2)))
  pr2 <- inla.check.parts.manual(list(Q2, Q2), list(Qp2, Qp2), list(mu2, mu2), c(0.5, 0.5),
                       likelihood = "gaussian")
  bl2 <- test_windows(1:n2, 4)
  real_sb <- INLAcheck:::.score_batch
  call_count <- 0L
  res2 <- local({
    local_mocked_bindings(
      .score_batch = function(a_mat, d_mat, gamma) {
        call_count <<- call_count + 1L
        sc <- real_sb(a_mat, d_mat, gamma)
        if (call_count == 1L) sc$logB_lo[1] <- NA_real_
        sc
      }, .package = "INLAcheck")
    inla.check(pr2, bl2)
  })
  expect_true(any(res2$table$reading == "BF unavailable"))
  expect_false(any(is.na(res2$table$logBF) &
                   res2$table$reading == "no strain (informed)"))
})

test_that(".fast_gather_si errors on missing entries", {
  expect_error(INLAcheck:::.fast_gather_si(1:10, c(1L, 0L, 3L), 1, 3),
               "selected-inverse missing")
  expect_equal(INLAcheck:::.fast_gather_si(c(2, 4, 6), c(1L, 2L, 3L), 1, 3),
               matrix(c(2, 4, 6), 1, 3))
})

test_that(".fast_gather_q treats nomatch as zero", {
  m <- INLAcheck:::.fast_gather_q(c(10, 20, 30), c(1L, 0L, 3L), 1, 3)
  expect_equal(as.numeric(m), c(10, 0, 30))
})

test_that(".same_pattern detects changed sparsity", {
  G1 <- as(as(ar1(6, 0.5), "generalMatrix"), "CsparseMatrix")
  bp <- INLAcheck:::.precompute_gather(G1, list(1:3, 4:6), list(1:4, 3:6))
  expect_true(INLAcheck:::.same_pattern(G1, bp))
  G2 <- G1; G2[1, 6] <- 0.01
  G2 <- as(as(G2, "generalMatrix"), "CsparseMatrix")
  expect_false(INLAcheck:::.same_pattern(G2, bp))
})

test_that("two-stage theta integration matches full integration", {
  set.seed(95)
  n <- 100
  Q1 <- ar1(n, 0.7, 2); Q2 <- ar1(n, 0.7, 1.5); Q3 <- ar1(n, 0.7, 2.5)
  tau_e <- 1
  x <- backsolve(chol(as.matrix(Q1)), rnorm(n))
  x[51:54] <- x[51:54] + c(3, -3, 3, -3)
  y <- x + rnorm(n, sd = 1)
  Qp1 <- Q1 + Diagonal(n, tau_e)
  Qp2 <- Q2 + Diagonal(n, tau_e)
  Qp3 <- Q3 + Diagonal(n, tau_e)
  mu1 <- as.numeric(solve(Qp1, tau_e * y))
  mu2 <- as.numeric(solve(Qp2, tau_e * y))
  mu3 <- as.numeric(solve(Qp3, tau_e * y))
  bl <- test_windows(1:n, 4)

  ## K=1 (EB): all blocks theta_integrated = TRUE
  pr1 <- inla.check.parts.manual(list(Q1), list(Qp1), list(mu1), 1, likelihood = "gaussian")
  res_eb <- inla.check(pr1, bl)
  expect_true(all(res_eb$table$theta_integrated))

  ## K=3: screening vs full integration
  pr3 <- inla.check.parts.manual(list(Q1, Q2, Q3), list(Qp1, Qp2, Qp3),
                       list(mu1, mu2, mu3), c(0.5, 0.3, 0.2),
                       likelihood = "gaussian")
  res_scr <- inla.check(pr3, bl)
  res_all <- inla.check(pr3, bl, control = inla.check.control(screen_bf = 0))

  ## screen_bf = 0 integrates all blocks
  expect_true(all(res_all$table$theta_integrated))

  ## Candidates' values match full integration
  cand <- which(res_scr$table$theta_integrated)
  expect_true(length(cand) > 0 || !any(res_all$table$flagged))
  if (length(cand)) {
    expect_equal(res_scr$table$M[cand], res_all$table$M[cand], tolerance = 1e-8)
    expect_equal(res_scr$table$logBF[cand], res_all$table$logBF[cand], tolerance = 1e-8)
    expect_equal(res_scr$table$rho2[cand], res_all$table$rho2[cand], tolerance = 1e-8)
    expect_equal(res_scr$table$p_univ[cand], res_all$table$p_univ[cand], tolerance = 1e-8)
  }

  ## Flags identical
  expect_identical(res_scr$table$flagged, res_all$table$flagged)

  ## theta_integrated visible in full data.frame
  df_full <- as.data.frame(res_scr, full = TRUE)
  expect_true("theta_integrated" %in% names(df_full))
})

test_that("pattern change triggers recompute in inla.check", {
  set.seed(94)
  n <- 20
  Q1 <- ar1(n, 0.7, 2); Q2 <- ar1(n, 0.3, 1)
  Qp <- Q1 + Diagonal(n, 1)
  mu <- as.numeric(solve(Qp, rnorm(n)))
  pr <- inla.check.parts.manual(list(Q1, Q2), list(Qp, Qp), list(mu, mu), c(0.5, 0.5),
                     likelihood = "gaussian")
  bl <- test_windows(1:n, 4)
  expect_no_error(inla.check(pr, bl))
})
