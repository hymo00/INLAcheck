## sb_refit: generic3 tests (require a live INLA binary).

test_that("(a) generic3 Q matches tau * [(R - G) + G/s] at fixed hypers", {
  skip_if_no_inla()

  set.seed(43)
  n <- 100; x <- rnorm(n); x[41:50] <- rnorm(10, sd = 5)
  y <- x + rnorm(n, sd = 0.5)
  fit <- INLA::inla(y ~ -1 + f(idx, model = "iid"),
                    data = data.frame(y = y, idx = 1:n), family = "gaussian",
                    control.compute = list(config = TRUE))
  parts <- sb_from_inla(fit)
  ct <- parts$contents; j <- which(ct$tag == "idx")
  R <- .sb_extract_R(fit, "idx", parts)
  blocks <- lapply(seq(1, n - 2, by = 3), function(s) s:min(s + 2L, n))
  res <- strain_test(fit, blocks)

  V <- res$blocks[[which.max(res$table$logBF)]] - (ct$start[j] - 1L)
  lm <- .sb_lift_matrices(R, V, NULL)

  for (s_val in c(1, 0.2, 5)) {
    th <- -log(s_val)
    Qg3 <- lm$C1 + exp(th) * lm$C2
    Qexp <- R; diag(Qexp)[V] <- 1 / s_val
    expect_lt(max(abs(Qg3 - Qexp)), 1e-8,
              label = sprintf("Q mismatch at s = %.1f", s_val))
  }
})

test_that("(b) planted RW1: s median > 1.5 and clears flags", {
  skip_if_no_inla()

  set.seed(201); n <- 100
  dx <- rnorm(n - 1, sd = 1 / sqrt(2))
  dx[40:54] <- rnorm(15, sd = 4 / sqrt(2))
  x <- c(0, cumsum(dx)); x <- x - mean(x)
  y <- 3 + x + rnorm(n, sd = 0.1)
  fit <- INLA::inla(y ~ 1 + f(idx, model = "rw1", constr = TRUE),
                    data = data.frame(y = y, idx = 1:n), family = "gaussian",
                    control.compute = list(config = TRUE))
  blocks <- lapply(seq(1, n - 2, by = 3), function(s) s:min(s + 2L, n))
  res <- strain_test(fit, blocks)
  expect_gt(nrow(res$clusters), 0)

  fit2 <- sb_refit(fit, res)
  ri <- attr(fit2, "sb_refit")
  expect_gt(ri$mlik_diff, 0)
  expect_gt(ri$clusters[[1]]$s$median, 1.5)

  res2 <- strain_test(fit2, blocks)
  expect_lt(sum(res2$table$flagged), sum(res$table$flagged))
})

test_that("(c) forced null: s interval covers 1", {
  skip_if_no_inla()

  set.seed(301); n <- 60
  x0 <- cumsum(rnorm(n, sd = 0.5)); x0 <- x0 - mean(x0)
  y0 <- 3 + x0 + rnorm(n, sd = 0.5)
  fit <- INLA::inla(y ~ 1 + f(idx, model = "rw1", constr = TRUE),
                    data = data.frame(y = y0, idx = 1:n), family = "gaussian",
                    control.compute = list(config = TRUE))
  blocks <- lapply(seq(1, n - 2, by = 3), function(s) s:min(s + 2L, n))
  res <- strain_test(fit, blocks)

  fit2 <- sb_refit(fit, res, force = TRUE)
  ri <- attr(fit2, "sb_refit")
  s <- ri$clusters[[1]]$s
  expect_lte(s$q025, 1)
  expect_gte(s$q975, 1)
  expect_lte(ri$mlik_diff, 0.5)
})

test_that("(d) sb_refit does not write to globalenv", {
  skip_if_no_inla()

  set.seed(201); n <- 100
  dx <- rnorm(n - 1, sd = 1 / sqrt(2))
  dx[40:54] <- rnorm(15, sd = 4 / sqrt(2))
  x <- c(0, cumsum(dx)); x <- x - mean(x)
  y <- 3 + x + rnorm(n, sd = 0.1)
  fit <- INLA::inla(y ~ 1 + f(idx, model = "rw1", constr = TRUE),
                    data = data.frame(y = y, idx = 1:n), family = "gaussian",
                    control.compute = list(config = TRUE))
  blocks <- lapply(seq(1, n - 2, by = 3), function(s) s:min(s + 2L, n))
  res <- strain_test(fit, blocks)

  before <- ls(globalenv())
  fit2 <- sb_refit(fit, res)
  after <- ls(globalenv())
  expect_equal(sort(after), sort(before))
})

test_that("(e) iid planted: refit clears flags in shocked region", {
  skip_if_no_inla()

  set.seed(43)
  n <- 100; x <- rnorm(n); x[41:50] <- rnorm(10, sd = 5)
  y <- x + rnorm(n, sd = 0.5)
  fit <- INLA::inla(y ~ -1 + f(idx, model = "iid"),
                    data = data.frame(y = y, idx = 1:n), family = "gaussian",
                    control.compute = list(config = TRUE))
  blocks <- lapply(seq(1, n - 2, by = 3), function(s) s:min(s + 2L, n))
  res <- strain_test(fit, blocks)
  expect_gt(nrow(res$clusters), 0)

  fit2 <- sb_refit(fit, res)
  ri <- attr(fit2, "sb_refit")
  expect_gt(ri$mlik_diff, 0)
  expect_gt(ri$clusters[[1]]$s$median, 1)

  res2 <- strain_test(fit2, blocks)
  shock_blocks <- which(vapply(blocks, function(b) any(b %in% 41:50), TRUE))
  shock_flags_before <- sum(res$table$flagged[shock_blocks])
  shock_flags_after <- sum(res2$table$flagged[shock_blocks])
  expect_lte(shock_flags_after, shock_flags_before)
})
