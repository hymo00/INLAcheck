## inla.check.lift: C1+C2=R, generalised-determinant identity, null space under constraint.

test_that("C1 + C2 = R", {
  n <- 20; R <- rw1(n, 2); V <- 7:12
  lm <- .inla.check.lift_matrices(R, V, constr = NULL)
  expect_lt(max(abs(lm$C1 + lm$C2 - R)), 1e-10)
  ## Also check the lifted precision reproduces Q(s)
  R2 <- rw1(12); lm2 <- .inla.check.lift_matrices(R2, 5:7, constr = NULL); s <- 1.7
  T_map <- sb_pivot_map(R2[5:7, 5:7, drop = FALSE], 5:7, NULL, "conditional")$T
  G_oracle <- R2[, 5:7] %*% crossprod(T_map) %*% Matrix::t(R2[, 5:7])
  G_oracle <- Matrix::drop0(G_oracle, tol = 1e-12)
  expect_lt(max(abs(lm2$C2 - G_oracle)), 1e-10)
})

test_that("generalised-determinant identity: -d log s", {
  n <- 20; R <- rw1(n, 1); V <- 6:12; A <- matrix(1, 1, n)
  lm <- .inla.check.lift_matrices(R, V, constr = A)
  d_expected <- length(V) - 1L
  gld <- function(M) {
    ev <- eigen(as.matrix(M), symmetric = TRUE, only.values = TRUE)$values
    sum(log(ev[ev > 1e-12]))
  }
  ld_R <- gld(R)
  for (s in c(0.4, 2.5, 7)) {
    ld_Qs <- gld(lm$C1 + lm$C2 / s)
    expect_lt(abs((ld_Qs - ld_R) - (-d_expected * log(s))), 1e-8,
              label = sprintf("s = %.1f", s))
  }
})

test_that("null space preserved under constraint", {
  n <- 15; R <- rw1(n, 1); V <- 5:10; A <- matrix(1, 1, n)
  lm <- .inla.check.lift_matrices(R, V, constr = A)
  ones <- rep(1, n)
  expect_lt(max(abs(as.numeric(lm$C1 %*% ones))), 1e-10)
  expect_lt(max(abs(as.numeric(lm$C2 %*% ones))), 1e-10)
})
