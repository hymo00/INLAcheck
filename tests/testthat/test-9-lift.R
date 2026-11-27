## sb_lift / .sb_lift_matrices tests (no live INLA needed).

test_that("(a) C1 + C2 equals R", {
  n <- 20; R <- rw1(n, 2)
  V <- 7:12
  lm <- .sb_lift_matrices(R, V, constr = NULL)
  expect_lt(max(abs(lm$C1 + lm$C2 - R)), 1e-10)
})

test_that("(b) C2 equals R[,V] t(T) T R[V,]", {
  n <- 20; R <- rw1(n, 2)
  V <- 7:12
  T_map <- sb_pivot_map(R[V, V, drop = FALSE], V, NULL, "conditional")$T
  G_oracle <- R[, V, drop = FALSE] %*% crossprod(T_map) %*% Matrix::t(R[, V, drop = FALSE])
  G_oracle <- Matrix::drop0(G_oracle, tol = 1e-12)
  lm <- .sb_lift_matrices(R, V, constr = NULL)
  expect_lt(max(abs(lm$C2 - G_oracle)), 1e-10)
})

test_that("(c) RW1 sum-to-zero: C1 and C2 preserve null space", {
  n <- 15; R <- rw1(n, 1)
  V <- 5:10
  A <- matrix(1, 1, n)
  lm <- .sb_lift_matrices(R, V, constr = A)
  ones <- rep(1, n)
  expect_lt(max(abs(as.numeric(lm$C1 %*% ones))), 1e-10)
  expect_lt(max(abs(as.numeric(lm$C2 %*% ones))), 1e-10)
})

test_that("(d) generalised log-det of C1 + C2/s minus R equals -d*log(s)", {
  n <- 20; R <- rw1(n, 1)
  V <- 6:12
  A <- matrix(1, 1, n)
  lm <- .sb_lift_matrices(R, V, constr = A)
  d_expected <- length(V) - 1L

  gld <- function(M) {
    ev <- eigen(as.matrix(M), symmetric = TRUE, only.values = TRUE)$values
    sum(log(ev[ev > 1e-12]))
  }
  ld_R <- gld(R)

  for (s in c(0.4, 2.5, 7)) {
    Qs <- lm$C1 + lm$C2 / s
    ld_Qs <- gld(Qs)
    expect_lt(abs((ld_Qs - ld_R) - (-d_expected * log(s))), 1e-8,
              label = sprintf("log-det at s = %.1f", s))
  }
})
