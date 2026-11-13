## v17 Steps 4-5: the certificate and the spectral p-value.

test_that("expected-shortfall critical values match tabulated values", {
  tab <- list(c(1, .01, 6.769), c(5, .01, 25.178), c(2, .05, 4.158),
              c(20, .001, 165.562), c(50, .01, 194.327))
  for (z in tab) expect_lt(abs(crit_upper(z[1], z[2]) - z[3]), 2e-3)
})

test_that("p_cert at the critical value equals alpha; worked examples", {
  for (m in c(1, 5, 20)) for (al in c(.05, .01))
    expect_lt(abs(hb_pcert(crit_upper(m, al), m) - al), 1e-6)
  expect_lt(abs(hb_pcert(11, 5) - 0.0492), 5e-4)
  expect_lt(abs(hb_pcert(90, 20) - 0.00781), 5e-5)
})

test_that("stop-loss and expected shortfall agree with Monte Carlo", {
  set.seed(10)
  for (m in c(1, 5)) {
    S <- hb_score(rchisq(2e6, m), m)
    for (t in c(0, 3)) expect_lt(rel(hb_stoploss(t, m), mean(pmax(S - t, 0))), 0.01)
    qq <- quantile(S, 0.99); expect_lt(rel(crit_upper(m, 0.01), mean(S[S >= qq])), 0.02)
  }
})

test_that("the certificate is sharp: the degenerate observation attains alpha", {
  ## Y = 1{S >= q+}: M = E[S | S >= q+] = c+ w.p. alpha, and otherwise
  ## M = E[S | S < q+] = -alpha c+ / (1 - alpha) < c+ (since E S = 0).
  ## Hence P(M >= c+) = alpha exactly; check both ingredients.
  for (m in c(1, 5, 20)) for (al in c(.05, .01)) {
    q <- quantile_upper(m, al); cp <- crit_upper(m, al)
    expect_lt(abs(hb_score_tail(q, m) - al), 1e-10)
    expect_lt(abs((hb_stoploss(q, m) + q * al) / al - cp), 1e-10)   # E[S 1{S>=q}] / alpha
    expect_lt(-al * cp / (1 - al), cp)
  }
})

test_that("null variance of M is p4 + p2^2/2 (Gaussian likelihood)", {
  set.seed(12)
  a <- c(0.1, 0.4, 0.7, 0.9); Z <- matrix(rnorm(4e6), 4)
  Ms <- colSums(a * (Z^2 - 1))^2 / 4 - colSums(a^2 * Z^2) + sum(a^2) / 2
  expect_lt(rel(var(Ms), sum(a^4) + 0.5 * sum(a^2)^2), 0.03)
})

test_that("p_spec: isotropic closed form and general-spectrum Monte Carlo", {
  set.seed(13)
  a0 <- 0.6; m <- 4; Mv <- 1.3; W <- rchisq(1e6, m)
  expect_lt(abs(hb_pspec(Mv, rep(a0, m)) - mean(a0^2 * hb_score(W, m) >= Mv)), 2e-3)
  a <- c(0.1, 0.4, 0.7, 0.9); Z <- matrix(rchisq(4e6, 1), 4)
  Ms <- colSums(a * (Z - 1))^2 / 4 - colSums(a^2 * Z) + sum(a^2) / 2
  expect_lt(abs(hb_pspec(0.8, a, R = 4e5) - mean(Ms >= 0.8)), 3e-3)
})

test_that("null sizes on an AR(1) chain: p_cert <= alpha, p_spec ~ alpha", {
  set.seed(14)
  n <- 80; Q <- ar1(n, 0.8, 2); V <- 38:41; R <- chol(as.matrix(Q))
  G <- matrix(rchisq(4 * 2e4, 1), 4); nrep <- 3000
  pc <- ps <- numeric(nrep)
  for (r in seq_len(nrep)) {
    y <- backsolve(R, rnorm(n)) + rnorm(n)
    cr <- hb_block_core(gauss_parts(Q, y, 1), V)
    M0 <- hb_M_node(cr$a, cr$d)
    pc[r] <- hb_pcert(M0, 4); ps[r] <- hb_pspec(M0, cr$a, G = G)
  }
  se <- function(p) 2.5 * sqrt(p * (1 - p) / nrep)
  expect_lte(mean(pc <= .05), .05 + se(.05))
  expect_lte(mean(pc <= .10), .10 + se(.10))
  expect_lt(abs(mean(ps <= .05) - .05), se(.05))
  expect_lt(abs(mean(ps <= .20) - .20), se(.20))
})
