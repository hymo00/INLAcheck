## inference.R -- v17 Steps 2-7: score, calibration, and Bayes factor.
##
## Score (Steps 2-3): the radial score and its posterior summaries.
## Calibration (Steps 4-5): conservative certificate and spectral p-value.
## Bayes factor (Step 7): refit-free BF against the reciprocal scale mixture.

## ---- score (v17 Steps 2-3) --------------------------------------------------
##
##   S_m(q)   = (1/4){q^2 - 2(m+2) q + m(m+2)} = 2 L_2(q)              (eq:score)
##   M        = E_0[S_m(Q) | Y]
##            = delta^2/4 + tr(A^2)/2 - b'Ab,  delta = ||b||^2 - tr A   (eq:Mk)
##            = (sum d^2 - sum a)^2/4 + sum a^2/2 - sum a d^2   in the eigenbasis
##   kappa_hat = 12 M / {m(m+2)}         attenuated severity (prop:atten)
##   rho2      = (2 p4 + p2^2) / {m(m+2)},  p_r = sum a^r            (eq:rho)

#' The radial score S_m(q) (eq:score).
#' @noRd
sb_score <- function(q, m) 0.25 * (q^2 - 2 * (m + 2) * q + m * (m + 2))

#' Posterior mean of the score at one node (eq:Mk), from the eigen-quantities.
#' @param a eigenvalues of A = I - C.
#' @param d U'b.
#' @noRd
sb_M_node <- function(a, d) {
  (sum(d^2) - sum(a))^2 / 4 + sum(a^2) / 2 - sum(a * d^2)
}

#' Attenuated severity kappa_hat = 12 M / {m(m+2)}.
#' @noRd
sb_kappa <- function(M, m) 12 * M / (m * (m + 2))

#' Information retention rho2 (eq:rho). Exact for a Gaussian likelihood at
#' fixed theta; a descriptive plug-in otherwise. Negative a_j (non-log-concave
#' approximations) are kept: they are reported separately as `min_a`.
#' @noRd
sb_rho2 <- function(a) {
  m <- length(a)
  (2 * sum(a^4) + sum(a^2)^2) / (m * (m + 2))
}

## ---- calibration (v17 Steps 4-5) --------------------------------------------
##
## Step 4, p_cert. M is a conditional expectation of S_m(Q), Q ~ chi^2_m, so
## M <=_cx S_m(Q) for every likelihood (cor:master). Markov on the stop-loss
## transform gives  P_0(M >= c) <= inf_{t<c} E(S - t)_+ / (c - t).
## At the optimum t*, d/dt of the bound is 0, i.e. SL(t*) = (c - t*) P(S > t*),
## and the bound equals P(S > t*). Everything is closed form (incomplete gamma).
##
## Step 5, p_spec. For a Gaussian likelihood at fixed theta, b ~ N(0, A), so
##   M =d U^2/4 - V + p2/2,  U = sum a_j (g_j - 1),  V = sum a_j^2 g_j,
## g_j iid chi^2_1 (thm:spec, eq:speclaw). Exact only in that setting.

## ---- reference law of S_m(Q), Q ~ chi^2_m --------------------------------

#' `E[Q^j 1{Q > u}]` (upper) or `E[Q^j 1{Q < u}]` (lower) for Q ~ chi^2_m.
#' Uses Q^j f_m(q) = 2^j (m/2)_j f_{m+2j}(q).
#' @noRd
chisq_trunc_mom <- function(j, u, m, upper = TRUE) {
  2^j * exp(lgamma(m / 2 + j) - lgamma(m / 2)) *
    stats::pchisq(max(u, 0), df = m + 2 * j, lower.tail = !upper)
}

#' P{S_m(Q) > t}. Two-sided in Q because S_m(q) = (q - K)^2/4 - K/2, K = m + 2.
#' @noRd
sb_score_tail <- function(t, m) {
  K <- m + 2; r2 <- 4 * t + 2 * K
  if (r2 <= 0) return(1)
  r <- sqrt(r2)
  stats::pchisq(K + r, m, lower.tail = FALSE) + (if (K - r > 0) stats::pchisq(K - r, m) else 0)
}

#' Stop-loss transform `E[(S_m(Q) - t)_+]`.
#' @noRd
sb_stoploss <- function(t, m) {
  K <- m + 2; r2 <- 4 * t + 2 * K
  if (r2 <= 0) return(-t)                       # S >= t a.s. and E S = 0
  r <- sqrt(r2)
  piece <- function(u, upper) {
    0.25 * chisq_trunc_mom(2, u, m, upper) - K / 2 * chisq_trunc_mom(1, u, m, upper) +
      (m * K / 4 - t) * stats::pchisq(max(u, 0), m, lower.tail = !upper)
  }
  out <- piece(K + r, TRUE)
  if (K - r > 0) out <- out + piece(K - r, FALSE)
  max(out, 0)
}

#' Universal conservative certificate p_cert(M) (v17 Step 4)
#'
#' Valid for every observation likelihood at the exact-posterior level, and
#' for the hyperparameter-integrated statistic. Conservative for weakly
#' informed blocks (v17 Sec. "Why it is conservative").
#' @param M observed posterior mean of the score.
#' @param m pivot dimension.
#' @return the p-value.
#' @export
sb_pcert <- function(M, m) {
  if (!is.finite(M) || M <= 0) return(1)
  lo <- -(m + 2) / 2                            # S_m >= lo almost surely
  f <- function(t) sb_stoploss(t, m) + (t - M) * sb_score_tail(t, m)
  fu <- f(M)
  if (fu <= 0) return(sb_score_tail(M, m))
  t0 <- stats::uniroot(f, c(lo, M), f.lower = -M, f.upper = fu, tol = 1e-12)$root
  min(1, sb_score_tail(t0, m))
}

## ---- Gaussian-likelihood spectral law ------------------------------------

#' Fixed-theta spectral p-value p_spec(M; a) (v17 Step 5)
#'
#' Exact only for a Gaussian likelihood at fixed hyperparameters. Isotropic
#' spectra use the closed form \eqn{P(|W - K| \ge \sqrt{4M/a^2 + 2K})},
#' \eqn{W \sim \chi^2_m}; otherwise Monte Carlo over the \eqn{g_j}.
#' @param M observed nodewise statistic.
#' @param a spectrum (eigenvalues of \eqn{A = I - C}) at that node.
#' @param G optional m x R matrix of \eqn{\chi^2_1} draws (common random numbers).
#' @param R number of draws when `G` is not supplied.
#' @return the p-value.
#' @export
sb_pspec <- function(M, a, G = NULL, R = 1e5L) {
  m <- length(a); a <- pmax(a, 0)
  if (max(a) <= 0) return(if (M > 0) 0 else 1)     # uninformed: M = 0 a.s.
  if (max(a) - min(a) <= 1e-8 * max(a)) return(sb_score_tail(M / a[1]^2, m))
  if (is.null(G)) G <- matrix(stats::rchisq(m * R, 1), m)
  G <- G[seq_len(m), , drop = FALSE]
  U <- colSums(a * (G - 1)); V <- colSums(a^2 * G)
  (1 + sum(U^2 / 4 - V + sum(a^2) / 2 >= M)) / (ncol(G) + 1)
}

## ---- Bayes factor (v17 Step 7) ----------------------------------------------
##
## Refit-free Bayes factor against the reciprocal scale mixture (eq:recip)
##   S = 1/gamma  w.p. gamma/(gamma+1),   S = gamma  w.p. 1/(gamma+1),
##   E S = 1,  kappa = 3 (gamma - 1)^2 / gamma   (default kappa = 3: gamma = phi^2).
## For X | Y ~ N(b, C), A = I - C = U diag(a) U', d = U'b (prop:Bs, eq:Bs):
##   log B(s) = -1/2 sum log(1 + a_j(s-1)) + (s-1)/2 sum d_j^2 / (1 + a_j(s-1))
##   BF = w- B(1/gamma) + w+ B(gamma)
## Integrity check (Sec. "Numerical behaviour"): needs 1 + a_j(gamma - 1) > 0.

#' gamma for a design severity: solve 3 (g - 1)^2 / g = kappa, g > 1.
#' (g^2 - (2 + kappa/3) g + 1 = 0.)
#' @noRd
sb_gamma <- function(kappa = 3) {
  s <- 2 + kappa / 3
  (s + sqrt(s^2 - 4)) / 2
}

#' log B(s) (eq:Bs); NA when the Gaussian approximation's MGF diverges.
#' @noRd
sb_logB <- function(s, a, d) {
  g <- 1 + a * (s - 1)
  if (any(g <= 0)) return(NA_real_)
  -0.5 * sum(log(g)) + 0.5 * (s - 1) * sum(d^2 / g)
}

#' Both reciprocal components and their mixture at one node.
#' @return c(logB_minus, logB_plus, logBF); all NA if the integrity check fails.
#' @noRd
sb_logbf_node <- function(a, d, gamma) {
  if (!all(a > -1 / (gamma - 1))) return(c(NA_real_, NA_real_, NA_real_))
  lm <- sb_logB(1 / gamma, a, d); lp <- sb_logB(gamma, a, d)
  c(lm, lp, logsumexp(c(log(gamma / (gamma + 1)) + lm, log(1 / (gamma + 1)) + lp)))
}
