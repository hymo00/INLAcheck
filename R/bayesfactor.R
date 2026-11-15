## bayesfactor.R -- v17 Step 7: refit-free Bayes factor against the
## reciprocal scale mixture (eq:recip)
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
