## score.R -- v17 Steps 2-3: the radial score and its posterior summaries.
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
