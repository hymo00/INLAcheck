## extension.R -- lift-matrix builder for the scale refit.
##
## .sb_lift_matrices(R, V, constr) decomposes R into the within-block
## part G and the complement R - G:
##   Q(tau, s) = tau [ (R - G) + s^{-1} G ]
## Used by sb_refit() (Phase 2).

#' Lift-matrix decomposition of a structure matrix.
#' @param R the structure matrix (prior precision / tau).
#' @param V block indices.
#' @param constr optional constraint matrix.
#' @return list(C1 = R - G, C2 = G).
#' @noRd
.sb_lift_matrices <- function(R, V, constr = NULL) {
  T <- sb_pivot_map(R[V, V, drop = FALSE], V, constr, "conditional")$T
  RcV <- R[, V, drop = FALSE]
  Gt <- Matrix::forceSymmetric(methods::as(RcV %*% crossprod(T) %*% Matrix::t(RcV), "CsparseMatrix"))
  list(C1 = Matrix::drop0(R - Gt, tol = 1e-12), C2 = Matrix::drop0(Gt, tol = 1e-12))
}
