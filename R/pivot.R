## pivot.R -- from a block V to the posterior of its whitened pivot.
##
## Everything in the package is a function of the block's pivot X = T (Q(x - mu0))_V.
##   * marginal pivot:    T = Q_VV^{-1/2},          dim m = |V|
##   * conditional pivot: T = J^{-1/2} B',  J = B'Q_VV B,
##       B an orthonormal basis of ker(constr[, V]'),           dim d = |V| - rank
## Without constraints B = I and the two coincide. With constraints only the
## conditional pivot is independent of the exterior.
##
## Write F = Q_{.V} T' (n x d), so X = F'(x - mu0). Under the Gaussian
## approximation N(mu, Sigma) at node k:
##   b = F'(mu - mu0)        posterior mean of X
##   W = Sigma F             n x d: posterior Cov(x, X)   (d sparse solves)
##   C = F' W                posterior covariance of X
##   A = I - C = U diag(a) U',   d_vec = U' b
## (b, a, d_vec) drive every scalar; (W, F) drive the extension.

#' Resolve the pivot choice for a fit.
#' "auto" = conditional when constraints exist, marginal otherwise (identical then).
#' @noRd
sb_resolve_pivot <- function(parts, pivot = c("auto", "marginal", "conditional")) {
  pivot <- match.arg(pivot)
  if (pivot == "auto") pivot <- if (is.null(parts$constr)) "marginal" else "conditional"
  if (pivot == "marginal" && !is.null(parts$constr)) {
    ## The marginal pivot is N(0, I) only for identifying constraints (Q A' = 0).
    ## Additional constraints break it.
    for (k in seq_len(parts$K)) {
      R <- parts$Qprior[[k]] %*% t(parts$constr)
      if (max(abs(R)) > 1e-8 * max(1, abs(parts$Qprior[[k]]@x)) * max(1, abs(parts$constr)))
        stop("pivot = 'marginal' needs identifying constraints (Q %*% t(constr) = 0); ",
             "use pivot = 'conditional'", call. = FALSE)
    }
  }
  pivot
}

#' Whitening map T for block V (d x |V|), from the block's prior precision QVV.
#' Taking QVV (not Q) lets the extension re-whiten under a tilted precision.
#' @noRd
sb_pivot_map <- function(QVV, V, constr = NULL, pivot = "conditional") {
  QVV <- as.matrix(QVV); QVV <- (QVV + t(QVV)) / 2
  m <- length(V)
  if (pivot == "marginal" || is.null(constr)) {
    B <- diag(m)
  } else {
    qrD <- qr(t(as.matrix(constr[, V, drop = FALSE])), tol = 1e-10)
    if (qrD$rank == m)
      stop("block {", paste(V, collapse = ","), "} has no free direction under the ",
           "constraints (d = 0)", call. = FALSE)
    B <- qr.Q(qrD, complete = TRUE)[, seq.int(qrD$rank + 1L, m), drop = FALSE]
  }
  J <- base::crossprod(B, QVV %*% B)
  list(T = sym_isqrt(J) %*% t(B), d = ncol(B))
}

#' Posterior of the block pivot at one node
#'
#' @param parts an `sb_parts` object.
#' @param V integer latent indices of the block.
#' @param k integration node.
#' @param pivot `"marginal"` or `"conditional"` (already resolved).
#' @param SQ optional precomputed `Sigma_c %*% Q[, V]` (n x |V|), to share one
#'   multi-right-hand-side solve across blocks.
#' @param Psi optional precomputed `(Q Sigma_c Q)_{VV}` (m x m dense matrix).
#'   When supplied and `need_W` is FALSE, the SQ solve path is skipped entirely.
#' @param need_W if TRUE (default), force the SQ solve path so that W = Sigma F
#'   is returned. The extension needs W.
#' @return list with `b`, `C`, `a`, `U`, `d` (= U'b), `W` (NULL when skipped),
#'   `F`, `T`, `m` (pivot dimension) and `size` (= |V|).
#' @noRd
sb_block_core <- function(parts, V, k = 1L, pivot = "marginal",
                          SQ = NULL, Psi = NULL, need_W = TRUE, gk = NULL,
                          QVV = NULL) {
  Q <- parts$Qprior[[k]]
  if (is.null(QVV)) QVV <- Q[V, V, drop = FALSE]
  map <- sb_pivot_map(QVV, V, parts$constr, pivot)
  Tv <- map$T
  if (!is.null(gk)) {
    b <- as.numeric(Tv %*% gk[V])
  } else {
    QcV <- Q[, V, drop = FALSE]
    b <- as.numeric(Tv %*% as.numeric(Matrix::crossprod(QcV, parts$mu[[k]] - parts$mu0[[k]])))
  }
  if (!is.null(Psi) && !need_W) {
    C <- Tv %*% Psi %*% t(Tv); C <- (C + t(C)) / 2
    ev <- eigen(C, symmetric = TRUE)
    return(list(b = b, C = C, a = 1 - ev$values, U = ev$vectors,
                d = as.numeric(base::crossprod(ev$vectors, b)),
                W = NULL, F = NULL, T = Tv,
                m = map$d, size = length(V)))
  }
  if (!exists("QcV", inherits = FALSE)) QcV <- Q[, V, drop = FALSE]
  if (is.null(SQ)) SQ <- sb_sigma_times(parts, k, QcV)
  Psi_sq <- as.matrix(Matrix::crossprod(QcV, SQ))
  C <- Tv %*% ((Psi_sq + t(Psi_sq)) / 2) %*% t(Tv); C <- (C + t(C)) / 2
  ev <- eigen(C, symmetric = TRUE)
  list(b = b, C = C, a = 1 - ev$values, U = ev$vectors,
       d = as.numeric(base::crossprod(ev$vectors, b)),
       W = SQ %*% t(Tv), F = as.matrix(QcV %*% t(Tv)), T = Tv,
       m = map$d, size = length(V))
}
