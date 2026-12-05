## lift.R -- inla.check.lift(): lift-matrix decomposition for a flagged cluster.
##
## Q(tau, s) = tau [ (R - G) + s^{-1} G ]
## G is the conditional pivot's contribution; at s = 1, Q = tau R (no change).

.sb_extract_R <- function(fit, tag, parts) {
  ct <- parts$contents; j <- which(ct$tag == tag)
  if (length(j) != 1L) stop("component '", tag, "' not found", call. = FALSE)
  idx <- seq.int(ct$start[j], length.out = ct$length[j])
  cfg <- fit$misc$configs$config
  if (length(cfg) < 2L) stop("need >= 2 configurations", call. = FALSE)

  ti <- match(paste0("Precision for ", tag), rownames(fit$summary.hyperpar))
  if (is.na(ti))
    stop("'Precision for ", tag, "' not found in summary.hyperpar; ",
         "only components with prior tau * R are supported", call. = FALSE)
  get_tau <- function(k) exp(cfg[[k]]$theta[ti])

  R1 <- sb_inla_sym(cfg[[1]]$Qprior)[idx, idx] / get_tau(1)
  R2 <- sb_inla_sym(cfg[[2]]$Qprior)[idx, idx] / get_tau(2)
  off1 <- R1; Matrix::diag(off1) <- 0; off1 <- Matrix::drop0(off1)
  off2 <- R2; Matrix::diag(off2) <- 0; off2 <- Matrix::drop0(off2)
  d <- Matrix::drop0(off1 - off2)
  if (length(d@x) && max(abs(d@x)) > 1e-8 * max(1, max(abs(off1@x))))
    stop("'", tag, "' is not scale-only", call. = FALSE)
  d1 <- Matrix::diag(R1); d2 <- Matrix::diag(R2)
  if (diff(range(d1 - d2)) < 1e-8 * max(abs(d1))) Matrix::diag(R1) <- (d1 + d2) / 2
  Matrix::forceSymmetric(R1)
}

.inla.check.lift_matrices <- function(R, V, constr = NULL) {
  T <- sb_pivot_map(R[V, V, drop = FALSE], V, constr, "conditional")$T
  RcV <- R[, V, drop = FALSE]
  Gt <- Matrix::forceSymmetric(methods::as(RcV %*% crossprod(T) %*% Matrix::t(RcV), "CsparseMatrix"))
  list(C1 = Matrix::drop0(R - Gt, tol = 1e-12), C2 = Matrix::drop0(Gt, tol = 1e-12))
}

#' Lift matrices for a scale refit
#'
#' Decomposes the component's structure matrix \eqn{R} into two parts so
#' that the prior precision under a local scale \eqn{s} on the flagged
#' cluster's nodes is
#' \deqn{Q(\tau, s) = \tau\bigl[(R - G) + s^{-1}\,G\bigr] = \tau(C_1 + s^{-1} C_2).}
#' At \eqn{s = 1} this gives back \eqn{\tau R} (the original model).
#' The user fits the extended model in INLA with `model = "generic3"` and
#' `Cmatrix = list(C1, C2)`.
#'
#' Only components whose prior has the scale-only form \eqn{\tau R} are
#' supported (the off-diagonal pattern of \eqn{R} must be the same at
#' every \eqn{\theta}). The fit must have at least 2 configurations
#' (not `int.strategy = "eb"`).
#'
#' @param fit An `inla` object with
#'   `control.compute = list(config = TRUE)`.
#' @param res A [inla.check()] result with at least one flagged cluster.
#' @param cluster Integer. A cluster id from `res$clusters`. Default:
#'   the cluster with the highest BF.
#'
#' @return A list with:
#' \describe{
#'   \item{`component`}{Character. Name of the latent component.}
#'   \item{`nodes`}{Integer. Latent-field indices of the cluster's nodes.}
#'   \item{`nodes_local`}{Integer. Indices within the component (1-based).}
#'   \item{`C1`}{Sparse matrix (\eqn{R - G}). The part at scale 1.}
#'   \item{`C2`}{Sparse matrix (\eqn{G}). The part at scale \eqn{s^{-1}}.}
#'   \item{`constr`}{Constraint matrix for the component, or `NULL`.}
#' }
#'
#' @seealso [inla.check()], demo script `demo/04-other-models.R` for a
#'   worked generic3 refit example.
#' @export
inla.check.lift <- function(fit, res, cluster = NULL) {
  stopifnot(inherits(fit, "inla"), inherits(res, "inla.check"))
  if (is.null(fit$misc$configs))
    stop("refit with control.compute = list(config = TRUE)", call. = FALSE)
  parts <- inla.check.parts(fit)
  cl <- res$clusters
  if (!nrow(cl)) stop("no flagged clusters", call. = FALSE)

  if (is.null(cluster)) cluster <- cl$cluster[which.max(cl$BF)]
  row <- which(cl$cluster == cluster)
  if (!length(row)) stop("cluster ", cluster, " not found", call. = FALSE)
  ctag <- cl$component[row]

  tab <- res$table
  blk_idx <- which(tab$cluster == cluster)
  V <- sort(unique(unlist(res$blocks[blk_idx])))

  ct <- parts$contents; j <- which(ct$tag == ctag)
  cs <- ct$start[j]
  V_local <- V - (cs - 1L)

  R <- .sb_extract_R(fit, ctag, parts)
  comp_idx <- seq.int(cs, length.out = ct$length[j])
  constr <- NULL
  if (!is.null(parts$constr)) {
    Ac <- parts$constr[, comp_idx, drop = FALSE]
    keep <- rowSums(Ac != 0) > 0
    if (any(keep)) constr <- Ac[keep, , drop = FALSE]
  }

  lm <- .inla.check.lift_matrices(R, V_local, constr)
  list(component = ctag, nodes = V, nodes_local = V_local,
       C1 = lm$C1, C2 = lm$C2, constr = constr)
}
