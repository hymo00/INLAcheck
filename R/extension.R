## extension.R -- the conditional-scale lift and the reciprocal-mixture
## handoff, as post-processing of the null fit.
##
## Lift. Scaling a block's conditional innovation by s gives a Gaussian prior
## with precision
##   Q(s) = Q + (1/s - 1) F F',   F = Q_{.V} T'   (rank d; prior covariance
## changes only on V x V). For several NON-ADJACENT blocks the lifts add.
## The extension always uses the conditional map T: with no constraints it is
## the marginal one; with constraints it is the only one that leaves the
## exterior law unchanged.
##
## Tilt. With W = Sigma F, C = F'W, b = F'(mu - mu0), and
## Lambda = diag(1/s_l - 1):
##   Xi      = (I + Lambda C)^{-1} Lambda
##   mu_s    = mu - W Xi b,          Sigma_s = Sigma - W Xi W'
##   log B(s) = -sum (d_l/2) log s_l - 1/2 log det(I + C^{1/2} Lambda C^{1/2})
##              - 1/2 b' Xi b
## Integration: w_{k,c} proportional to omega_k f(c) B_k(c) over nodes k and
## scale configurations c (one atom per block).

## ---- building blocks -------------------------------------------------------

#' Stack the pivots of several blocks at node k (one solve for all of them).
#' @noRd
sb_stack <- function(parts, blocks, k) {
  Q <- parts$Qprior[[k]]
  cols <- sort(unique(unlist(blocks)))
  SQ <- sb_sigma_times(parts, k, Q[, cols, drop = FALSE])
  cores <- lapply(blocks, function(V)
    sb_block_core(parts, V, k, "conditional", SQ = SQ[, match(V, cols), drop = FALSE],
                  need_W = TRUE))
  ms <- vapply(cores, `[[`, 1L, "m")
  F <- do.call(cbind, lapply(cores, `[[`, "F"))
  W <- do.call(cbind, lapply(cores, `[[`, "W"))
  C <- crossprod(F, W)
  list(F = F, W = W, C = (C + t(C)) / 2, b = unlist(lapply(cores, `[[`, "b")), ms = ms)
}

#' Joint conjugate tilt for a vector of block scales s at one node.
#' @return list(ok, logB, Xi); ok = FALSE if Sigma_s is not positive definite.
#' @noRd
sb_tilt <- function(st, s) {
  M <- length(st$b)
  lam <- rep(1 / s - 1, st$ms)
  Ch <- sym_sqrt(st$C)
  ev <- eigen(diag(M) + Ch %*% (lam * Ch), symmetric = TRUE, only.values = TRUE)$values
  if (any(ev <= 1e-12)) return(list(ok = FALSE, logB = NA_real_, Xi = NULL))
  Xi <- solve(diag(M) + lam * st$C, diag(lam, M))
  list(ok = TRUE, Xi = Xi,
       logB = -sum(st$ms / 2 * log(s)) - 0.5 * sum(log(ev)) -
         0.5 * as.numeric(crossprod(st$b, Xi %*% st$b)))
}

## ---- the scale mixture over the null fit ------------------------------------

#' Posterior of a finite scale mixture by conjugate tilting of the null fit.
#' Atoms `atoms` with prior masses `f` are placed independently on each of the
#' (already merged) blocks; all J^L configurations are enumerated.
#' @return list(available, weights (K x nc), config, scale_posterior (L x J),
#'   logB (hyperparameter-integrated log B per configuration), marginals,
#'   edge_mass), or list(available = FALSE, message).
#' @noRd
sb_mixture <- function(parts, blocks, atoms, f, gamma, report_idx = NULL) {
  K <- parts$K; L <- length(blocks); J <- length(atoms)
  cfg <- as.matrix(expand.grid(rep(list(seq_len(J)), L)))
  logf <- rowSums(matrix(log(f[cfg]), nrow(cfg)))
  nc <- nrow(cfg); nr <- length(report_idx)
  logw <- matrix(-Inf, K, nc)
  mu_r <- var_r <- array(NA_real_, c(K, nc, max(nr, 1)))
  null_mu <- null_var <- matrix(NA_real_, K, max(nr, 1))
  for (k in seq_len(K)) {
    st <- sb_stack(parts, blocks, k)
    if (nr) {
      E_i <- Matrix::sparseMatrix(i = report_idx, j = seq_len(nr), x = 1, dims = c(parts$n, nr))
      null_var[k, ] <- sb_sigma_times(parts, k, E_i)[cbind(report_idx, seq_len(nr))]
      null_mu[k, ] <- parts$mu[[k]][report_idx]
      Wr <- st$W[report_idx, , drop = FALSE]
    }
    for (ci in seq_len(nc)) {
      s <- atoms[cfg[ci, ]]
      tl <- sb_tilt(st, s)
      if (!tl$ok)
        return(list(available = FALSE, blocks = blocks,
                    message = "extension unavailable: a tilted posterior is not positive definite (integrity check)"))
      logw[k, ci] <- log(parts$w[k]) + logf[ci] + tl$logB
      Xb <- as.numeric(tl$Xi %*% st$b)
      if (nr) {
        mu_r[k, ci, ] <- null_mu[k, ] - as.numeric(Wr %*% Xb)
        var_r[k, ci, ] <- null_var[k, ] - rowSums((Wr %*% tl$Xi) * Wr)
      }
    }
  }
  wt <- exp(logw - logsumexp(logw))
  wc <- colSums(wt)
  scale_post <- t(vapply(seq_len(L), function(l)
    vapply(seq_len(J), function(r) sum(wc[cfg[, l] == r]), 1), numeric(J)))
  colnames(scale_post) <- paste0("s=", signif(atoms, 4))
  out <- list(available = TRUE, blocks = blocks, atoms = atoms, prior = f, config = cfg,
              weights = wt, scale_posterior = scale_post,
              logB = apply(logw, 2, logsumexp) - logf,
              edge_mass = sb_edge_mass(parts, rowSums(wt)))
  if (nr) {
    m_ext <- apply(c(wt) * mu_r, 3, sum)
    v_ext <- apply(c(wt) * (var_r + mu_r^2), 3, sum) - m_ext^2
    m0 <- colSums(parts$w * null_mu)
    v0 <- colSums(parts$w * (null_var + null_mu^2)) - m0^2
    out$marginals <- data.frame(idx = report_idx, mean_null = m0, sd_null = sqrt(v0),
                                mean_ext = m_ext, sd_ext = sqrt(pmax(v_ext, 0)))
  }
  out
}

#' Weight on the outermost design points before and after reweighting: the
#' design was placed for the null posterior.
#' @noRd
sb_edge_mass <- function(parts, hyper_post) {
  if (is.null(parts$theta) || parts$K < 2) return(NULL)
  th <- as.matrix(parts$theta); ctr <- th[which.max(parts$w), ]
  dev <- sweep(th, 2, ctr)
  dd <- sqrt(rowSums((dev %*% sym_ginv(stats::cov.wt(th, wt = parts$w)$cov)) * dev))
  edge <- dd >= max(dd) * (1 - 1e-6)
  c(null = sum(parts$w[edge]), ext = sum(hyper_post[edge]))
}

## ---- Step 13: the handoff ---------------------------------------------------

#' Reciprocal-mixture extension of candidate blocks
#'
#' Post-processing of the null fit: no refit. Each block gets one shared scale
#' with prior \eqn{F_{ext} = (1-\pi_1)\delta_1 + \pi_1\{w_-\delta_{1/\gamma} +
#' w_+\delta_\gamma\}}. Adjacent or overlapping blocks are merged
#' first and receive one shared scale.
#'
#' @param parts an `sb_parts` object.
#' @param blocks list of candidate blocks.
#' @param kappa_design predeclared severity of the reciprocal alternative
#'   (default 3, gamma = phi^2).
#' @param pi1 predeclared prior probability of the non-Gaussian component.
#' @param report_idx latent indices whose extended marginals are
#'   returned next to the null ones.
#' @param max_blocks maximum number of (merged) blocks; 3^L configurations are
#'   enumerated.
#' @return an object of class `sb_extension` with `P_H1`, the scale
#'   weights `alpha`, `scale_posterior`, `logB` (refit-free log B per scale
#'   configuration), `refit_config` (the largest-weight configuration, where
#'   the verification refit of [sb_delta_s()] is run), `edge_mass`, and
#'   optionally `marginals`.
#' @export
sb_extend <- function(parts, blocks, kappa_design = 3, pi1 = 0.5,
                      report_idx = NULL, max_blocks = 8L) {
  stopifnot(inherits(parts, "sb_parts"), pi1 > 0, pi1 < 1)
  gamma <- sb_gamma(kappa_design)
  if (!is.list(blocks)) blocks <- list(blocks)
  blocks <- sb_merge_adjacent(blocks, parts$Qprior[[which.max(parts$w)]])
  if (length(blocks) > max_blocks) stop("too many blocks to enumerate (", length(blocks), ")",
                                        call. = FALSE)
  atoms <- c(1 / gamma, 1, gamma)
  f <- c(pi1 * gamma / (gamma + 1), 1 - pi1, pi1 / (gamma + 1))
  out <- sb_mixture(parts, blocks, atoms, f, gamma, report_idx)
  if (!out$available) return(structure(out, class = "sb_extension"))
  sp <- out$scale_posterior
  P_H1 <- 1 - sp[, 2]
  out$gamma <- gamma; out$pi1 <- pi1; out$P_H1 <- P_H1
  out$alpha <- cbind(alpha_minus = sp[, 1] / pmax(P_H1, 1e-300),
                     alpha_plus = sp[, 3] / pmax(P_H1, 1e-300))
  out$refit_config <- which.max(colSums(out$weights))
  structure(out, class = "sb_extension")
}

#' Run the extension on each flagged cluster
#'
#' For each cluster in a `strain_test` result, takes the union of its flagged
#' blocks and calls [sb_extend()] on the list of unions. Adjacent unions are
#' merged by `sb_extend`.
#'
#' @param obj a `strain_test` object.
#' @param parts an `sb_parts` object.
#' @param ... passed to [sb_extend()].
#' @return a list of `sb_extension` objects, one per cluster.
#' @export
sb_extend_clusters <- function(obj, parts, ...) {
  cl_tab <- .build_cluster_table(obj$table, obj$blocks)
  if (!nrow(cl_tab)) return(list())
  lapply(seq_len(nrow(cl_tab)), function(r) {
    cid <- cl_tab$cluster[r]
    idx <- which(obj$table$cluster == cid)
    region <- sort(unique(unlist(obj$blocks[idx])))
    sb_extend(parts, list(region), ...)
  })
}

#' @exportS3Method base::print
print.sb_extension <- function(x, ...) {
  if (!x$available) { cat(x$message, "\n"); return(invisible(x)) }
  cat(sprintf("Reciprocal-mixture extension: %d block(s), gamma = %.3f, pi1 = %.2f\n",
              length(x$blocks), x$gamma, x$pi1))
  cat("model extension on data-chosen regions; not a test\n")
  sp <- cbind(block = seq_along(x$blocks), size = lengths(x$blocks),
              round(x$scale_posterior, 4), P_H1 = round(x$P_H1, 4), round(x$alpha, 4))
  rownames(sp) <- NULL; print(sp)
  s_ref <- x$atoms[x$config[x$refit_config, ]]
  cat(sprintf("  verification refit at s = (%s): log B_tilt = %.4f\n",
              paste(signif(s_ref, 4), collapse = ", "), x$logB[x$refit_config]))
  if (!is.null(x$edge_mass))
    cat(sprintf("  design check: edge mass %.3f -> %.3f\n", x$edge_mass[1], x$edge_mass[2]))
  invisible(x)
}

## ---- verification refit helpers ---------------------------------------------

#' generic3 matrices for a verification refit in R-INLA
#'
#' For a component with fixed structure, \eqn{Q(\tau) = \tau R}, the lifted
#' precision is \eqn{\tau\{(R - \tilde G) + s^{-1}\tilde G\}}, the `generic3`
#' form with `Cmatrix = list(C1, C2)`. Note that `generic3` gives the two
#' precisions independent priors, so the induced prior on s is not the one
#' used by [sb_extend()]; use `rgeneric`/`cgeneric` for an exact match.
#' @param R structure matrix.
#' @param V the block.
#' @param constr optional constraint matrix (uses the conditional lift).
#' @return `list(C1, C2)`.
#' @export
sb_generic3 <- function(R, V, constr = NULL) {
  T <- sb_pivot_map(R[V, V, drop = FALSE], V, constr, "conditional")$T
  RcV <- R[, V, drop = FALSE]
  Gt <- Matrix::forceSymmetric(methods::as(RcV %*% crossprod(T) %*% Matrix::t(RcV), "CsparseMatrix"))
  list(C1 = Matrix::drop0(R - Gt, tol = 1e-12), C2 = Matrix::drop0(Gt, tol = 1e-12))
}

#' Verification discrepancy Delta_s = log B_refit(s) - log B_tilt(s)
#'
#' @param logml_s,logml_0 log marginal likelihoods of the refit at scale s
#'   (its normalising constant must include \eqn{-(d/2)\log s}) and of the null fit.
#' @param logB_tilt refit-free log B(s) at the same configuration,
#'   `ex$logB[ex$refit_config]` for an [sb_extend()] result `ex`.
#' @param tol predeclared tolerance.
#' @export
sb_delta_s <- function(logml_s, logml_0, logB_tilt, tol = 0.1) {
  D <- (logml_s - logml_0) - logB_tilt
  list(Delta = D, within_tol = abs(D) <= tol)
}
