## extension.R -- v17 Steps 11-13: the conditional-scale lift, the
## region-level Gaussian scale check, and the reciprocal-mixture handoff, all
## as post-processing of the null fit.
##
## Lift (prop:lift, cor:conditional-lift). Scaling a block's conditional
## innovation by s gives a Gaussian prior with precision
##   Q(s) = Q + (1/s - 1) F F',   F = Q_{.V} T'   (rank d; prior covariance changes
## only on V x V). For several NON-ADJACENT blocks the lifts add.
## The extension always uses the conditional map T: with no constraints it is
## the marginal one; with constraints it is the only one that leaves the
## exterior law unchanged (v17 Step 11, "Important distinction").
##
## Tilt (prop:tilt). With W = Sigma F, C = F'W, b = F'(mu - mu0), and
## Lambda = diag(1/s_l - 1):
##   Xi      = (I + Lambda C)^{-1} Lambda
##   mu_s    = mu - W Xi b,          Sigma_s = Sigma - W Xi W'
##   log B(s) = -sum (d_l/2) log s_l - 1/2 log det(I + C^{1/2} Lambda C^{1/2})
##              - 1/2 b' Xi b
## Integration (eq:extmarg): w_{k,c} proportional to omega_k f(c) B_k(c) over
## nodes k and scale configurations c (one atom per block).

## ---- building blocks -------------------------------------------------------

#' Stack the pivots of several blocks at node k (one solve for all of them).
#' @noRd
sb_stack <- function(parts, blocks, k) {
  Q <- parts$Qprior[[k]]
  cols <- sort(unique(unlist(blocks)))
  SQ <- sb_sigma_times(parts, k, Q[, cols, drop = FALSE])
  cores <- lapply(blocks, function(V)
    sb_block_core(parts, V, k, "conditional", SQ = SQ[, match(V, cols), drop = FALSE]))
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
#' Sub-block statistics under one tilted configuration (prop:subblock).
#' The sub-block pivot is rebuilt under the tilted precision Q(s):
#'   `Q(s)[, U]`    = `Q[, U]` + F Lambda F_U'
#'   `Q(s)_UU`      = `Q_UU`  + F_U Lambda F_U'
#'   `Sigma Q(s)[,U]` = `Sigma Q[, U]` + W Lambda F_U'      (no new solve)
#'   Sigma_s E    = Sigma E - W Xi W' E
#' and its posterior mean uses Q(s)(mu_s - mu0) restricted to U.
#' @noRd
sb_ext_subblock <- function(parts, k, st, tl, lam, U, pre, qmu_s, bs, gamma, G) {
  FU <- st$F[U, , drop = FALSE]
  E <- pre$QU + st$F %*% (lam * t(FU))
  QUU <- pre$QUU + FU %*% (lam * t(FU))
  T <- sb_pivot_map(QUU, U, parts$constr, "conditional")$T
  bU <- as.numeric(T %*% (qmu_s[U] + FU %*% (lam * bs)))
  SE <- pre$SQU + st$W %*% (lam * t(FU))
  SsE <- SE - st$W %*% (tl$Xi %*% crossprod(st$W, E))
  CU <- T %*% crossprod(E, SsE) %*% t(T); CU <- (CU + t(CU)) / 2
  ev <- eigen(CU, symmetric = TRUE); a <- 1 - ev$values; d <- as.numeric(crossprod(ev$vectors, bU))
  c(M = sb_M_node(a, d), logBF = sb_logbf_node(a, d, gamma)[3],
    p = if (is.null(G)) NA_real_ else sb_pspec(sb_M_node(a, d), a, G = G))
}


## ---- the scale mixture over the null fit (shared by Steps 12 and 13) -------

#' Posterior of a finite scale mixture by conjugate tilting of the null fit.
#' Atoms `atoms` with prior masses `f` are placed independently on each of the
#' (already merged) blocks; all J^L configurations are enumerated.
#' @return list(available, weights (K x nc), config, scale_posterior (L x J),
#'   logB (hyperparameter-integrated log B per configuration), marginals,
#'   subblocks, edge_mass), or list(available = FALSE, message).
#' @noRd
sb_mixture <- function(parts, blocks, atoms, f, gamma, subblocks = NULL, report_idx = NULL,
                       R_spec = 2e4L, seed = 1L) {
  K <- parts$K; kmode <- which.max(parts$w); L <- length(blocks); J <- length(atoms)
  cfg <- as.matrix(expand.grid(rep(list(seq_len(J)), L)))
  logf <- rowSums(matrix(log(f[cfg]), nrow(cfg)))
  nc <- nrow(cfg)

  ns <- length(subblocks)
  owner <- vapply(subblocks, function(U) {
    hit <- which(vapply(blocks, function(V) all(U %in% V), TRUE))
    if (!length(hit)) stop("each sub-block must lie inside one block", call. = FALSE)
    hit[1]
  }, 1L)
  G <- if (ns && identical(parts$likelihood, "gaussian"))
    with_seed(seed, matrix(stats::rchisq(max(lengths(subblocks)) * R_spec, 1),
                           max(lengths(subblocks))))
  nr <- length(report_idx)

  logw <- matrix(-Inf, K, nc)
  mu_r <- var_r <- array(NA_real_, c(K, nc, max(nr, 1)))
  sub <- array(NA_real_, c(K, nc, max(ns, 1), 3))
  null_mu <- null_var <- matrix(NA_real_, K, max(nr, 1))

  for (k in seq_len(K)) {
    st <- sb_stack(parts, blocks, k)
    Q <- parts$Qprior[[k]]
    if (nr) {
      E_i <- Matrix::sparseMatrix(i = report_idx, j = seq_len(nr), x = 1, dims = c(parts$n, nr))
      null_var[k, ] <- sb_sigma_times(parts, k, E_i)[cbind(report_idx, seq_len(nr))]
      null_mu[k, ] <- parts$mu[[k]][report_idx]
      Wr <- st$W[report_idx, , drop = FALSE]
    }
    pre <- lapply(subblocks, function(U) list(
      QU = as.matrix(Q[, U, drop = FALSE]), QUU = as.matrix(Q[U, U, drop = FALSE]),
      SQU = sb_sigma_times(parts, k, Q[, U, drop = FALSE])))

    for (ci in seq_len(nc)) {
      s <- atoms[cfg[ci, ]]
      tl <- sb_tilt(st, s)
      if (!tl$ok)    # 1 + (s - 1) a_j <= 0 for some atom: v17 Step 13, algorithm step 2
        return(list(available = FALSE, blocks = blocks,
                    message = "extension unavailable: a tilted posterior is not positive definite (integrity check)"))
      logw[k, ci] <- log(parts$w[k]) + logf[ci] + tl$logB
      Xb <- as.numeric(tl$Xi %*% st$b)
      if (nr) {
        mu_r[k, ci, ] <- null_mu[k, ] - as.numeric(Wr %*% Xb)
        var_r[k, ci, ] <- null_var[k, ] - rowSums((Wr %*% tl$Xi) * Wr)
      }
      if (ns) {
        lam <- rep(1 / s - 1, st$ms)
        bs <- as.numeric(st$b - st$C %*% Xb)                       # F'(mu_s - mu0)
        qmu_s <- as.numeric(Q %*% (parts$mu[[k]] - as.numeric(st$W %*% Xb) - parts$mu0[[k]]))
        for (u in seq_len(ns))
          sub[k, ci, u, ] <- sb_ext_subblock(parts, k, st, tl, lam, subblocks[[u]], pre[[u]],
                                             qmu_s, bs, gamma, G)
      }
    }
  }

  wt <- exp(logw - logsumexp(logw))                     # K x nc weights w_{kr} (eq:extmarg)
  wc <- colSums(wt)
  scale_post <- t(vapply(seq_len(L), function(l)
    vapply(seq_len(J), function(r) sum(wc[cfg[, l] == r]), 1), numeric(J)))
  colnames(scale_post) <- paste0("s=", signif(atoms, 4))
  out <- list(available = TRUE, blocks = blocks, atoms = atoms, prior = f, config = cfg,
              weights = wt, scale_posterior = scale_post,
              logB = apply(logw, 2, logsumexp) - logf,       # log sum_k omega_k B_k(c)
              edge_mass = sb_edge_mass(parts, rowSums(wt)))
  if (nr) {
    m_ext <- apply(c(wt) * mu_r, 3, sum)
    v_ext <- apply(c(wt) * (var_r + mu_r^2), 3, sum) - m_ext^2
    m0 <- colSums(parts$w * null_mu)
    v0 <- colSums(parts$w * (null_var + null_mu^2)) - m0^2
    out$marginals <- data.frame(idx = report_idx, mean_null = m0, sd_null = sqrt(v0),
                                mean_ext = m_ext, sd_ext = sqrt(pmax(v_ext, 0)))
  }
  if (ns) {
    dims <- vapply(subblocks, function(U) sb_pivot_map(parts$Qprior[[kmode]][U, U, drop = FALSE],
                                                       U, parts$constr, "conditional")$d, 1L)
    M_ext <- apply(c(wt) * sub[, , , 1, drop = FALSE], 3, sum)
    out$subblocks <- data.frame(sub = seq_len(ns), block = owner, u = dims,
                                size = lengths(subblocks), M_ext = M_ext,
                                kappa_hat = sb_kappa(M_ext, dims),
                                p_cert = mapply(sb_pcert, M_ext, dims),
                                logBF_ext = apply(log(c(wt)) + sub[, , , 2, drop = FALSE], 3, logsumexp))
    if (!is.null(G)) out$subblocks$pbar_spec <- apply(c(wt) * sub[, , , 3, drop = FALSE], 3, sum)
  }
  out
}

#' Weight on the outermost design points before and after reweighting: the
#' design was placed for the null posterior (v17 Sec. ext-prior).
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

#' Reciprocal-mixture extension of candidate blocks (v17 Step 13)
#'
#' Post-processing of the null fit: no refit. Each block gets one shared scale
#' with prior \eqn{F_{ext} = (1-\pi_1)\delta_1 + \pi_1\{w_-\delta_{1/\gamma} +
#' w_+\delta_\gamma\}} (eq:Fext). Adjacent or overlapping blocks are merged
#' first and receive one shared scale.
#'
#' @param parts an `sb_parts` object.
#' @param blocks list of candidate blocks (those whose strain survived the
#'   Gaussian scale check).
#' @param kappa_design predeclared severity of the reciprocal alternative
#'   (default 3, gamma = phi^2).
#' @param pi1 predeclared prior probability of the non-Gaussian component.
#' @param subblocks optional list of predeclared sub-blocks, each inside one
#'   block, tested under the extended model (prop:subblock).
#' @param report_idx latent indices whose extended marginals (eq:extmarg) are
#'   returned next to the null ones.
#' @param max_blocks maximum number of (merged) blocks; 3^L configurations are
#'   enumerated.
#' @param R_spec Monte Carlo draws for sub-block `pbar_spec` (Gaussian likelihood).
#' @param seed seed for that Monte Carlo.
#' @return an object of class `sb_extension` with `P_H1` (eq:PH1), the scale
#'   weights `alpha`, `scale_posterior`, `logB` (refit-free log B per scale
#'   configuration), `refit_config` (the largest-weight configuration, where
#'   the verification refit of [sb_delta_s()] is run), `edge_mass`, and
#'   optionally `marginals` and `subblocks`.
#' @export
sb_extend <- function(parts, blocks, kappa_design = 3, pi1 = 0.5, subblocks = NULL,
                      report_idx = NULL, max_blocks = 8L, R_spec = 2e4L, seed = 1L) {
  stopifnot(inherits(parts, "sb_parts"), pi1 > 0, pi1 < 1)
  gamma <- sb_gamma(kappa_design)
  if (!is.list(blocks)) blocks <- list(blocks)
  blocks <- sb_merge_adjacent(blocks, parts$Qprior[[which.max(parts$w)]])
  if (length(blocks) > max_blocks) stop("too many blocks to enumerate (", length(blocks), ")",
                                        call. = FALSE)
  atoms <- c(1 / gamma, 1, gamma)
  f <- c(pi1 * gamma / (gamma + 1), 1 - pi1, pi1 / (gamma + 1))
  out <- sb_mixture(parts, blocks, atoms, f, gamma, subblocks, report_idx, R_spec, seed)
  if (!out$available) return(structure(out, class = "sb_extension"))
  sp <- out$scale_posterior
  P_H1 <- 1 - sp[, 2]
  out$gamma <- gamma; out$pi1 <- pi1; out$P_H1 <- P_H1
  out$alpha <- cbind(alpha_minus = sp[, 1] / pmax(P_H1, 1e-300),
                     alpha_plus = sp[, 3] / pmax(P_H1, 1e-300))
  out$refit_config <- which.max(colSums(out$weights))
  structure(out, class = "sb_extension")
}

#' @exportS3Method base::print
print.sb_extension <- function(x, ...) {
  if (!x$available) { cat(x$message, "\n"); return(invisible(x)) }
  cat(sprintf("Reciprocal-mixture extension: %d block(s), gamma = %.3f, pi1 = %.2f\n",
              length(x$blocks), x$gamma, x$pi1))
  sp <- cbind(block = seq_along(x$blocks), size = lengths(x$blocks),
              round(x$scale_posterior, 4), P_H1 = round(x$P_H1, 4), round(x$alpha, 4))
  rownames(sp) <- NULL; print(sp)
  s_ref <- x$atoms[x$config[x$refit_config, ]]
  cat(sprintf("  verification refit at s = (%s): log B_tilt = %.4f\n",
              paste(signif(s_ref, 4), collapse = ", "), x$logB[x$refit_config]))
  if (!is.null(x$edge_mass))
    cat(sprintf("  design check: edge mass %.3f -> %.3f\n", x$edge_mass[1], x$edge_mass[2]))
  if (!is.null(x$subblocks)) {
    cat("  sub-blocks under the extension:\n")
    print(format(x$subblocks, digits = 3), row.names = FALSE)
  }
  invisible(x)
}

## ---- Step 12: region-level Gaussian scale check ---------------------------

#' Region-level Gaussian scale check (v17 Step 12)
#'
#' Refitting a block's own scale erases the diagnostic (prop:degenerate), so the
#' extra Gaussian scale is attached to a predeclared region that strictly
#' contains the candidate blocks. The region scale is integrated over a proper
#' log-normal prior on a grid containing 1, by conjugate tilting, and the
#' candidate blocks are re-diagnosed as sub-blocks of the region
#' (prop:subblock). Strain that disappears is explained by a Gaussian region
#' scale. Exact given theta for a Gaussian likelihood; otherwise the tilt
#' freezes the likelihood curvature at the null mode, and a Gaussian refit
#' with the region scale is the reference.
#'
#' @param parts an `sb_parts` object.
#' @param region predeclared region (latent indices).
#' @param blocks candidate blocks, each strictly inside the region.
#' @param half_width grid half-width on the log scale.
#' @param J number of grid points (made odd so that s = 1 is included).
#' @param sd_log prior standard deviation of log s.
#' @param R_spec,seed as in [sb_extend()].
#' @return list with the posterior mean and sd of log s (`region_scale`), the
#'   re-diagnosed blocks, and `exact` (TRUE for a Gaussian likelihood).
#' @export
sb_scale_check <- function(parts, region, blocks, half_width = log(4), J = 9L,
                           sd_log = 0.5, R_spec = 2e4L, seed = 1L) {
  stopifnot(inherits(parts, "sb_parts"))
  if (!is.list(blocks)) blocks <- list(blocks)
  for (V in blocks) {
    if (!all(V %in% region)) stop("every candidate block must lie inside the region", call. = FALSE)
    if (!length(setdiff(region, V)))
      stop("a block equal to its region cannot be scale-checked (prop:degenerate); ",
           "use the extension's scale posterior and sub-block tests", call. = FALSE)
  }
  if (J %% 2 == 0) J <- J + 1L
  ls <- seq(-half_width, half_width, length.out = J)
  f <- stats::dnorm(ls, 0, sd_log)
  ex <- sb_mixture(parts, list(sort(region)), exp(ls), f / sum(f), sb_gamma(3),
                   subblocks = blocks, R_spec = R_spec, seed = seed)
  if (!ex$available) return(ex)
  p <- ex$scale_posterior[1, ]; m1 <- sum(p * ls)
  list(region_scale = c(post_mean_log_s = m1, post_sd_log_s = sqrt(sum(p * ls^2) - m1^2)),
       blocks = ex$subblocks, exact = identical(parts$likelihood, "gaussian"))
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

#' Verification discrepancy Delta_s = log B_refit(s) - log B_tilt(s) (eq:Delta)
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
