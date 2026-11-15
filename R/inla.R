## inla.R -- the only INLA-dependent file: a fitted INLA object -> sb_parts.
##
## Reads fit$misc$configs (needs control.compute = list(config = TRUE)). Per
## configuration k it uses Q (posterior precision of the Gaussian
## approximation), Qprior (prior precision), mean and log.posterior.
##
## UNTESTED AGAINST A LIVE INLA INSTALLATION. Each step therefore verifies
## what it reads instead of assuming a storage layout:
##   * precisions stored as one triangle are mirrored (never silently halved);
##   * the constraint matrix layout is chosen only if the fit itself confirms
##     it (A mu = 0, or Q A' = 0 for identifying constraints), otherwise stop;
##   * the Gaussian-approximation mean is used, not the skewness-corrected one,
##     because every identity pairs that mean with the precision Q.
## Run sb_check_parts() on the result of every new kind of fit.

#' Build an sb_parts object from a fitted INLA model
#'
#' @param fit an `INLA::inla()` fit with `control.compute = list(config = TRUE)`.
#' @param weights optional integration weights, one per configuration. Default:
#'   proportional to `exp(log.posterior)`. If the integration design has
#'   unequal design weights (e.g. CCD), supply them here.
#' @param mean `"mean"` (Gaussian approximation; default) or `"improved.mean"`.
#' @return an `sb_parts` object with `contents` (component index ranges).
#' @export
sb_from_inla <- function(fit, weights = NULL, mean = c("mean", "improved.mean")) {
  mean <- match.arg(mean)
  cfg <- fit$misc$configs
  if (is.null(cfg)) stop("no configs stored; refit with control.compute = list(config = TRUE)",
                         call. = FALSE)
  conf <- cfg$config; K <- length(conf)
  if (is.null(conf[[1]]$Qprior))
    stop("this INLA version does not store $Qprior in configs; supply the prior ",
         "precisions yourself through sb_fit_parts()", call. = FALSE)
  Qpost  <- lapply(conf, function(cf) sb_inla_sym(cf$Q))
  Qprior <- lapply(conf, function(cf) sb_inla_sym(cf$Qprior))
  mu     <- lapply(conf, function(cf) as.numeric(cf[[mean]] %||% cf$mean))
  n <- nrow(Qprior[[1]])
  if (any(lengths(mu) != n)) stop("posterior means and precisions have different lengths", call. = FALSE)

  if (is.null(weights)) {
    lw <- vapply(conf, function(cf) cf$log.posterior, 1)
    weights <- exp(lw - max(lw))
  } else if (length(weights) != K) stop("need one weight per configuration (", K, ")", call. = FALSE)

  cs <- sb_inla_constr(cfg$constr, n, mu, Qprior, Qpost)
  theta <- tryCatch(do.call(rbind, lapply(conf, function(cf) as.numeric(cf$theta))),
                    error = function(e) NULL)
  fam <- tryCatch(unique(tolower(fit$.args$family)), error = function(e) "unknown")
  parts <- sb_fit_parts(Qprior, Qpost, cs$mu, weights, constr = cs$A, theta = theta,
                        likelihood = if (length(fam) == 1) fam else "mixed")
  parts$contents <- sb_align_contents(cfg$contents, n)
  parts$inla_notes <- cs$notes
  parts
}

#' Full symmetric sparse matrix from INLA storage (whole matrix or one triangle).
#' @noRd
sb_inla_sym <- function(Q) {
  if (!inherits(Q, "Matrix")) Q <- methods::as(as.matrix(Q), "CsparseMatrix")
  Q <- methods::as(methods::as(Q, "CsparseMatrix"), "TsparseMatrix")  # sums duplicates
  if (Matrix::isSymmetric(Q)) return(Matrix::forceSymmetric(methods::as(Q, "CsparseMatrix")))
  i <- Q@i; j <- Q@j; x <- Q@x
  if (!(all(i >= j) || all(i <= j)))
    stop("precision matrix is neither symmetric nor stored as a single triangle", call. = FALSE)
  off <- i != j
  S <- Matrix::sparseMatrix(i = c(i, j[off]) + 1L, j = c(j, i[off]) + 1L,
                            x = c(x, x[off]), dims = dim(Q))
  Matrix::forceSymmetric(S)
}

#' Constraint matrix from INLA's configs, with its layout verified.
#' Candidate layouts: column-major and row-major filling of the stored vector.
#' A layout is accepted if the fit confirms it: the posterior mean satisfies
#' it, or (identifying constraints) Q A' = 0 at every node. If only the latter
#' holds, the means are kriging-corrected onto the constraint.
#' @noRd
sb_inla_constr <- function(cc, n, mu, Qprior, Qpost) {
  if (is.null(cc) || is.null(cc$A) || !isTRUE(cc$nc > 0)) return(list(A = NULL, mu = mu, notes = NULL))
  nc <- cc$nc; Av <- as.numeric(cc$A)
  if (length(Av) != nc * n)
    stop("the constraint matrix does not match the index space of configs$Q (", length(Av),
         " entries for ", nc, " x ", n, "); supply constr through sb_fit_parts()", call. = FALSE)
  if (!is.null(cc$e) && any(abs(cc$e) > 1e-12))
    stop("nonzero constraint right-hand side: supply a feasible prior mean through ",
         "sb_fit_parts(mu0 = ...)", call. = FALSE)
  cand <- list(column = matrix(Av, nc, n), row = matrix(Av, nc, n, byrow = TRUE))
  tol <- function(A, v) 1e-6 * max(1, abs(A)) * max(1, abs(v))
  feasible <- vapply(cand, function(A) all(vapply(mu, function(m) max(abs(A %*% m)) <= tol(A, m), TRUE)), TRUE)
  ident <- vapply(cand, function(A) all(vapply(Qprior, function(Q) {
    R <- as.matrix(Q %*% t(A)); max(abs(R)) <= 1e-8 * max(1, abs(Q@x)) * max(1, abs(A)) }, TRUE)), TRUE)
  if (any(feasible)) {
    return(list(A = cand[[which(feasible)[1]]], mu = mu,
                notes = sprintf("constraint layout '%s' verified by the posterior mean", names(cand)[which(feasible)[1]])))
  }
  if (any(ident)) {
    A <- cand[[which(ident)[1]]]
    mu <- Map(function(m, P) {                     # E[x | A x = 0] under N(m, P^{-1})
      SAt <- as.matrix(Matrix::solve(P, t(A)))
      as.numeric(m - SAt %*% solve(A %*% SAt, A %*% m))
    }, mu, Qpost)
    return(list(A = A, mu = mu,
                notes = sprintf("constraint layout '%s' verified by Q A' = 0; means kriging-corrected",
                                names(cand)[which(ident)[1]])))
  }
  stop("could not verify the layout of the constraint matrix stored by INLA; ",
       "supply constr through sb_fit_parts()", call. = FALSE)
}

#' Map INLA's `contents` onto the index space of configs$Q (predictor removed
#' when it is not part of the stored precision).
#' @noRd
sb_align_contents <- function(ct, n) {
  if (is.null(ct) || is.null(ct$tag)) return(NULL)
  ct <- list(tag = ct$tag, start = ct$start, length = ct$length)
  if (max(ct$start + ct$length - 1L) == n) return(ct)            # predictor included
  keep <- !(ct$tag %in% c("Predictor", "APredictor"))
  out <- list(tag = ct$tag[keep], start = ct$start[keep], length = ct$length[keep])
  if (length(out$tag) && sum(out$length) == n) {
    out$start <- out$start - (min(out$start) - 1L)
    return(out)
  }
  warning("could not align INLA contents with the latent index space; component ",
          "information dropped", call. = FALSE)
  NULL
}
