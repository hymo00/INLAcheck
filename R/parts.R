## parts.R -- the fit object every other function consumes.
##
## An `sb_parts` object holds, for each hyperparameter integration node k:
##   Qprior[[k]]  prior precision Q(theta_k)                 (may be intrinsic)
##   Qpost[[k]]   precision of the Gaussian approximation Q(theta_k) + D_k
##   mu[[k]]      mean of that Gaussian approximation
##   mu0[[k]]     prior mean (default 0)
##   w[k]         integration weight omega_k (normalised)
## plus an optional constraint matrix `constr` (constr %*% (x - mu0) = 0).
## This is the seam between INLA and the method: sb_from_inla() builds one,
## and nothing downstream knows about INLA.

#' Assemble the fit object used by every other function
#'
#' @param Qprior list of K sparse prior precisions \eqn{Q(\theta_k)}.
#' @param Qpost list of K sparse posterior precisions \eqn{Q(\theta_k) + D_k}
#'   of the Gaussian approximation (must be positive definite).
#' @param mu list of K posterior means (respecting the constraints, if any).
#' @param weights K integration weights \eqn{\omega_k} (normalised internally).
#' @param mu0 optional list of K prior means (default zero).
#' @param constr optional full-row-rank constraint matrix (nc x n) with
#'   `constr %*% (x - mu0) = 0`. Posterior covariances are kriging-corrected.
#' @param theta optional K x p matrix of design points (only used for the
#'   edge-mass check of the extension).
#' @param likelihood observation family. Only `"gaussian"` unlocks the
#'   fixed-hyperparameter spectral p-value.
#' @return an object of class `sb_parts`.
#' @export
sb_fit_parts <- function(Qprior, Qpost, mu, weights, mu0 = NULL, constr = NULL,
                         theta = NULL, likelihood = "unknown") {
  K <- length(Qprior)
  stopifnot(length(Qpost) == K, length(mu) == K, length(weights) == K,
            all(weights >= 0), sum(weights) > 0)
  n <- nrow(Qprior[[1]])
  if (is.null(mu0)) mu0 <- rep(list(numeric(n)), K)
  as_sym <- function(Q) Matrix::forceSymmetric(methods::as(Q, "CsparseMatrix"))
  Qprior <- lapply(Qprior, as_sym)
  Qpost  <- lapply(Qpost, as_sym)
  ## One sparse Cholesky per node, shared by every block.
  factors <- lapply(Qpost, function(P) Matrix::Cholesky(P, LDL = FALSE, super = NA))

  ## Data curvature D_k = Qpost - Qprior per node (sparse; nonzero where obs load).
  D <- lapply(seq_len(K), function(k) {
    raw <- Qpost[[k]] - Qprior[[k]]
    thr <- if (length(raw@x)) 1e-12 * max(abs(raw@x)) else 0
    Matrix::forceSymmetric(Matrix::drop0(raw, tol = thr))
  })

  kriging <- NULL
  if (!is.null(constr)) {
    constr <- as.matrix(constr)
    if (ncol(constr) != n) stop("constr must have n = ", n, " columns", call. = FALSE)
    if (qr(t(constr))$rank < nrow(constr))
      stop("constr must have full row rank", call. = FALSE)
    for (k in seq_len(K)) {
      err <- max(abs(constr %*% (mu[[k]] - mu0[[k]])))
      if (err > 1e-6 * max(1, abs(constr), abs(mu[[k]]), abs(mu0[[k]])))
        stop("node ", k, ": the posterior mean violates the constraints; supply a ",
             "feasible mu0 and a constrained posterior mean", call. = FALSE)
    }
    ## Sigma_c = Sigma - Sigma A' (A Sigma A')^{-1} A Sigma ; store the pieces.
    kriging <- lapply(factors, function(f) {
      SAt <- as.matrix(Matrix::solve(f, t(constr)))
      list(SAt = SAt, ASAt_inv = solve(constr %*% SAt))
    })
  }
  structure(list(Qprior = Qprior, Qpost = Qpost, factors = factors, D = D,
                 mu = lapply(mu, as.numeric), mu0 = lapply(mu0, as.numeric),
                 w = weights / sum(weights), K = K, n = n,
                 constr = constr, kriging = kriging, theta = theta,
                 likelihood = tolower(likelihood)),
            class = "sb_parts")
}

#' Sigma_c %*% B at node k: posterior covariance times a matrix, using the
#' stored Cholesky factor and the kriging correction when constraints exist.
#' This is the only place the posterior covariance is touched.
#' @noRd
sb_sigma_times <- function(parts, k, B) {
  out <- as.matrix(Matrix::solve(parts$factors[[k]], B))
  if (!is.null(parts$kriging)) {
    kr <- parts$kriging[[k]]
    out <- out - kr$SAt %*% (kr$ASAt_inv %*% crossprod(kr$SAt, as.matrix(B)))
  }
  out
}

## ---- selected inverse via INLA::inla.qinv ------------------------------------

#' Augmented sparsity pattern: P with stored zeros for every pair inside each F(V).
#' @param P a symmetric sparse precision matrix.
#' @param Fsets list of integer vectors (one F(V) per block).
#' @return a dsTMatrix with the augmented pattern. Stored zeros survive.
#' @noRd
sb_augmented_pattern <- function(P, Fsets, MF = NULL) {
  n <- nrow(P); N <- length(Fsets)
  if (is.null(MF))
    MF <- Matrix::sparseMatrix(
      i = unlist(Fsets), j = rep(seq_len(N), lengths(Fsets)),
      x = 1, dims = c(n, N))
  S <- MF %*% Matrix::t(MF)
  S <- methods::as(S, "TsparseMatrix")
  ut <- S@i <= S@j
  si <- S@i[ut]; sj <- S@j[ut]

  Pt <- methods::as(methods::as(P, "symmetricMatrix"), "TsparseMatrix")
  pi_ <- Pt@i; pj <- Pt@j; px <- Pt@x
  if (Pt@uplo == "L") { tmp <- pi_; pi_ <- pj; pj <- tmp }

  all_i <- c(pi_, si); all_j <- c(pj, sj); all_x <- c(px, rep(0, length(si)))
  key <- all_i + all_j * as.double(n)
  dup <- duplicated(key)
  all_i <- all_i[!dup]; all_j <- all_j[!dup]; all_x <- all_x[!dup]
  # for duplicates that were kept from P side, they already have the right value;
  # for duplicates from S side, they are removed — P's value is kept.
  # But we must ensure P's entries come FIRST so they survive dedup.
  # They do: c(px, ...) puts P entries first, and duplicated() keeps the first.

  stopifnot(sum(!dup) >= sum(ut))
  new("dsTMatrix", i = as.integer(all_i), j = as.integer(all_j),
      x = all_x, Dim = c(n, n), uplo = "U")
}

#' Selected inverse: Sigma on the augmented pattern of P, via INLA::inla.qinv.
#' @param P posterior precision at one node (symmetric sparse).
#' @param Fsets list of integer vectors (one F(V) per block).
#' @return a CsparseMatrix (symmetric), or NULL if INLA is not available.
#' @noRd
sb_selinv <- function(P, Fsets, MF = NULL) {
  if (!requireNamespace("INLA", quietly = TRUE)) return(NULL)
  P_aug <- sb_augmented_pattern(P, Fsets, MF = MF)
  methods::as(INLA::inla.qinv(P_aug), "CsparseMatrix")
}

## ---- helpers (no statistical content) ----------------------------------------

`%||%` <- function(a, b) if (is.null(a)) b else a

#' log(sum(exp(x))) without overflow; non-finite entries are dropped.
#' @noRd
logsumexp <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(-Inf)
  mx <- max(x)
  mx + log(sum(exp(x - mx)))
}

#' Symmetric inverse square root of a small SPD matrix.
#' Fails if the matrix is (numerically) singular: the block is not admissible.
#' @noRd
sym_isqrt <- function(A, tol = 1e-10) {
  A <- (A + t(A)) / 2
  ev <- eigen(A, symmetric = TRUE)
  d <- ev$values
  if (min(d) <= tol * max(d))
    stop("restricted prior precision is singular (min/max eigenvalue ",
         format(min(d) / max(d), digits = 3), "): the block is not admissible ",
         "For an intrinsic model use pivot = 'conditional'.",
         call. = FALSE)
  ev$vectors %*% (t(ev$vectors) / sqrt(d))
}

#' Symmetric square root of a small PSD matrix.
#' @noRd
sym_sqrt <- function(A) {
  A <- (A + t(A)) / 2
  ev <- eigen(A, symmetric = TRUE)
  ev$vectors %*% (sqrt(pmax(ev$values, 0)) * t(ev$vectors))
}

#' Moore-Penrose inverse of a small symmetric PSD matrix.
#' @noRd
sym_ginv <- function(S) {
  e <- eigen((S + t(S)) / 2, symmetric = TRUE)
  keep <- e$values > 1e-12 * max(e$values)
  e$vectors[, keep, drop = FALSE] %*% (t(e$vectors[, keep, drop = FALSE]) / e$values[keep])
}

#' Evaluate `expr` with a fixed seed, then restore the caller's RNG state.
#' Used so that Monte Carlo p-values are reproducible without touching the
#' user's random stream.
#' @noRd
with_seed <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv())
  on.exit(if (had) assign(".Random.seed", old, envir = globalenv())
          else rm(".Random.seed", envir = globalenv()))
  set.seed(seed)
  expr
}
