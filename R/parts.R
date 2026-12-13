## parts.R -- the fit object every other function consumes.
##
## An `sb_parts` object holds, for each hyperparameter integration node k:
##   Qprior[[k]]  prior precision Q(theta_k)                 (may be intrinsic)
##   Qpost[[k]]   precision of the Gaussian approximation Q(theta_k) + D_k
##   mu[[k]]      mean of that Gaussian approximation
##   mu0[[k]]     prior mean (default 0)
##   w[k]         integration weight omega_k (normalised)
## plus an optional constraint matrix `constr` (constr %*% (x - mu0) = 0).
## This is the seam between INLA and the method: inla.check.parts() builds one,
## and nothing downstream knows about INLA.

#' Build an sb_parts by hand
#'
#' Assembles the fit object that [inla.check()] and other functions
#' consume, from user-supplied precisions and means. Use this when the
#' Gaussian approximation comes from something other than INLA.
#'
#' @param Qprior List of K sparse prior precisions \eqn{Q(\theta_k)}
#'   (symmetric, possibly singular for intrinsic models).
#' @param Qpost List of K sparse posterior precisions
#'   \eqn{Q(\theta_k) + D_k} (must be positive definite).
#' @param mu List of K numeric vectors: the posterior mean at each
#'   \eqn{\theta_k}. Must satisfy `constr %*% (mu - mu0) = 0` when
#'   constraints are given.
#' @param weights Numeric vector of length K. Integration weights
#'   \eqn{\omega_k} (normalised internally).
#' @param mu0 List of K numeric vectors, or `NULL` (default: zero).
#'   Prior mean at each \eqn{\theta_k}.
#' @param constr Matrix (\eqn{n_c \times n}) or `NULL`. Full-row-rank
#'   constraint matrix satisfying \eqn{A(x - \mu_0) = 0}. When present,
#'   posterior covariances are kriging-corrected.
#' @param theta Matrix (K x p) or `NULL`. Hyperparameter design points
#'   (used only by the extension's edge-mass check).
#' @param likelihood Character. Observation family, e.g. `"gaussian"`,
#'   `"poisson"`. Only `"gaussian"` enables the exact spectral p-value
#'   (`p_spec`); other values get `p_approx`.
#'
#' @return An object of class `sb_parts`. See [inla.check.parts()] for the
#'   full list of elements.
#' @seealso [inla.check.parts()], [inla.check()]
#' @export
inla.check.parts.manual <- function(Qprior, Qpost, mu, weights, mu0 = NULL, constr = NULL,
                         theta = NULL, likelihood = "unknown") {
  K <- length(Qprior)
  stopifnot(length(Qpost) == K, length(mu) == K, length(weights) == K,
            all(weights >= 0), sum(weights) > 0)
  n <- nrow(Qprior[[1]])
  if (is.null(mu0)) mu0 <- rep(list(numeric(n)), K)
  as_sym <- function(Q) Matrix::forceSymmetric(methods::as(Q, "CsparseMatrix"))
  Qprior <- lapply(Qprior, as_sym)
  Qpost  <- lapply(Qpost, as_sym)

  ## Data curvature D_k = Qpost - Qprior per node (sparse; nonzero where obs load).
  ## Subtract the stored triangles directly when both use the same triangle
  ## (Matrix's symmetric - symmetric path is slow); identical result.
  tri <- function(S) methods::new("dgCMatrix", i = S@i, p = S@p, x = S@x, Dim = S@Dim)
  D <- lapply(seq_len(K), function(k) {
    A <- Qpost[[k]]; B <- Qprior[[k]]
    if (methods::is(A, "dsCMatrix") && methods::is(B, "dsCMatrix") && A@uplo == B@uplo) {
      Rg <- tri(A) - tri(B)
      thr <- if (length(Rg@x)) 1e-12 * max(abs(Rg@x)) else 0
      Rg <- Matrix::drop0(Rg, tol = thr)
      return(methods::new("dsCMatrix", i = Rg@i, p = Rg@p, x = Rg@x, Dim = Rg@Dim, uplo = A@uplo))
    }
    raw <- A - B
    thr <- if (length(raw@x)) 1e-12 * max(abs(raw@x)) else 0
    Matrix::forceSymmetric(Matrix::drop0(raw, tol = thr))
  })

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
  }
  structure(list(Qprior = Qprior, Qpost = Qpost, D = D,
                 mu = lapply(mu, as.numeric), mu0 = lapply(mu0, as.numeric),
                 w = weights / sum(weights), K = K, n = n,
                 constr = constr, theta = theta,
                 likelihood = tolower(likelihood)),
            class = "sb_parts")
}

#' Sigma_c %*% B at node k: posterior covariance times a matrix via a
#' Cholesky solve, with kriging correction when constraints exist.
#' Only used in the INLA-unavailable fallback; the Cholesky is computed on the fly.
#' @noRd
sb_sigma_times <- function(parts, k, B) {
  f <- Matrix::Cholesky(parts$Qpost[[k]], LDL = FALSE, super = NA)
  out <- as.matrix(Matrix::solve(f, B))
  if (!is.null(parts$constr)) {
    SAt <- as.matrix(Matrix::solve(f, t(parts$constr)))
    out <- out - SAt %*% solve(parts$constr %*% SAt, crossprod(SAt, as.matrix(B)))
  }
  out
}

## ---- selected inverse via INLA::inla.qinv ------------------------------------

#' Augmented sparsity pattern: P with stored zeros for every pair inside each F(V).
#' @param P a symmetric sparse precision matrix.
#' @param Fsets list of integer vectors (one F(V) per block).
#' @return a dsTMatrix with the augmented pattern. Stored zeros survive.
#' @noRd
sb_augmented_pattern <- function(P, Fsets, MF = NULL, pattern = NULL) {
  n <- nrow(P)
  if (!is.null(pattern)) {
    ## exactly the requested pairs (no all-pairs-within-set expansion)
    S <- methods::as(methods::as(pattern, "generalMatrix"), "TsparseMatrix")
  } else {
  N <- length(Fsets)
  if (is.null(MF))
    MF <- Matrix::sparseMatrix(
      i = unlist(Fsets), j = rep(seq_len(N), lengths(Fsets)),
      x = 1, dims = c(n, N))
  S <- MF %*% Matrix::t(MF)
  S <- methods::as(S, "TsparseMatrix")
  }
  S <- methods::as(Matrix::forceSymmetric(methods::as(S + Matrix::t(S), "CsparseMatrix"), uplo = "U"), "TsparseMatrix")
  ut <- S@i <= S@j
  si <- S@i[ut]; sj <- S@j[ut]

  ## CsparseMatrix sums duplicates; forceSymmetric takes upper triangle without exact-symmetry check
  Pt <- methods::as(Matrix::forceSymmetric(methods::as(P, "CsparseMatrix"), uplo = "U"), "TsparseMatrix")
  pi_ <- Pt@i; pj <- Pt@j; px <- Pt@x

  ## P entries first so duplicated() keeps P's values
  all_i <- c(pi_, si); all_j <- c(pj, sj); all_x <- c(px, rep(0, length(si)))
  key <- all_i + all_j * as.double(n)
  dup <- duplicated(key)
  new("dsTMatrix", i = as.integer(all_i[!dup]), j = as.integer(all_j[!dup]),
      x = all_x[!dup], Dim = c(n, n), uplo = "U")
}

#' Selected inverse: Sigma on the augmented pattern of P, via INLA::inla.qinv.
#' @param P posterior precision at one node (symmetric sparse).
#' @param Fsets list of integer vectors (one F(V) per block).
#' @param constr optional constraint matrix (nc x n); when present, inla.qinv
#'   returns the kriging-corrected Sigma_c entries directly.
#' @return a CsparseMatrix (symmetric), or NULL if INLA is not available.
#' @noRd
sb_selinv <- function(P, Fsets = NULL, MF = NULL, constr = NULL, pattern = NULL) {
  if (!requireNamespace("INLA", quietly = TRUE)) return(NULL)
  P_aug <- sb_augmented_pattern(P, Fsets, MF = MF, pattern = pattern)
  constr_arg <- if (!is.null(constr))
    list(A = constr, e = rep(0, nrow(constr)))
  tryCatch(methods::as(INLA::inla.qinv(P_aug, constr = constr_arg), "CsparseMatrix"),
           error = function(e) NULL)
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
