## utils.R -- small helpers with no statistical content.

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
#' Fails loudly if the matrix is (numerically) singular: that is the
#' admissibility condition Q_VV > 0 of v17 Step 1.
#' @noRd
sym_isqrt <- function(A, tol = 1e-10) {
  A <- (A + t(A)) / 2
  ev <- eigen(A, symmetric = TRUE)
  d <- ev$values
  if (min(d) <= tol * max(d))
    stop("restricted prior precision is singular (min/max eigenvalue ",
         format(min(d) / max(d), digits = 3), "): the block is not admissible ",
         "(v17 Step 1). For an intrinsic model use pivot = 'conditional'.",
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
