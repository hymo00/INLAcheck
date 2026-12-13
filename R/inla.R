## inla.R -- the only INLA-dependent file: a fitted INLA object -> sb_parts (inla.check.parts).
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


#' Build an sb_parts from an INLA fit
#'
#' Reads the stored configurations from a fitted INLA model and assembles
#' the `sb_parts` object that [inla.check()] and other functions consume.
#' The fit must use `control.compute = list(config = TRUE)`.
#'
#' @param fit An `INLA::inla()` object with stored configurations.
#' @param weights Numeric vector, one per configuration, or `NULL`
#'   (default: proportional to `exp(log.posterior)`).
#' @param mean Character. Which posterior mean to use: `"mean"` (Gaussian
#'   approximation; default) or `"improved.mean"` (skewness-corrected).
#'
#' @return An `sb_parts` object (a list) with:
#' \describe{
#'   \item{`Qprior`}{List of K sparse prior precisions \eqn{Q(\theta_k)}.}
#'   \item{`Qpost`}{List of K sparse posterior precisions
#'     \eqn{Q(\theta_k) + D_k}.}
#'   \item{`D`}{List of K sparse matrices \eqn{D_k = Q_{post} - Q_{prior}}
#'     (likelihood curvature).}
#'   \item{`mu`}{List of K posterior means.}
#'   \item{`mu0`}{List of K prior means.}
#'   \item{`w`}{Normalised integration weights.}
#'   \item{`K`}{Number of configurations.}
#'   \item{`n`}{Latent-field dimension.}
#'   \item{`constr`}{Constraint matrix (\eqn{n_c \times n}), or `NULL`.}
#'   \item{`likelihood`}{Observation family (e.g. `"gaussian"`,
#'     `"poisson"`).}
#'   \item{`contents`}{`data.frame` with `tag`, `start`, `length` for
#'     each latent component (random effects, intercept, predictor).}
#' }
#' @seealso [inla.check.parts.manual()], [inla.check()]
#' @export
inla.check.parts <- function(fit, weights = NULL, mean = c("mean", "improved.mean")) {
  mean <- match.arg(mean)
  cfg <- fit$misc$configs
  if (is.null(cfg)) stop("no configs stored; refit with control.compute = list(config = TRUE)",
                         call. = FALSE)
  conf <- cfg$config; K <- length(conf)
  if (is.null(conf[[1]]$Qprior))
    stop("this INLA version does not store $Qprior in configs; supply the prior ",
         "precisions yourself through inla.check.parts.manual()", call. = FALSE)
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
  parts <- inla.check.parts.manual(Qprior, Qpost, cs$mu, weights, constr = cs$A, theta = theta,
                        likelihood = if (length(fam) == 1) fam else "mixed")
  parts$contents <- sb_align_contents(cfg$contents, n)
  parts$inla_notes <- cs$notes

  ## Sanity check: every observed component must have at least one node with D != 0.
  if (!is.null(parts$contents)) {
    ct <- parts$contents
    obs_any <- Reduce(`|`, lapply(parts$D, function(Dk) Matrix::diag(Dk) != 0))
    for (j in seq_along(ct$tag)) {
      if (ct$tag[j] %in% c("Predictor", "APredictor")) next
      comp_idx <- seq.int(ct$start[j], length.out = ct$length[j])
      if (!any(obs_any[comp_idx]))
        message("inla.check.parts: component '", ct$tag[j],
                "' has D[i,i] = 0 on all nodes at every config; ",
                "it may not receive observations (check the predictor)")
    }
  }

  parts
}

#' Full symmetric sparse matrix from INLA storage (whole matrix or one triangle).
#' @noRd
sb_inla_sym <- function(Q) {
  ## Fast exact path: INLA stores configs as the upper triangle of a dgCMatrix.
  ## Verify that in O(nnz), then relabel the stored triangle as symmetric.
  if (methods::is(Q, "dgCMatrix")) {
    col <- rep.int(seq_len(ncol(Q)) - 1L, diff(Q@p))
    if (all(Q@i <= col))
      return(methods::new("dsCMatrix", i = Q@i, p = Q@p, x = Q@x, Dim = Q@Dim, uplo = "U"))
    if (all(Q@i >= col))
      return(methods::new("dsCMatrix", i = Q@i, p = Q@p, x = Q@x, Dim = Q@Dim, uplo = "L"))
  }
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

#' Constraint matrix from INLA's configs.
#' Verifies A mu = 0 at every node. For identifying constraints where the
#' posterior mean drifts off the constraint (Q A' = 0), kriging-corrects mu.
#' @noRd
sb_inla_constr <- function(cc, n, mu, Qprior, Qpost) {
  if (is.null(cc) || is.null(cc$A) || !isTRUE(cc$nc > 0)) return(list(A = NULL, mu = mu, notes = NULL))
  A <- as.matrix(cc$A)
  if (ncol(A) != n || nrow(A) != cc$nc)
    stop("constraint matrix dimensions (", nrow(A), " x ", ncol(A),
         ") do not match nc = ", cc$nc, " and n = ", n,
         "; supply constr through inla.check.parts.manual()", call. = FALSE)
  if (!is.null(cc$e) && any(abs(cc$e) > 1e-12))
    stop("nonzero constraint right-hand side: supply a feasible prior mean through ",
         "inla.check.parts.manual(mu0 = ...)", call. = FALSE)
  rel_viol <- max(vapply(mu, function(m) {
    max(abs(A %*% m)) / (max(abs(A)) * max(1, max(abs(m))) * sqrt(n))
  }, 1))
  if (rel_viol < 1e-6) return(list(A = A, mu = mu, notes = NULL))
  ident <- all(vapply(Qprior, function(Q) {
    R <- as.matrix(Q %*% t(A)); max(abs(R)) <= 1e-8 * max(1, max(abs(Q@x))) * max(1, max(abs(A)))
  }, TRUE))
  kriging_correct <- function() {
    Map(function(m, P) {
      SAt <- as.matrix(Matrix::solve(P, t(A)))
      as.numeric(m - SAt %*% solve(A %*% SAt, A %*% m))
    }, mu, Qpost)
  }
  if (ident) {
    mu <- kriging_correct()
    return(list(A = A, mu = mu, notes = "means kriging-corrected onto constraint"))
  }
  if (rel_viol < 1e-3) {
    warning("constraint rounding violation (relative = ",
            formatC(rel_viol, digits = 2, format = "e"), ")", call. = FALSE)
    AAt_inv <- solve(A %*% t(A))
    mu <- lapply(mu, function(m) as.numeric(m - t(A) %*% AAt_inv %*% (A %*% m)))
    return(list(A = A, mu = mu, notes = NULL))
  }
  stop("posterior means do not satisfy the constraint (relative violation = ",
       formatC(rel_viol, digits = 2, format = "e"), ")", call. = FALSE)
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
