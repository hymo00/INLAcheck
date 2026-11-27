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

  ## Sanity check: every observed component must have at least one node with D != 0.
  if (!is.null(parts$contents)) {
    ct <- parts$contents
    for (j in seq_along(ct$tag)) {
      if (ct$tag[j] %in% c("Predictor", "APredictor")) next
      comp_idx <- seq.int(ct$start[j], length.out = ct$length[j])
      has_obs <- vapply(seq_len(parts$K), function(k) {
        any(Matrix::diag(parts$D[[k]])[comp_idx] != 0)
      }, TRUE)
      if (!any(has_obs))
        message("sb_from_inla: component '", ct$tag[j],
                "' has D[i,i] = 0 on all nodes at every config; ",
                "it may not receive observations (check the predictor)")
    }
  }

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
         "; supply constr through sb_fit_parts()", call. = FALSE)
  if (!is.null(cc$e) && any(abs(cc$e) > 1e-12))
    stop("nonzero constraint right-hand side: supply a feasible prior mean through ",
         "sb_fit_parts(mu0 = ...)", call. = FALSE)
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

#' Prior precision at a data-independent theta0
#'
#' Reruns INLA with the response set to `NA` and the hyperparameters fixed at
#' `theta0`, then extracts the prior precision aligned to the same latent index
#' space as [sb_from_inla()].
#'
#' @param fit an `INLA::inla()` fit (the original, with data).
#' @param theta0 numeric vector of hyperparameters. `NULL` (default) uses INLA's
#'   default initial values (these do not depend on y).
#' @return a symmetric sparse prior precision matrix with attribute `theta0`.
#' @export
sb_Qprior_at_theta0 <- function(fit, theta0 = NULL) {
  if (!requireNamespace("INLA", quietly = TRUE))
    stop("INLA is required for sb_Qprior_at_theta0", call. = FALSE)
  args <- fit$.args
  fml <- args$formula
  environment(fml) <- environment()
  y_na <- rep(NA, NROW(args$data[[as.character(fml[[2]])]]))
  args$data[[as.character(fml[[2]])]] <- y_na
  ctrl_mode <- list(fixed = TRUE)
  if (!is.null(theta0)) ctrl_mode$theta <- theta0
  fit0 <- tryCatch(
    INLA::inla(fml, family = args$family, data = args$data,
               control.compute = list(config = TRUE),
               control.mode = ctrl_mode),
    error = function(e) {
      stop("INLA refit at theta0 failed; supply theta0 explicitly: ",
           conditionMessage(e), call. = FALSE)
    })
  cfg0 <- fit0$misc$configs
  Q0 <- sb_inla_sym(cfg0$config[[1]]$Qprior)
  n_orig <- nrow(Q0)
  ct <- sb_align_contents(cfg0$contents, n_orig)
  if (!is.null(ct)) {
    keep <- !(ct$tag %in% c("Predictor", "APredictor"))
    if (any(!keep)) {
      all_idx <- unlist(lapply(which(keep), function(j)
        seq.int(ct$start[j], length.out = ct$length[j])))
      Q0 <- Q0[all_idx, all_idx, drop = FALSE]
    }
  }
  structure(Q0, theta0 = if (is.null(theta0)) "default" else theta0)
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
