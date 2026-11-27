## refit.R -- sb_refit(): scale-only refit via INLA generic3.
##
## Q(tau, s) = tau [(R - sum G_c) + sum exp(theta_c) G_c]
## s_c = exp(-theta_c); at theta_c = 0, Q = tau R (no change).

.sb_extract_R <- function(fit, tag, parts) {
  ct <- parts$contents; j <- which(ct$tag == tag)
  if (length(j) != 1L) stop("component '", tag, "' not found", call. = FALSE)
  idx <- seq.int(ct$start[j], length.out = ct$length[j])
  cfg <- fit$misc$configs$config
  if (length(cfg) < 2L) stop("need >= 2 configurations", call. = FALSE)

  ti <- match(paste0("Precision for ", tag), rownames(fit$summary.hyperpar))
  get_tau <- function(k)
    if (!is.na(ti)) exp(cfg[[k]]$theta[ti])
    else max(Matrix::diag(sb_inla_sym(cfg[[k]]$Qprior)[idx, idx]))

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

.sb_read_hyper <- function(fit, tag) {
  ah <- fit$all.hyper$random
  for (i in seq_along(ah)) {
    nm <- ah[[i]]$hyperid
    if (is.numeric(nm)) nm <- names(ah)[i]
    if (!is.null(nm) && identical(as.character(nm), tag)) {
      ti <- ah[[i]]$hyper$theta
      h <- list(prior = as.character(ti$prior), param = ti$param,
                initial = ti$initial, fixed = isTRUE(ti$fixed))
      prec_row <- match(paste0("Precision for ", tag), rownames(fit$summary.hyperpar))
      if (!is.na(prec_row))
        h$initial <- log(fit$summary.hyperpar[prec_row, "mode"])
      return(h)
    }
  }
  stop("prior for '", tag, "' not found", call. = FALSE)
}

.sb_generic3_spec <- function(R, lift_mats, orig_hyper) {
  G <- lapply(lift_mats, `[[`, "C2")
  Cm <- c(list(Matrix::drop0(R - Reduce(`+`, G))), G)
  hy <- list(prec1 = list(initial = 0, fixed = TRUE))
  for (c in seq_along(G))
    hy[[paste0("prec", 1L + c)]] <- list(prior = "gaussian", param = c(0, 1))
  hy[["prec.common"]] <- orig_hyper
  list(Cmatrix = Cm, hyper = hy)
}

.sb_rewrite_formula <- function(fml, tag, cm_name, hy_name, constr, env) {
  .walk <- function(expr) {
    if (is.call(expr) && identical(expr[[1]], as.name("f"))) {
      a1 <- as.list(expr)[-1][[1]]
      found <- (is.character(a1) && a1 == tag) ||
               (is.name(a1) && as.character(a1) == tag)
      if (found) {
        na <- list(a1, model = "generic3",
                   Cmatrix = as.name(cm_name), hyper = as.name(hy_name),
                   constr = FALSE)
        if (!is.null(constr)) {
          ec <- paste0(".sb_ec_", tag)
          assign(ec, list(A = constr, e = rep(0, nrow(constr))), envir = env)
          na$extraconstr <- as.name(ec)
        }
        return(as.call(c(list(as.name("f")), na)))
      }
    }
    if (is.call(expr)) for (i in seq_along(expr)) expr[[i]] <- .walk(expr[[i]])
    expr
  }
  fml[[3]] <- .walk(fml[[3]]); fml
}

.sb_merge_regions <- function(regions, R) {
  n <- length(regions); if (n <= 1L) return(regions)
  p <- seq_len(n)
  find <- function(x) { while (p[x] != x) { p[x] <<- p[p[x]]; x <- p[x] }; x }
  for (i in 1:(n - 1)) for (j in (i + 1):n) {
    ri <- regions[[i]]; rj <- regions[[j]]
    if (length(intersect(ri, rj)) > 0 || any(R[ri, rj, drop = FALSE] != 0)) {
      a <- find(i); b <- find(j); if (a != b) p[b] <- a
    }
  }
  g <- split(seq_len(n), vapply(seq_len(n), find, 1L))
  lapply(g, function(ix) sort(unique(unlist(regions[ix]))))
}

#' Refit with per-cluster scale parameters via generic3
#'
#' @param fit an \code{inla} object.
#' @param res a \code{\link{strain_test}} result.
#' @param force if TRUE, refit the top-BF block even when nothing is flagged.
#' @param max_clusters overall cap (default 5).
#' @param max_per_comp per-component cap (default 9).
#' @param ... passed to \code{INLA::inla}.
#' @return the refitted \code{inla} object with attribute \code{sb_refit}.
#' @export
sb_refit <- function(fit, res, force = FALSE, max_clusters = 5L,
                     max_per_comp = 9L, ...) {
  if (!requireNamespace("INLA", quietly = TRUE)) stop("INLA required", call. = FALSE)
  stopifnot(inherits(fit, "inla"), inherits(res, "strain_test"))
  parts <- sb_from_inla(fit); tab <- res$table

  ## ---- select blocks --------------------------------------------------------
  if (nrow(res$clusters) > 0) {
    cl <- res$clusters[order(res$clusters$BF, decreasing = TRUE), , drop = FALSE]
    if (nrow(cl) > max_clusters) cl <- cl[seq_len(max_clusters), , drop = FALSE]
    by_comp <- split(seq_len(nrow(cl)), cl$component)
    regions_by_comp <- lapply(by_comp, function(rows) lapply(rows, function(r) {
      sort(unique(unlist(res$blocks[which(tab$cluster == cl$cluster[r])])))
    }))
  } else if (force) {
    top <- which.max(tab$logBF)
    regions_by_comp <- setNames(list(list(res$blocks[[top]])), tab$component[top])
  } else stop("no flagged clusters", call. = FALSE)

  ## ---- per-component: extract R, build generic3 -----------------------------
  fml <- fit$.args$formula
  orig_env <- environment(fml) %||% globalenv()
  fml_env <- new.env(parent = orig_env)
  ci_all <- list()

  for (ctag in names(regions_by_comp)) {
    ct <- parts$contents; j <- which(ct$tag == ctag)
    cs <- ct$start[j]
    R <- .sb_extract_R(fit, ctag, parts)
    comp_idx <- seq.int(cs, length.out = ct$length[j])
    constr <- NULL
    if (!is.null(parts$constr)) {
      Ac <- parts$constr[, comp_idx, drop = FALSE]
      keep <- rowSums(Ac != 0) > 0
      if (any(keep)) constr <- Ac[keep, , drop = FALSE]
    }
    regs <- lapply(regions_by_comp[[ctag]], function(nd) nd - (cs - 1L))
    regs <- .sb_merge_regions(regs, R)
    if (length(regs) > max_per_comp) regs <- regs[seq_len(max_per_comp)]
    lifts <- lapply(regs, function(V) .sb_lift_matrices(R, V, constr))
    g3 <- .sb_generic3_spec(R, lifts, .sb_read_hyper(fit, ctag))
    cm <- paste0(".sb_cm_", ctag); hy <- paste0(".sb_hy_", ctag)
    assign(cm, g3$Cmatrix, envir = fml_env)
    assign(hy, g3$hyper, envir = fml_env)
    fml <- .sb_rewrite_formula(fml, ctag, cm, hy, constr, fml_env)
    ci_all[[ctag]] <- list(g3 = g3, ns = length(regs), regs = regs)
  }
  environment(fml) <- fml_env

  ## ---- two INLA calls -------------------------------------------------------
  a <- fit$.args
  cc <- a$control.compute %||% list(); cc$config <- TRUE
  com <- c(list(family = a$family, data = a$data, control.compute = cc), list(...))
  for (nm in setdiff(names(a), c("formula", "family", "data", "control.compute", ".parent.frame")))
    if (!(nm %in% names(com))) com[[nm]] <- a[[nm]]

  fit_free <- do.call(INLA::inla, c(list(formula = fml), com))

  base_env <- new.env(parent = orig_env)
  for (nm in ls(fml_env, all.names = TRUE)) assign(nm, get(nm, fml_env), envir = base_env)
  for (ctag in names(ci_all)) {
    ci <- ci_all[[ctag]]; hb <- ci$g3$hyper
    for (c in seq_len(ci$ns))
      hb[[paste0("prec", 1L + c)]] <- list(initial = 0, fixed = TRUE)
    assign(paste0(".sb_hy_", ctag), hb, envir = base_env)
  }
  fml_base <- fml; environment(fml_base) <- base_env
  fit_base <- do.call(INLA::inla, c(list(formula = fml_base), com))

  ## ---- summary --------------------------------------------------------------
  hyp <- fit_free$summary.hyperpar; out <- list()
  for (ctag in names(ci_all)) {
    ci <- ci_all[[ctag]]
    rows <- grep(paste0("Cmatrix.*for ", ctag), rownames(hyp))
    for (c in seq_len(ci$ns)) {
      s <- if (c <= length(rows)) {
        r <- hyp[rows[c], ]
        list(median = 1/r$`0.5quant`, q025 = 1/r$`0.975quant`, q975 = 1/r$`0.025quant`)
      }
      out[[length(out) + 1L]] <- list(component = ctag, region = ci$regs[[c]], s = s)
    }
  }
  attr(fit_free, "sb_refit") <- list(
    clusters = out, mlik_diff = fit_free$mlik[1, 1] - fit_base$mlik[1, 1])
  fit_free
}
