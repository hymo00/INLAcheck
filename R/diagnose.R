## diagnose.R -- strain_test for a family of predeclared blocks.
##
## For each node k and block V: sb_block_core() -> (a, d) -> M_k, rho2_k,
## log B_k(1/gamma), log B_k(gamma), and (Gaussian likelihood only) p_k.
## Hyperparameters are integrated with the weights omega_k:
##   Mbar = sum_k omega_k M_k          (tower property)
##   BF   = sum_k omega_k BF_k
## p_spec is evaluated at the modal node only (Gaussian likelihood).

## ---- triplet-based vectorised submatrix extraction -------------------------

.sym_triplets <- function(X) {
  Xt <- methods::as(methods::as(methods::as(X, "generalMatrix"),
                                "CsparseMatrix"), "TsparseMatrix")
  list(key = Xt@i + as.double(Xt@j) * nrow(X), x = Xt@x, n = nrow(X))
}

.gather <- function(tr, rows, cols) {
  pk <- (rows - 1L) + as.double(cols - 1L) * tr$n
  vals <- tr$x[match(pk, tr$key)]
  vals[is.na(vals)] <- 0
  vals
}

.gather_blocks <- function(tr, row_sets, col_sets) {
  nr <- lengths(row_sets); nc <- lengths(col_sets)
  all_r <- unlist(mapply(rep, row_sets, nc, SIMPLIFY = FALSE), use.names = FALSE)
  all_c <- unlist(mapply(function(cs, n) rep(cs, each = n), col_sets, nr,
                         SIMPLIFY = FALSE), use.names = FALSE)
  vals <- .gather(tr, all_r, all_c)
  sizes <- nr * nc
  split_vals <- split(vals, rep.int(seq_along(row_sets), sizes))
  mapply(function(v, r, c) matrix(v, r, c), split_vals, nr, nc, SIMPLIFY = FALSE)
}

## ---- p_cert spline interpolation -------------------------------------------

.pcert_interp <- function(Mbar, dims) {
  p <- rep(1, length(Mbar))
  pos <- Mbar > 0 & is.finite(Mbar)
  if (!any(pos)) return(p)
  unique_d <- sort(unique(dims[pos]))
  for (d in unique_d) {
    sel <- which(pos & dims == d)
    if (!length(sel)) next
    M_sel <- Mbar[sel]
    M_lo <- max(min(M_sel) * 0.5, 1e-6)
    M_hi <- max(M_sel) * 2
    if (M_lo >= M_hi) M_hi <- M_lo * 10
    grid <- exp(seq(log(M_lo), log(M_hi), length.out = 400L))
    log_p <- vapply(grid, function(M) log(sb_pcert(M, d)), 1)
    sp <- stats::splinefun(log(grid), log_p, method = "natural")
    p[sel] <- exp(sp(log(M_sel)))
  }
  pmin(pmax(p, 0), 1)
}

#' Technical settings for [strain_test()]
#'
#' @param pivot `"auto"` (conditional when constraints exist, marginal
#'   otherwise), `"marginal"` or `"conditional"`.
#' @param R_spec Monte Carlo draws for non-isotropic spectra (Gaussian
#'   likelihood only).
#' @param seed seed for the spectral Monte Carlo (the caller's RNG state is
#'   restored). `NULL` uses the current stream.
#' @param Qprior0 optional prior precision at a data-independent theta0
#'   (passed to [sb_blocks_auto()] when `blocks` is NULL).
#' @param chunk number of blocks processed per memory chunk.
#' @return a named list of class `sb_control`.
#' @export
sb_control <- function(pivot = c("auto", "marginal", "conditional"),
                       R_spec = 1e5L, seed = 1L, Qprior0 = NULL,
                       chunk = 5e4L) {
  pivot <- match.arg(pivot)
  stopifnot(is.numeric(R_spec), length(R_spec) == 1L,
            is.null(seed) || (is.numeric(seed) && length(seed) == 1L),
            is.null(Qprior0) || inherits(Qprior0, "Matrix") || is.matrix(Qprior0),
            is.numeric(chunk), length(chunk) == 1L)
  structure(list(pivot = pivot, R_spec = as.integer(R_spec), seed = seed,
                 Qprior0 = Qprior0, chunk = as.integer(chunk)),
            class = "sb_control")
}

#' Check latent Gaussianity of a fitted INLA model, without refitting
#'
#' @param fit an `inla` object fitted with
#'   `control.compute = list(config = TRUE)`, or an `sb_parts` object.
#' @param blocks `NULL` (default) builds blocks automatically from each
#'   component's prior correlation; or a list of integer vectors of latent
#'   indices (overlap allowed), chosen without looking at the data.
#'   See [sb_component_index()].
#' @param kappa_design predeclared severity of the reciprocal alternative
#'   (default 3, so gamma = phi^2). Must not be tuned after seeing the data.
#' @param flag_bf Bayes factor threshold for flagging (default 10).
#' @param rho2_floor rho2 threshold below which blocks are weakly informed
#'   and `p_spec` is set to NA (default 0.1).
#' @param control technical settings; see [sb_control()].
#' @return an object of class `strain_test` with `table` (per block), `nodes`
#'   (per node), and `clusters` (per cluster).
#' @export
strain_test <- function(fit, blocks = NULL, kappa_design = 3,
                        flag_bf = 10, rho2_floor = 0.1,
                        control = sb_control()) {
  if (inherits(fit, "inla")) {
    if (is.null(fit$misc$configs))
      stop("refit with control.compute = list(config = TRUE)", call. = FALSE)
    parts <- sb_from_inla(fit)
  } else if (inherits(fit, "sb_parts")) {
    parts <- fit
  } else {
    stop("fit must be an 'inla' object or an 'sb_parts' object", call. = FALSE)
  }
  pivot <- sb_resolve_pivot(parts, control$pivot)
  spec <- identical(parts$likelihood, "gaussian")

  ## Block source
  block_source <- "user"; skipped <- character(0)
  if (is.null(blocks)) {
    blocks <- sb_blocks_auto(parts, Qprior0 = control$Qprior0, seed = control$seed)
    block_source <- "auto"
    skipped <- attr(blocks, "skipped") %||% character(0)
  } else {
    if (!is.list(blocks)) stop("blocks must be NULL or a list of integer vectors", call. = FALSE)
    suppressMessages(val <- sb_validate_blocks(blocks, parts))
    if (!val$ok) stop(paste(val$problems, collapse = "; "), call. = FALSE)
  }
  block_component <- attr(blocks, "component")
  if (is.null(block_component) && !is.null(parts$contents))
    block_component <- sb_block_component(parts, blocks)

  N <- length(blocks); K <- parts$K; w <- parts$w; kmode <- which.max(w)
  n <- parts$n
  gamma <- sb_gamma(kappa_design)

  if (N == 0L) {
    empty_tab <- data.frame(block = integer(0), m = integer(0), size = integer(0),
      boundary = integer(0), M = numeric(0), kappa_hat = numeric(0),
      rho2 = numeric(0), rho2_mode = numeric(0), min_a = numeric(0),
      p_cert = numeric(0), logBF = numeric(0),
      bf_ok = logical(0), logB_minus = numeric(0), logB_plus = numeric(0),
      D_conflict = numeric(0), n_obs_nodes = integer(0),
      reading = character(0), flagged = logical(0), stringsAsFactors = FALSE)
    return(structure(list(table = empty_tab, blocks = blocks, pivot = pivot,
      M_node = matrix(NA_real_, 0, K), w = w, likelihood = parts$likelihood,
      kappa_design = kappa_design, gamma = gamma,
      flag_bf = flag_bf, rho2_floor = rho2_floor,
      block_source = block_source, skipped = skipped,
      notes = "no blocks could be built", contents = parts$contents),
      class = "strain_test"))
  }
  R_spec <- control$R_spec; seed <- control$seed
  G_mc <- if (spec) with_seed(seed, matrix(stats::rchisq(max(lengths(blocks)) * R_spec, 1),
                                        max(lengths(blocks))))
  Mk <- rho2k <- lBm <- lBp <- mina <- matrix(NA_real_, N, K)
  p_spec_mode <- rep(NA_real_, N)
  dims <- integer(N); D_conflict <- rep(NA_real_, N)
  selinv_msg_shown <- FALSE; notes <- character(0)
  dense_threshold <- getOption("LGMdiag.dense_threshold", 5000L)
  use_dense <- n <= dense_threshold

  ## Block membership matrix (shared across nodes)
  MV <- Matrix::sparseMatrix(i = unlist(blocks), j = rep(seq_len(N), lengths(blocks)),
                             x = 1, dims = c(n, N))

  for (k in seq_len(K)) {
    Dg <- methods::as(methods::as(parts$D[[k]], "generalMatrix"), "CsparseMatrix")

    ## Batched F-sets via sparse product
    MF <- methods::as((abs(Dg) %*% MV) != 0 | MV != 0, "CsparseMatrix")
    Fsets <- lapply(seq_len(N), function(bi) {
      p1 <- MF@p[bi] + 1L; p2 <- MF@p[bi + 1L]
      if (p1 > p2) integer(0) else MF@i[p1:p2] + 1L
    })

    if (max(lengths(Fsets)) > getOption("LGMdiag.F_warn", 50L) && !selinv_msg_shown) {
      warning("some F(V) are large (an observation loads on many nodes)", call. = FALSE)
      selinv_msg_shown <- TRUE
    }
    if (use_dense) {
      Si <- methods::as(solve(as.matrix(parts$Qpost[[k]])), "CsparseMatrix")
    } else {
      Si_raw <- sb_selinv(parts$Qpost[[k]], Fsets, MF = MF)
      Si <- if (!is.null(Si_raw)) methods::as(methods::as(Si_raw, "generalMatrix"), "CsparseMatrix")
            else NULL
    }
    if (is.null(Si) && !selinv_msg_shown) {
      message("INLA not available: per-block solves (slow for large n)")
      selinv_msg_shown <- TRUE
    }

    ## Precompute g_k = Q (mu - mu0) once per node
    gk <- as.numeric(parts$Qprior[[k]] %*% (parts$mu[[k]] - parts$mu0[[k]]))

    ## Vectorised submatrix extraction via triplets
    use_identity <- !is.null(Si)
    if (use_identity) {
      tr_Q <- .sym_triplets(parts$Qprior[[k]])
      tr_D <- .sym_triplets(Dg)
      tr_Si <- .sym_triplets(Si)
      DSAt_k <- if (!is.null(parts$kriging)) {
        kr <- parts$kriging[[k]]
        as.matrix(Dg %*% kr$SAt)
      }
      constr_t <- if (!is.null(parts$constr)) t(parts$constr)
    }

    ## Per-block computation in chunks to bound memory
    chunk <- control$chunk
    for (start in seq(1L, N, by = chunk)) {
      ids <- start:min(N, start + chunk - 1L)
      if (use_identity) {
        QVV_mats  <- .gather_blocks(tr_Q,  blocks[ids], blocks[ids])
        DVV_mats  <- .gather_blocks(tr_D,  blocks[ids], blocks[ids])
        DFV_mats  <- .gather_blocks(tr_D,  Fsets[ids],  blocks[ids])
        SiFF_mats <- .gather_blocks(tr_Si, Fsets[ids],  Fsets[ids])
      }
      for (jj in seq_along(ids)) {
        i <- ids[jj]
        V <- blocks[[i]]
        if (use_identity) {
          QVV <- QVV_mats[[jj]]
          Psi <- QVV - DVV_mats[[jj]] + base::crossprod(DFV_mats[[jj]], SiFF_mats[[jj]] %*% DFV_mats[[jj]])
          if (!is.null(parts$kriging)) {
            Ups <- constr_t[V, , drop = FALSE] - DSAt_k[V, , drop = FALSE]
            Psi <- Psi - Ups %*% (kr$ASAt_inv %*% t(Ups))
          }
          Psi <- (Psi + t(Psi)) / 2
          cr <- sb_block_core(parts, V, k, pivot, Psi = Psi, need_W = FALSE,
                              gk = gk, QVV = QVV)
        } else {
          cr <- sb_block_core(parts, V, k, pivot, need_W = FALSE, gk = gk)
        }
        dims[i] <- cr$m
        Mk[i, k]    <- sb_M_node(cr$a, cr$d)
        rho2k[i, k] <- sb_rho2(cr$a)
        mina[i, k]  <- min(cr$a)
        bf <- sb_logbf_node(cr$a, cr$d, gamma)
        lBm[i, k] <- bf[1]; lBp[i, k] <- bf[2]
        if (spec && k == kmode) p_spec_mode[i] <- sb_pspec(Mk[i, k], cr$a, G = G_mc)
        if (k == kmode && all(cr$a > 1e-12)) D_conflict[i] <- sum(cr$d^2 / cr$a)
      }
      if (use_identity) rm(QVV_mats, DVV_mats, DFV_mats, SiFF_mats)
    }
    rm(Si, Dg)
  }

  ## integrate over hyperparameter nodes; BF unavailable if any node fails
  Mbar <- as.numeric(Mk %*% w)
  ok <- apply(is.finite(lBm), 1, all)
  agg <- function(L) ifelse(ok, apply(sweep(L, 2, log(w), `+`), 1, logsumexp), NA_real_)
  logB_minus <- agg(lBm); logB_plus <- agg(lBp)
  logBF <- ifelse(ok, mapply(function(x, y) logsumexp(c(log(gamma / (gamma + 1)) + x,
                                                        log(1 / (gamma + 1)) + y)),
                             logB_minus, logB_plus), NA_real_)
  BF <- exp(logBF)
  adj <- sb_adjacency(parts$Qprior[[kmode]])
  rho2_mode <- rho2k[, kmode]

  ## C5: set p_spec to NA when rho2_mode is below floor
  if (spec) p_spec_mode[rho2_mode < rho2_floor] <- NA_real_

  ## Per-block flags and reading
  flagged <- !is.na(logBF) & BF >= flag_bf
  ## S5: compute diag(D) once for n_obs_nodes
  dg_kmode <- Matrix::diag(parts$D[[kmode]])
  n_obs_nodes <- vapply(blocks, function(V) sum(dg_kmode[V] != 0), 1L)
  reading <- ifelse(rho2_mode < rho2_floor, "weakly informed, not assessed",
                    ifelse(flagged, "strain", "no strain (informed)"))

  tab <- data.frame(
    block = seq_len(N), m = dims, size = lengths(blocks),
    boundary = vapply(blocks, function(V) length(sb_boundary(adj, V)), 1L),
    M = Mbar, kappa_hat = sb_kappa(Mbar, dims), rho2 = as.numeric(rho2k %*% w),
    rho2_mode = rho2_mode, min_a = apply(mina, 1, min),
    p_cert = .pcert_interp(Mbar, dims),
    logBF = logBF, bf_ok = ok, logB_minus = logB_minus, logB_plus = logB_plus,
    D_conflict = D_conflict, n_obs_nodes = n_obs_nodes,
    reading = reading, flagged = flagged,
    stringsAsFactors = FALSE)
  if (!is.null(block_component)) tab$component <- block_component
  if (spec) tab$p_spec <- p_spec_mode

  ## Exact p_cert for flagged blocks (spline interpolation used elsewhere)
  flagged_idx <- which(flagged)
  if (length(flagged_idx))
    tab$p_cert[flagged_idx] <- mapply(sb_pcert, Mbar[flagged_idx], dims[flagged_idx])

  ## Clusters over flagged blocks
  tab$cluster <- NA_integer_
  if (length(flagged_idx)) {
    cl_ids <- sb_clusters(blocks, flagged_idx)
    tab$cluster[flagged_idx] <- cl_ids
  }

  ## Cluster table with refit_candidate flag
  cl_tab <- .build_cluster_table(tab, blocks)

  structure(list(table = tab, blocks = blocks, pivot = pivot, M_node = Mk, w = w,
                 likelihood = parts$likelihood, kappa_design = kappa_design,
                 gamma = gamma,
                 flag_bf = flag_bf, rho2_floor = rho2_floor,
                 clusters = cl_tab,
                 block_source = block_source, skipped = skipped, notes = notes,
                 contents = parts$contents),
            class = "strain_test")
}

## ---- internal table builders ------------------------------------------------

.build_node_table <- function(blocks, tab, contents) {
  all_nodes <- sort(unique(unlist(blocks)))
  n_nodes <- length(all_nodes)
  block_ids <- rep(seq_along(blocks), lengths(blocks))
  raw_nodes <- unlist(blocks)
  node_idx <- match(raw_nodes, all_nodes)
  bf_vec <- exp(tab$logBF)

  ## max BF and rho2 per node via tapply
  max_bf <- rep(NA_real_, n_nodes)
  tap_bf <- tapply(bf_vec[block_ids], node_idx, max, na.rm = TRUE)
  max_bf[as.integer(names(tap_bf))] <- as.numeric(tap_bf)

  max_rho2 <- rep(NA_real_, n_nodes)
  tap_r2 <- tapply(tab$rho2_mode[block_ids], node_idx, max, na.rm = TRUE)
  max_rho2[as.integer(names(tap_r2))] <- as.numeric(tap_r2)

  ## Cluster assignment: for each node pick the flagged block with max BF
  node_cluster <- rep(NA_integer_, n_nodes)
  fl_mask <- !is.na(tab$cluster[block_ids])
  if (any(fl_mask)) {
    fl_node <- node_idx[fl_mask]
    fl_bf <- bf_vec[block_ids[fl_mask]]
    fl_cl <- tab$cluster[block_ids[fl_mask]]
    ord <- order(fl_node, -fl_bf)
    first <- !duplicated(fl_node[ord])
    best <- ord[first]
    node_cluster[fl_node[best]] <- fl_cl[best]
  }

  ## Component labels
  node_comp <- rep(NA_character_, n_nodes)
  if (!is.null(contents)) {
    ct <- contents
    for (j in seq_along(ct$tag)) {
      comp_idx <- seq.int(ct$start[j], length.out = ct$length[j])
      hit <- all_nodes %in% comp_idx
      node_comp[hit] <- ct$tag[j]
    }
  }
  data.frame(node = all_nodes, component = node_comp, max_BF = max_bf,
             max_rho2 = max_rho2, cluster = node_cluster, stringsAsFactors = FALSE)
}

.build_cluster_table <- function(tab, blocks) {
  cl_ids <- sort(unique(tab$cluster[!is.na(tab$cluster)]))
  if (!length(cl_ids)) return(data.frame(
    cluster = integer(0), component = character(0), n_blocks = integer(0),
    best_block = integer(0), peak_node = integer(0),
    rho2 = numeric(0), kappa_hat = numeric(0), p_cert = numeric(0), BF = numeric(0),
    refit_candidate = logical(0),
    stringsAsFactors = FALSE))
  bf_vec <- exp(tab$logBF)
  node_bf <- sb_node_max_bf(blocks, bf_vec, max(unlist(blocks)))
  rows <- lapply(cl_ids, function(cid) {
    idx <- which(tab$cluster == cid)
    best <- idx[which.max(bf_vec[idx])]
    all_nodes <- sort(unique(unlist(blocks[idx])))
    peak <- all_nodes[which.max(node_bf[all_nodes])]
    comp <- if (!is.null(tab$component)) tab$component[best] else NA_character_
    nodes_str <- .compact_range(all_nodes)
    data.frame(cluster = cid, component = comp, nodes = nodes_str,
               n_blocks = length(idx), best_block = best, peak_node = peak,
               rho2 = tab$rho2_mode[best], kappa_hat = tab$kappa_hat[best],
               p_cert = tab$p_cert[best], BF = exp(tab$logBF[best]),
               refit_candidate = TRUE,
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

.compact_range <- function(x) {
  x <- sort(unique(x))
  if (!length(x)) return("")
  breaks <- c(0, which(diff(x) != 1), length(x))
  parts <- character(length(breaks) - 1L)
  for (i in seq_along(parts)) {
    s <- x[breaks[i] + 1L]; e <- x[breaks[i + 1L]]
    parts[i] <- if (s == e) as.character(s) else paste0(s, "-", e)
  }
  paste(parts, collapse = ", ")
}

## ---- accessors --------------------------------------------------------------

#' Per-block table from a strain_test result
#'
#' @param x a `strain_test` object.
#' Node table from a strain_test result
#'
#' @param x a `strain_test` object.
#' @return a data.frame with one row per covered node.
#' @export
sb_nodes <- function(x) .build_node_table(x$blocks, x$table, x$contents)

#' @exportS3Method base::as.data.frame
as.data.frame.strain_test <- function(x, ..., component = NULL, flagged = NULL,
                                      cluster = NULL, full = FALSE) {
  tab <- x$table
  if (full) {
    cols <- intersect(c("block", "component", "m", "size", "n_obs_nodes",
                        "rho2", "rho2_mode", "kappa_hat", "p_cert", "BF",
                        "p_spec", "reading", "cluster"), names(tab))
  } else {
    cols <- intersect(c("block", "component", "BF", "rho2", "kappa_hat",
                        "p_spec", "reading"), names(tab))
  }
  out <- tab[, cols, drop = FALSE]
  if (!"BF" %in% names(out)) out$BF <- exp(tab$logBF)
  if (!is.null(component)) out <- out[!is.na(out$component) & out$component == component, , drop = FALSE]
  if (!is.null(flagged)) out <- out[!is.na(tab$flagged) & tab$flagged == flagged, , drop = FALSE]
  if (!is.null(cluster)) out <- out[!is.na(tab$cluster) & tab$cluster == cluster, , drop = FALSE]
  out
}

## ---- print ------------------------------------------------------------------

#' @exportS3Method base::print
print.strain_test <- function(x, ...) {
  tab <- x$table
  n_flagged <- sum(tab$flagged, na.rm = TRUE)
  cl_tab <- .build_cluster_table(tab, x$blocks)
  n_clusters <- nrow(cl_tab)

  ## Header
  cat(sprintf("Strain test: %d blocks, K = %d, %s likelihood\n",
              nrow(tab), length(x$w), x$likelihood))

  ## Per-component summary
  comps <- if (!is.null(tab$component)) unique(tab$component) else NULL
  if (!is.null(comps)) {
    for (comp in comps) {
      idx <- tab$component == comp
      nf <- sum(tab$flagged[idx], na.rm = TRUE)
      nw <- sum(tab$reading[idx] == "weakly informed, not assessed", na.rm = TRUE)
      ni <- sum(idx)
      cat(sprintf("  %s: %d blocks, %d flagged, %d weakly informed\n",
                  comp, ni, nf, nw))
    }
  }

  ## Verdict
  n_weak <- sum(tab$reading == "weakly informed, not assessed", na.rm = TRUE)
  if (n_flagged == 0 && n_weak == 0)
    cat("No strain detected.\n")
  else if (n_flagged == 0)
    cat(sprintf("No strain detected (%d block(s) weakly informed).\n", n_weak))
  else
    cat(sprintf("%d flagged (BF >= %g) in %d cluster(s).\n",
                n_flagged, x$flag_bf, n_clusters))

  ## Top clusters (up to 3)
  if (n_clusters > 0) {
    show <- cl_tab[seq_len(min(3, n_clusters)), , drop = FALSE]
    for (r in seq_len(nrow(show))) {
      cat(sprintf("  cluster %d: nodes %s, BF = %.1f, kappa_hat = %.3f -> refit candidate\n",
                  show$cluster[r], show$nodes[r], show$BF[r], show$kappa_hat[r]))
    }
    if (n_clusters > 3) cat(sprintf("  ... and %d more (see summary)\n", n_clusters - 3))
    cat("Refit candidates: use sb_refit(fit, res). Clusters are chosen after flagging; the refit is model building, not a test.\n")
  }

  if (length(x$skipped)) {
    cat(sprintf("Skipped: %s\n",
                paste(sprintf("%s (%s)", names(x$skipped), x$skipped), collapse = ", ")))
  }

  n_bf_fail <- sum(!tab$bf_ok, na.rm = TRUE)
  if (n_bf_fail > 0) cat(sprintf("BF unavailable in %d block(s).\n", n_bf_fail))

  cat("Use summary() for cluster details, as.data.frame() for block table.\n")
  invisible(x)
}

#' @exportS3Method base::summary
summary.strain_test <- function(object, ...) {
  cl_tab <- object$clusters
  if (!nrow(cl_tab)) {
    cat("No flagged clusters.\n")
  } else {
    show_cols <- intersect(c("cluster", "component", "nodes", "n_blocks",
                             "BF", "rho2", "kappa_hat", "p_cert",
                             "refit_candidate"),
                           names(cl_tab))
    print(cl_tab[, show_cols, drop = FALSE], row.names = FALSE)
  }
  cat("\nReadings:\n")
  cat("  strain                        BF >= flag_bf, good rho2\n")
  cat("  no strain (informed)          BF < flag_bf, good rho2\n")
  cat("  weakly informed, not assessed low rho2 (data can't see this block)\n")
  invisible(object)
}
