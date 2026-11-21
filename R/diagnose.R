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

#' Refit-free diagnostics for every predeclared block
#'
#' @param parts an `sb_parts` object.
#' @param blocks `"auto"` for automatic LGOCV blocks, or a list of predeclared
#'   blocks (integer latent indices; overlap allowed).
#' @param kappa_design predeclared severity of the reciprocal alternative
#'   (default 3, so gamma = phi^2). Must not be tuned after seeing the data.
#' @param pi1 predeclared prior probability of the non-Gaussian component
#'   (default 0.5).
#' @param pivot `"auto"` (conditional when constraints exist, marginal
#'   otherwise), `"marginal"` or `"conditional"`.
#' @param flag_bf Bayes factor threshold for flagging (default 10).
#' @param rho2_floor rho2 threshold below which blocks are weakly informed
#'   and `p_spec` is set to NA (default 0.1).
#' @param R_spec Monte Carlo draws for non-isotropic spectra (Gaussian
#'   likelihood only).
#' @param seed seed for the spectral Monte Carlo (the caller's RNG state is
#'   restored). `NULL` uses the current stream.
#' @param Qprior0 optional prior precision at a data-independent theta0
#'   (passed to [sb_blocks_auto()] when `blocks = "auto"`).
#' @param cover logical; if TRUE and `blocks = "auto"`, keep only blocks
#'   needed to cover all nodes per component.
#' @return an object of class `strain_test` with `table` (per block), `nodes`
#'   (per node), and `clusters` (per cluster).
#' @export
strain_test <- function(parts, blocks = "auto", kappa_design = 3, pi1 = 0.5,
                      pivot = c("auto", "marginal", "conditional"),
                      flag_bf = 10, rho2_floor = 0.1,
                      R_spec = 1e5L, seed = 1L,
                      Qprior0 = NULL, cover = FALSE) {
  stopifnot(inherits(parts, "sb_parts"), pi1 > 0, pi1 < 1)
  pivot <- sb_resolve_pivot(parts, match.arg(pivot))
  spec <- identical(parts$likelihood, "gaussian")

  ## Block source
  block_source <- "user"; skipped <- character(0)
  if (identical(blocks, "auto")) {
    blocks <- sb_blocks_auto(parts, Qprior0 = Qprior0, cover = cover, seed = seed)
    block_source <- "auto"
    skipped <- attr(blocks, "skipped") %||% character(0)
  } else {
    if (!is.list(blocks)) stop("blocks must be 'auto' or a list of integer vectors", call. = FALSE)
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
      p_cert = numeric(0), P_H1 = numeric(0), logBF = numeric(0),
      bf_ok = logical(0), logB_minus = numeric(0), logB_plus = numeric(0),
      D_conflict = numeric(0), n_obs_nodes = integer(0),
      reading = character(0), flagged = logical(0), stringsAsFactors = FALSE)
    empty_nodes <- data.frame(node = integer(0), component = character(0),
      max_BF = numeric(0), max_rho2 = numeric(0), cluster = integer(0),
      stringsAsFactors = FALSE)
    empty_cl <- data.frame(cluster = integer(0), component = character(0),
      n_blocks = integer(0), best_block = integer(0), peak_node = integer(0),
      rho2 = numeric(0), kappa_hat = numeric(0), p_cert = numeric(0),
      BF = numeric(0), stringsAsFactors = FALSE)
    return(structure(list(table = empty_tab, blocks = blocks, pivot = pivot,
      M_node = matrix(NA_real_, 0, K), w = w, likelihood = parts$likelihood,
      kappa_design = kappa_design, gamma = gamma, pi1 = pi1,
      flag_bf = flag_bf, rho2_floor = rho2_floor,
      block_source = block_source, skipped = skipped,
      notes = "no blocks could be built", nodes = empty_nodes,
      clusters = empty_cl), class = "strain_test"))
  }
  G_mc <- if (spec) with_seed(seed, matrix(stats::rchisq(max(lengths(blocks)) * R_spec, 1),
                                        max(lengths(blocks))))
  Mk <- rho2k <- lBm <- lBp <- mina <- matrix(NA_real_, N, K)
  p_spec_mode <- rep(NA_real_, N)
  dims <- integer(N); D_conflict <- rep(NA_real_, N)
  selinv_msg_shown <- FALSE; notes <- character(0)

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
    Si_raw <- sb_selinv(parts$Qpost[[k]], Fsets, MF = MF)
    Si <- if (!is.null(Si_raw)) methods::as(methods::as(Si_raw, "generalMatrix"), "CsparseMatrix")
          else NULL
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
      QVV_mats <- .gather_blocks(tr_Q, blocks, blocks)
      DVV_mats <- .gather_blocks(tr_D, blocks, blocks)
      DFV_mats <- .gather_blocks(tr_D, Fsets, blocks)
      SiFF_mats <- .gather_blocks(tr_Si, Fsets, Fsets)
      DSAt_k <- if (!is.null(parts$kriging)) {
        kr <- parts$kriging[[k]]
        as.matrix(Dg %*% kr$SAt)
      }
      constr_t <- if (!is.null(parts$constr)) t(parts$constr)
    }

    ## Per-block computation
    M_store <- lBF_store <- numeric(N)
    for (i in seq_len(N)) {
      V <- blocks[[i]]
      if (use_identity) {
        QVV <- QVV_mats[[i]]
        Psi <- QVV - DVV_mats[[i]] + base::crossprod(DFV_mats[[i]], SiFF_mats[[i]] %*% DFV_mats[[i]])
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
      M_store[i] <- Mk[i, k]
      lBF_store[i] <- if (is.finite(bf[3])) bf[3] else NA_real_
    }

    ## Safeguard: spot-check identity path against solve path (NOTE only)
    n_check <- getOption("LGMdiag.check_blocks", 10L)
    if (use_identity && n_check > 0L && w[k] > 1e-6) {
      check_idx <- with_seed(42L, sample.int(N, min(n_check, N)))
      max_dM <- max_dlBF <- 0
      for (ci in check_idx) {
        cr_sq <- sb_block_core(parts, blocks[[ci]], k, pivot, need_W = FALSE, gk = gk)
        M_sq <- sb_M_node(cr_sq$a, cr_sq$d)
        bf_sq <- sb_logbf_node(cr_sq$a, cr_sq$d, gamma)
        lBF_sq <- if (is.finite(bf_sq[3])) bf_sq[3] else NA_real_
        max_dM <- max(max_dM, abs(M_store[ci] - M_sq) / max(1, abs(M_sq)))
        if (is.finite(lBF_store[ci]) && is.finite(lBF_sq))
          max_dlBF <- max(max_dlBF, abs(lBF_store[ci] - lBF_sq))
      }
      notes <- c(notes, sprintf(
        "node %d: identity-path check on %d blocks: |dlogBF| <= %.1e, |dM|/|M| <= %.1e",
        k, length(check_idx), max_dlBF, max_dM))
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
  P_H1 <- ifelse(ok, pi1 * BF / ((1 - pi1) + pi1 * BF), NA_real_)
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
    P_H1 = P_H1,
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

  ## Node table
  node_tab <- .build_node_table(blocks, tab, parts)

  ## Cluster table
  cluster_tab <- .build_cluster_table(tab, blocks)

  structure(list(table = tab, blocks = blocks, pivot = pivot, M_node = Mk, w = w,
                 likelihood = parts$likelihood, kappa_design = kappa_design,
                 gamma = gamma, pi1 = pi1,
                 flag_bf = flag_bf, rho2_floor = rho2_floor,
                 block_source = block_source, skipped = skipped, notes = notes,
                 nodes = node_tab, clusters = cluster_tab),
            class = "strain_test")
}

## ---- internal table builders ------------------------------------------------

.build_node_table <- function(blocks, tab, parts) {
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
  if (!is.null(parts$contents)) {
    ct <- parts$contents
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

## ---- classification (deprecated wrapper) ------------------------------------

#' Classify blocks (deprecated; flagging is now built into strain_test)
#'
#' @param obj a `strain_test` object.
#' @param alpha ignored (retained for backwards compatibility).
#' @param evidence_threshold ignored.
#' @return a list with `flagged` (indices of flagged blocks) and `clusters`.
#' @export
sb_classify <- function(obj, alpha = 0.05, evidence_threshold = 0.75) {
  tab <- obj$table
  flagged_idx <- which(tab$flagged)
  flagged_evidence <- flagged_idx
  flagged_spectral <- if (!is.null(tab$p_spec))
    which(tab$p_spec <= alpha & tab$rho2_mode >= obj$rho2_floor) else integer(0)
  list(alpha = alpha, evidence_threshold = evidence_threshold,
       flagged_evidence = flagged_evidence,
       flagged_spectral = flagged_spectral,
       flagged = flagged_idx, clusters = obj$clusters,
       T = sum(tab$M),
       candidates = sort(unique(c(flagged_evidence, flagged_spectral))))
}

## ---- accessors --------------------------------------------------------------

#' Per-block table from a strain_test result
#'
#' @param x a `strain_test` object.
#' @param component optional component tag to filter by.
#' @param flagged optional logical filter.
#' @param cluster optional cluster id to filter by.
#' @return a data.frame.
#' @export
sb_groups <- function(x, component = NULL, flagged = NULL, cluster = NULL) {
  tab <- x$table
  cols <- intersect(c("block", "component", "m", "size", "n_obs_nodes",
                      "rho2", "rho2_mode", "kappa_hat", "p_cert", "BF",
                      "p_spec", "reading", "cluster"), names(tab))
  out <- tab[, cols, drop = FALSE]
  if (!"BF" %in% names(out)) out$BF <- exp(tab$logBF)
  if (!is.null(component)) out <- out[!is.na(out$component) & out$component == component, , drop = FALSE]
  if (!is.null(flagged)) out <- out[!is.na(tab$flagged) & tab$flagged == flagged, , drop = FALSE]
  if (!is.null(cluster)) out <- out[!is.na(tab$cluster) & tab$cluster == cluster, , drop = FALSE]
  out
}

#' Node table from a strain_test result
#'
#' @param x a `strain_test` object.
#' @return a data.frame with one row per covered node.
#' @export
sb_nodes <- function(x) x$nodes

#' Cluster table from a strain_test result
#'
#' @param x a `strain_test` object.
#' @return a data.frame with one row per cluster.
#' @export
sb_clusters_table <- function(x) x$clusters

## ---- print ------------------------------------------------------------------

#' @exportS3Method base::print
print.strain_test <- function(x, ...) {
  tab <- x$table
  n_flagged <- sum(tab$flagged, na.rm = TRUE)
  n_clusters <- nrow(x$clusters)
  n_weak <- sum(x$nodes$max_rho2 < x$rho2_floor, na.rm = TRUE)
  blk_src <- if (x$block_source == "auto") "auto, d = 3" else "user"

  cat(sprintf("strain_test: %s, %s, kappa_design = %g, K = %d, blocks: %s\n",
              x$likelihood, x$pivot, x$kappa_design, length(x$w), blk_src))
  cat(sprintf("%d blocks | %d flagged (BF >= %g), in %d cluster(s) | %d of %d nodes weakly informed (max rho2 < %g)\n",
              nrow(tab), n_flagged, x$flag_bf, n_clusters, n_weak,
              nrow(x$nodes), x$rho2_floor))

  if (length(x$skipped)) {
    cat(sprintf("\nSkipped: %s\n",
                paste(sprintf("%s (%s)", names(x$skipped), x$skipped), collapse = ", ")))
  }

  if (n_clusters > 0) {
    cat("\nClusters:\n")
    print(format(x$clusters, digits = 3), row.names = FALSE)
  } else {
    cat("\nno flagged clusters\n")
  }

  cat("\nNotes:\n")
  cat(" - p_cert is per block; the smallest p_cert is not a p-value after selection\n")
  cat(" - kappa_hat is attenuated by rho2; low rho2 means weakly informed, not Gaussian\n")
  n_bf_fail <- sum(!tab$bf_ok, na.rm = TRUE)
  if (n_bf_fail > 0) cat(sprintf(" - BF unavailable in %d block(s)\n", n_bf_fail))
  if (length(x$notes)) for (nt in x$notes) cat(sprintf(" - %s\n", nt))
  cat(" - full tables: sb_groups(x), sb_nodes(x); plot(x)\n")
  invisible(x)
}

## ---- plot -------------------------------------------------------------------

#' @exportS3Method base::plot
plot.strain_test <- function(x, component = NULL, coords = NULL, ...) {
  node_tab <- x$nodes
  if (!is.null(component))
    node_tab <- node_tab[!is.na(node_tab$component) & node_tab$component == component, , drop = FALSE]
  if (!nrow(node_tab)) { message("no nodes to plot"); return(invisible(x)) }

  log_bf <- log10(pmax(node_tab$max_BF, 1e-2))
  alpha_val <- pmin(pmax(node_tab$max_rho2, 0), 1)

  if (!is.null(coords)) {
    if (!is.matrix(coords) || ncol(coords) < 2)
      stop("coords must be an n x 2 matrix", call. = FALSE)
    xy <- coords[node_tab$node, 1:2]
    col_ramp <- grDevices::colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))
    brk <- seq(min(log_bf), max(log_bf), length.out = 101)
    col_idx <- findInterval(log_bf, brk, all.inside = TRUE)
    cols <- col_ramp(100)[col_idx]
    graphics::plot(xy[, 1], xy[, 2], col = grDevices::adjustcolor(cols, alpha_val),
                   pch = 16, xlab = "coord 1", ylab = "coord 2",
                   main = "log10(max BF) by node", ...)
  } else {
    comps <- if (!is.null(node_tab$component)) unique(node_tab$component[!is.na(node_tab$component)])
             else "all"
    n_panels <- length(comps)
    if (n_panels > 1) {
      nr <- ceiling(sqrt(n_panels)); nc <- ceiling(n_panels / nr)
      old_par <- graphics::par(mfrow = c(nr, nc))
      on.exit(graphics::par(old_par))
    }
    for (comp in comps) {
      sub <- if (comp == "all") node_tab
             else node_tab[!is.na(node_tab$component) & node_tab$component == comp, , drop = FALSE]
      lbf <- log10(pmax(sub$max_BF, 1e-2))
      alph <- pmin(pmax(sub$max_rho2, 0), 1)
      cols <- grDevices::adjustcolor("steelblue", alph)
      graphics::plot(sub$node, lbf, col = cols, pch = 16,
                     xlab = "node index", ylab = "log10(max BF)",
                     main = comp, ...)
      graphics::abline(h = log10(x$flag_bf), lty = 2, col = "grey40")
      ## shade flagged clusters
      cl_tab <- x$clusters
      if (nrow(cl_tab) && !is.null(cl_tab$component)) {
        cl_sub <- cl_tab[!is.na(cl_tab$component) & cl_tab$component == comp, , drop = FALSE]
        for (r in seq_len(nrow(cl_sub))) {
          cl_nodes <- sub$node[!is.na(sub$cluster) & sub$cluster == cl_sub$cluster[r]]
          if (length(cl_nodes))
            graphics::rect(min(cl_nodes) - 0.5, graphics::par("usr")[3],
                           max(cl_nodes) + 0.5, graphics::par("usr")[4],
                           col = grDevices::adjustcolor("red", 0.1), border = NA)
        }
      }
    }
  }
  invisible(x)
}
