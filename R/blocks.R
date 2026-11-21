## blocks.R -- predeclared block families.
## Blocks are fixed from model geometry before the data are seen; blocks
## chosen after looking at the data carry no calibration.

#' Neighbour lists of the graph of Q.
#' @noRd
sb_adjacency <- function(Q) {
  Qs <- methods::as(methods::as(Matrix::drop0(Q), "generalMatrix"), "TsparseMatrix")
  split(Qs@j + 1L, factor(Qs@i + 1L, levels = seq_len(nrow(Q))))
}

#' Markov blanket of V: neighbours outside V.
#' @noRd
sb_boundary <- function(adj, V) setdiff(unique(unlist(adj[V], use.names = FALSE)), V)

#' Contiguous windows of an index vector
#'
#' Leftover tail nodes are merged into the last window.
#' @param idx latent indices in their natural order (time, 1-d space).
#' @param width window size.
#' @param step step between windows; `step < width` gives overlapping windows.
#' @return a list of integer vectors.
#' @export
sb_blocks_windows <- function(idx, width, step = width) {
  starts <- seq(1L, length(idx) - width + 1L, by = step)
  blocks <- lapply(starts, function(s) as.integer(idx[s:(s + width - 1L)]))
  if (length(blocks) && max(unlist(blocks)) < max(idx)) {
    tail_idx <- idx[seq(max(unlist(blocks)) - min(idx) + 2L, length(idx))]
    blocks[[length(blocks)]] <- as.integer(sort(unique(c(blocks[[length(blocks)]], tail_idx))))
  }
  blocks
}

#' Connected blocks grown greedily on the graph of Q
#'
#' @param Q a prior precision (its sparsity pattern defines the graph).
#' @param target_size block size to aim for.
#' @param idx optional subset of indices to partition (e.g. one component).
#' @return a list of disjoint integer vectors covering `idx`.
#' @export
sb_blocks_from_graph <- function(Q, target_size = 5L, idx = seq_len(nrow(Q))) {
  adj <- sb_adjacency(Q)
  free <- rep(FALSE, nrow(Q)); free[idx] <- TRUE
  blocks <- list()
  for (seed in idx) {
    if (!free[seed]) next
    blk <- frontier <- seed; free[seed] <- FALSE
    while (length(blk) < target_size && length(frontier)) {
      nb <- unique(unlist(adj[frontier], use.names = FALSE))
      nb <- nb[free[nb]]
      if (!length(nb)) break
      take <- nb[seq_len(min(length(nb), target_size - length(blk)))]
      blk <- c(blk, take); free[take] <- FALSE; frontier <- take
    }
    blocks[[length(blocks) + 1L]] <- sort(blk)
  }
  blocks
}

#' Validate a block family
#'
#' Checks index range, size, admissibility at every hyperparameter node
#' (conditional pivot), that no block straddles two latent components or
#' equals a whole component, and that each block has at least one free
#' direction under constraints.
#' @param blocks list of blocks.
#' @param parts an `sb_parts` object.
#' @param max_size largest allowed block.
#' @return `list(ok, problems, notes)`.
#' @export
sb_validate_blocks <- function(blocks, parts, max_size = 50L) {
  n <- parts$n
  all_idx <- unlist(blocks); problems <- notes <- character(0)
  if (any(all_idx < 1 | all_idx > n))
    problems <- c(problems, "block indices out of range")
  if (anyDuplicated(all_idx))
    notes <- c(notes, "blocks overlap (allowed for diagnosis; merged in the extension)")
  if (any(lengths(blocks) > max_size))
    problems <- c(problems, sprintf("%d block(s) exceed max_size = %d",
                                    sum(lengths(blocks) > max_size), max_size))
  ds <- vapply(blocks, function(V) length(V) - sb_constr_rank(parts$constr, V), 1L)
  if (any(ds < 1L))
    problems <- c(problems, sprintf("block(s) %s have d < 1 (no free direction)",
                                    paste(which(ds < 1L), collapse = ", ")))
  notes <- c(notes, sprintf("d per block: %s", paste(ds, collapse = ", ")))
  if (!is.null(parts$contents)) {
    comp <- sb_block_component(parts, blocks)
    if (any(comp == "SPANS-COMPONENTS"))
      problems <- c(problems, sprintf("%d block(s) straddle two latent components",
                                      sum(comp == "SPANS-COMPONENTS")))
    ct <- parts$contents
    for (i in seq_along(blocks)) {
      for (j in seq_along(ct$tag)) {
        comp_idx <- seq.int(ct$start[j], length.out = ct$length[j])
        if (setequal(blocks[[i]], comp_idx))
          problems <- c(problems, sprintf(
            "block %d equals whole component '%s'; its scale hyperparameter absorbs the signal",
            i, ct$tag[j]))
      }
    }
  }
  if (!isTRUE(.lgmdiag_env$block_msg_shown)) {
    message("user-supplied blocks must be chosen without looking at y")
    .lgmdiag_env$block_msg_shown <- TRUE
  }
  list(ok = !length(problems), problems = problems, notes = notes)
}

#' Merge blocks that overlap or are adjacent (Q_{V1 V2} != 0) into their
#' unions. Required by the extension: the product of tilts is only a proper
#' Gaussian for non-adjacent blocks.
#' @noRd
sb_merge_adjacent <- function(blocks, Q) {
  L <- length(blocks); if (L <= 1) return(blocks)
  comp <- seq_len(L)
  for (i in 1:(L - 1)) for (j in (i + 1):L) {
    Vi <- blocks[[i]]; Vj <- blocks[[j]]
    if (length(intersect(Vi, Vj)) || any(as.matrix(Q[Vi, Vj, drop = FALSE]) != 0))
      comp[comp == comp[j]] <- comp[i]
  }
  unname(lapply(split(blocks, comp), function(bl) sort(unique(unlist(bl)))))
}

## ---- latent components (needs parts$contents, set by sb_from_inla) -------

#' Latent indices of one model component
#' @param parts an `sb_parts` object built by [sb_from_inla()].
#' @param tag component name as in the INLA formula.
#' @export
sb_component_index <- function(parts, tag) {
  ct <- parts$contents
  if (is.null(ct)) stop("this sb_parts object carries no component information", call. = FALSE)
  i <- match(tag, ct$tag)
  if (is.na(i)) stop("no component '", tag, "'; available: ", paste(ct$tag, collapse = ", "),
                     call. = FALSE)
  seq.int(ct$start[i], length.out = ct$length[i])
}

#' Automatic blocks inside one model component
#'
#' Calls [sb_blocks_lgocv()] to build correlation-based blocks.
#' @inheritParams sb_blocks_lgocv
#' @export
sb_blocks_component <- function(parts, tag, d_target = 3L, theta0 = NULL, seed = 1L) {
  sb_blocks_lgocv(parts, tag, theta0 = theta0, d_target = d_target, seed = seed)
}

#' Automatic LGOCV blocks for every latent component
#'
#' Loops over all components in `parts$contents`, skipping predictors, fixed
#' effects (length 1), and components too short for `d_target`. Each component
#' gets correlation-based blocks via [sb_blocks_lgocv()].
#'
#' @param parts an `sb_parts` object with `contents`.
#' @param d_target minimum free directions per block (default 3).
#' @param Qprior0 optional prior precision at a data-independent theta0.
#' @param seed RNG seed for the iid shortcut.
#' @param cover if TRUE, per component keep only blocks needed to cover all nodes.
#' @return a list of integer vectors with attributes `component` (tag per block),
#'   `centres`, `info`, `theta_source`, `seed`.
#' @export
sb_blocks_auto <- function(parts, d_target = 3L, Qprior0 = NULL, seed = 1L,
                           cover = FALSE) {
  ct <- parts$contents
  if (is.null(ct)) stop("parts$contents is NULL; set it or supply blocks manually", call. = FALSE)
  skip <- ct$tag %in% c("Predictor", "APredictor")
  skip <- skip | ct$length < (d_target + 1L) | ct$length <= 1L
  skipped <- character(0)
  for (j in seq_along(ct$tag)) {
    tag <- ct$tag[j]
    if (tag %in% c("Predictor", "APredictor")) {
      skipped[tag] <- "predictor"
    } else if (ct$length[j] <= 1L) {
      skipped[tag] <- "single node"
    } else if (ct$length[j] < d_target + 1L) {
      skipped[tag] <- paste0("too short (", ct$length[j], " nodes)")
    }
  }
  all_blocks <- list(); all_comp <- character(0)
  all_centres <- list(); all_info <- list(); all_tsrc <- character(0)
  for (j in which(!skip)) {
    tag <- ct$tag[j]
    bl <- tryCatch(
      sb_blocks_lgocv(parts, tag, d_target = d_target, seed = seed, Qprior0 = Qprior0),
      error = function(e) {
        skipped[tag] <<- conditionMessage(e)
        message("sb_blocks_auto: skipping '", tag, "': ", conditionMessage(e))
        NULL
      })
    if (is.null(bl)) next
    if (cover) {
      idx <- sb_component_index(parts, tag)
      covered <- logical(length(idx))
      keep <- logical(length(bl))
      for (bi in seq_along(bl)) {
        local_idx <- match(bl[[bi]], idx)
        if (any(!covered[local_idx])) {
          keep[bi] <- TRUE
          covered[local_idx] <- TRUE
        }
        if (all(covered)) break
      }
      bl_info <- attr(bl, "info")
      bl_centres <- attr(bl, "centres")
      bl <- bl[keep]
      if (!is.null(bl_info)) bl_info <- bl_info[keep, , drop = FALSE]
      if (!is.null(bl_centres)) bl_centres <- bl_centres[keep]
    } else {
      bl_info <- attr(bl, "info")
      bl_centres <- attr(bl, "centres")
    }
    tsrc <- if (!is.null(Qprior0)) "Qprior0" else "scale-only"
    all_blocks <- c(all_blocks, bl)
    all_comp <- c(all_comp, rep(tag, length(bl)))
    all_centres <- c(all_centres, if (!is.null(bl_centres)) bl_centres else vector("list", length(bl)))
    all_info <- c(all_info, if (!is.null(bl_info))
      lapply(seq_len(nrow(bl_info)), function(r) bl_info[r, ]) else vector("list", length(bl)))
    all_tsrc <- c(all_tsrc, rep(tsrc, length(bl)))
  }
  if (!length(all_blocks)) {
    return(structure(list(), component = character(0), centres = list(),
                     info = data.frame(m = integer(0), rank_C = integer(0), d = integer(0)),
                     theta_source = character(0), seed = seed, skipped = skipped))
  }
  info <- do.call(rbind, lapply(all_info, as.data.frame))
  structure(all_blocks, component = all_comp, centres = all_centres,
            info = info, theta_source = all_tsrc, seed = seed,
            skipped = skipped)
}

#' @noRd
sb_block_component <- function(parts, blocks) {
  ct <- parts$contents; ends <- ct$start + ct$length - 1L
  vapply(blocks, function(V) {
    hit <- which(vapply(seq_along(ct$tag), function(i) all(V >= ct$start[i] & V <= ends[i]), TRUE))
    if (length(hit) == 1L) ct$tag[hit] else "SPANS-COMPONENTS"
  }, "")
}

## ---- correlation-based block builder (LGOCV) --------------------------------

.lgmdiag_env <- new.env(parent = emptyenv())

#' Rank of the constraint matrix restricted to block V.
#' @noRd
sb_constr_rank <- function(constr, V) {
  if (is.null(constr) || !length(V)) return(0L)
  CV <- constr[, V, drop = FALSE]
  if (all(CV == 0)) return(0L)
  qr(t(as.matrix(CV)), tol = 1e-10)$rank
}

#' Check whether Q2 and Q1 share the same correlation structure.
#' TRUE when off-diag(Q2) = r * off-diag(Q1) for a scalar r and
#' diag(Q2) - r * diag(Q1) is constant (the tau*R + c*I pattern).
#' @noRd
sb_is_scale_only <- function(Q1, Q2) {
  d1 <- Matrix::diag(Q1); d2 <- Matrix::diag(Q2)
  O1 <- Q1; Matrix::diag(O1) <- 0; O1 <- Matrix::drop0(O1)
  O2 <- Q2; Matrix::diag(O2) <- 0; O2 <- Matrix::drop0(O2)
  max_off1 <- if (length(O1@x)) max(abs(O1@x)) else 0
  max_off2 <- if (length(O2@x)) max(abs(O2@x)) else 0
  if (max_off1 < 1e-15 && max_off2 < 1e-15) return(TRUE)
  if (max_off1 < 1e-15 || max_off2 < 1e-15) return(FALSE)
  O1g <- methods::as(methods::as(O1, "generalMatrix"), "TsparseMatrix")
  ip <- which.max(abs(O1g@x))
  r <- as.numeric(O2[O1g@i[ip] + 1L, O1g@j[ip] + 1L]) / O1g@x[ip]
  Resid <- O1 * r - O2
  if (length(Resid@x) && max(abs(Resid@x)) >= 1e-8 * max_off2) return(FALSE)
  diag_resid <- d2 - r * d1
  max_d2 <- max(abs(d2))
  if (max_d2 < 1e-15) return(FALSE)
  diff(range(diag_resid)) < 1e-8 * max_d2
}

#' Get the component's prior precision at a data-independent theta.
#' @param Qprior0 optional prior precision for the whole latent field at a
#'   data-independent theta0 (from [sb_Qprior_at_theta0()]).
#' @noRd
sb_lgocv_Q <- function(parts, idx, theta0, Qprior0 = NULL) {
  if (!is.null(Qprior0)) return(Qprior0[idx, idx, drop = FALSE])
  Q1 <- parts$Qprior[[1]][idx, idx, drop = FALSE]
  if (parts$K >= 2L) {
    Q2 <- parts$Qprior[[2]][idx, idx, drop = FALSE]
    if (sb_is_scale_only(Q1, Q2)) return(Q1)
  } else if (parts$K == 1L) {
    stop("only one hyperparameter node: cannot verify scale-only; supply Qprior0 or user blocks",
         call. = FALSE)
  }
  if (!is.null(theta0))
    stop("theta0 is accepted but construction of Q(theta0) from parts alone ",
         "is not yet implemented. For scale-only models theta0 is not needed.",
         call. = FALSE)
  stop("component is not scale-only; supply Qprior0 (see sb_Qprior_at_theta0()) or user blocks",
       call. = FALSE)
}

#' 2-hop neighbourhood sets for each node of a sparse matrix.
#' @noRd
sb_2hop_sets <- function(Q_comp) {
  Q2 <- Q_comp %*% Q_comp
  Q2t <- methods::as(methods::as(Matrix::drop0(Q2), "generalMatrix"), "TsparseMatrix")
  split(Q2t@j + 1L, factor(Q2t@i + 1L, levels = seq_len(nrow(Q_comp))))
}

#' Prior correlation matrix (or row function) for the component.
#' For n <= 2000: dense matrix (reference). For large n with INLA: 2-hop
#' selected inverse. Without INLA: per-column solves (slow).
#' @noRd
sb_lgocv_corr <- function(Q_comp, constr_comp) {
  n <- nrow(Q_comp)
  sig <- new.env(parent = emptyenv()); sig$intrinsic <- FALSE
  chol_Q <- withCallingHandlers(
    tryCatch(Matrix::Cholesky(Q_comp, LDL = FALSE, super = NA),
             error = function(e) { sig$intrinsic <- TRUE; NULL }),
    warning = function(w) {
      if (grepl("not positive definite", conditionMessage(w))) {
        sig$intrinsic <- TRUE; invokeRestart("muffleWarning")
      }
    })
  intrinsic <- sig$intrinsic
  if (intrinsic) {
    eps <- 1e-8 * mean(Matrix::diag(Q_comp))
    Q_reg <- Q_comp + Matrix::Diagonal(n, eps)
    chol_Q <- Matrix::Cholesky(Q_reg, LDL = FALSE, super = NA)
  }
  kr <- NULL
  if (intrinsic && !is.null(constr_comp) && any(constr_comp != 0)) {
    Ct <- t(as.matrix(constr_comp))
    SCt <- as.matrix(Matrix::solve(chol_Q, Ct))
    kr <- list(SCt = SCt, CSCt_inv = solve(crossprod(Ct, SCt)),
               constr = constr_comp)
  }
  corr_col <- function(i) {
    e_i <- Matrix::sparseVector(x = 1, i = i, length = n)
    sigma_i <- as.numeric(Matrix::solve(chol_Q, e_i))
    if (!is.null(kr))
      sigma_i <- sigma_i - as.numeric(kr$SCt %*%
        (kr$CSCt_inv %*% (kr$constr %*% sigma_i)))
    sigma_i
  }
  ## Dense path: exact reference, used for small n and in tests.
  if (n <= 2000L) {
    Sigma <- sapply(seq_len(n), corr_col)
    d_sqrt <- sqrt(pmax(diag(Sigma), 0))
    d_sqrt[d_sqrt < 1e-15] <- 1
    return(Sigma / outer(d_sqrt, d_sqrt))
  }
  ## Large n: try inla.qinv on the 2-hop pattern.
  if (requireNamespace("INLA", quietly = TRUE)) {
    Q_prec <- if (intrinsic) Q_reg else Q_comp
    hop2 <- sb_2hop_sets(Q_comp)
    Si <- sb_selinv(Q_prec, hop2)
    if (!is.null(Si)) {
      sig_diag <- Matrix::diag(Si)
      H <- NULL
      if (!is.null(kr)) {
        H <- kr$SCt %*% kr$CSCt_inv
        sig_diag <- sig_diag - rowSums(H * kr$SCt)
      }
      sig_diag <- pmax(sig_diag, 0)
      sig_diag[sig_diag < 1e-15] <- 1
      return(function(i, candidates = NULL) {
        if (is.null(candidates)) candidates <- seq_len(n)
        si <- as.numeric(Si[candidates, i])
        if (!is.null(H))
          si <- si - as.numeric(kr$SCt[candidates, , drop = FALSE] %*%
                                  (kr$CSCt_inv %*% kr$SCt[i, , drop = FALSE]))
        si / sqrt(max(sig_diag[i], 0) * sig_diag[candidates])
      })
    }
  }
  ## Fallback: per-column solves (slow for large n).
  sigma_diag <- vapply(seq_len(n), function(i) corr_col(i)[i], numeric(1))
  sigma_diag <- pmax(sigma_diag, 0)
  sigma_diag[sigma_diag < 1e-15] <- 1
  function(i, candidates = NULL) {
    sigma_i <- corr_col(i)
    if (is.null(candidates)) candidates <- seq_len(n)
    sigma_i[candidates] / sqrt(max(sigma_i[i], 0) * sigma_diag[candidates])
  }
}

#' Grow one LGOCV block centred at node i.
#' @param candidates_i integer vector of candidate nodes (2-hop neighbours of i).
#' @return list(V, info) or list(NULL, NULL) if the node has no group.
#' @noRd
sb_grow_one <- function(i, r_i, Q_comp, constr_comp, d_target, n_comp,
                        candidates_i = NULL) {
  if (is.null(candidates_i)) candidates_i <- setdiff(seq_len(n_comp), i)
  others <- intersect(candidates_i, seq_len(n_comp))
  others <- setdiff(others, i)
  if (!length(others)) return(list(V = NULL, info = NULL))
  r_abs <- abs(r_i[others])
  ord_idx <- order(r_abs, decreasing = TRUE)
  ord <- others[ord_idx]
  r_abs_sorted <- r_abs[ord_idx]
  V <- i; pos <- 1L
  while (pos <= length(ord)) {
    tie_val <- r_abs_sorted[pos]; tie_end <- pos
    while (tie_end < length(ord) && abs(r_abs_sorted[tie_end + 1L] - tie_val) < 1e-10)
      tie_end <- tie_end + 1L
    V_new <- sort(c(V, ord[pos:tie_end]))
    if (length(V_new) >= n_comp) return(list(V = NULL, info = NULL))
    rc <- sb_constr_rank(constr_comp, V_new)
    d <- length(V_new) - rc
    if (d >= d_target) {
      ok <- tryCatch({
        sb_pivot_map(Q_comp[V_new, V_new, drop = FALSE], V_new,
                     constr_comp, "conditional")
        TRUE
      }, error = function(e) FALSE)
      if (ok) return(list(V = V_new,
                          info = list(m = length(V_new), rank_C = rc, d = d)))
    }
    V <- V_new; pos <- tie_end + 1L
  }
  list(V = NULL, info = NULL)
}

#' Random partition of an iid component into blocks of size 3.
#' @noRd
sb_iid_partition <- function(idx, seed) {
  n <- length(idx)
  perm <- with_seed(seed, sample.int(n))
  n_blocks <- ceiling(n / 3L)
  grp <- rep(seq_len(n_blocks), each = 3L)[seq_len(n)]
  blocks <- unname(split(idx[perm], grp))
  if (length(blocks) > 1L && length(blocks[[length(blocks)]]) < 3L) {
    blocks[[length(blocks) - 1L]] <- sort(c(blocks[[length(blocks) - 1L]],
                                             blocks[[length(blocks)]]))
    blocks <- blocks[-length(blocks)]
  }
  lapply(blocks, sort)
}

#' Correlation-based blocks for one latent component (LGOCV)
#'
#' For each node, grows a block by adding the most correlated nodes (under
#' the prior) until the block has at least `d_target` free directions and
#' an admissible conditional pivot. Duplicate blocks are removed.
#'
#' @param parts an `sb_parts` object.
#' @param tag component name (e.g. `"spatial"`).
#' @param theta0 hyperparameter value at which to evaluate the prior precision.
#'   `NULL` (default) uses the stored configs; this is safe for scale-only
#'   models where the correlation structure does not depend on theta.
#' @param d_target minimum number of free directions (default 3).
#' @param seed RNG seed for the iid shortcut (default 1).
#' @param Qprior0 optional prior precision at a data-independent theta0.
#' @return a list of integer vectors (global latent indices). Attributes
#'   `theta0`, `seed`, `info` (a data frame with `m`, `rank_C`, `d`
#'   per block) and `centres` are attached.
#' @export
sb_blocks_lgocv <- function(parts, tag, theta0 = NULL, d_target = 3L, seed = 1L,
                            Qprior0 = NULL) {
  idx <- sb_component_index(parts, tag)
  n_comp <- length(idx)
  Q_comp <- sb_lgocv_Q(parts, idx, theta0, Qprior0)
  Q_off <- Q_comp; Matrix::diag(Q_off) <- 0
  Q_off <- Matrix::drop0(Q_off, tol = 1e-12 * max(abs(Matrix::diag(Q_comp))))
  if (!length(Q_off@x)) {
    blocks <- sb_iid_partition(idx, seed)
    info <- data.frame(m = lengths(blocks), rank_C = 0L, d = lengths(blocks))
    return(structure(blocks, theta0 = theta0, seed = seed, info = info))
  }
  constr_comp <- if (!is.null(parts$constr)) parts$constr[, idx, drop = FALSE] else NULL
  corr <- sb_lgocv_corr(Q_comp, constr_comp)
  hop2 <- sb_2hop_sets(Q_comp)
  raw <- vector("list", n_comp); raw_info <- vector("list", n_comp)
  Q3 <- NULL
  for (i in seq_len(n_comp)) {
    cands <- hop2[[i]]
    if (is.matrix(corr)) {
      r_i <- corr[i, ]
    } else {
      r_full <- numeric(n_comp)
      r_full[cands] <- corr(i, cands)
      r_full[i] <- 1
      r_i <- r_full
    }
    res <- sb_grow_one(i, r_i, Q_comp, constr_comp, d_target, n_comp, cands)
    if (is.null(res$V)) {
      if (is.null(Q3)) Q3 <- Q_comp %*% Q_comp %*% Q_comp
      hop3_i <- which(as.numeric(Q3[, i]) != 0)
      if (is.function(corr)) {
        r3 <- numeric(n_comp)
        r3[hop3_i] <- corr(i, hop3_i)
        r3[i] <- 1
        r_i <- r3
      }
      res <- sb_grow_one(i, r_i, Q_comp, constr_comp, d_target, n_comp, hop3_i)
    }
    raw[[i]] <- res$V; raw_info[[i]] <- res$info
  }
  valid <- !vapply(raw, is.null, TRUE)
  if (!any(valid))
    stop("no admissible block found for component '", tag, "'", call. = FALSE)
  raw <- raw[valid]; raw_info <- raw_info[valid]
  centres <- which(valid)
  keys <- vapply(raw, function(v) paste(v, collapse = ","), "")
  uidx <- !duplicated(keys)
  blocks <- lapply(raw[uidx], function(v_local) idx[v_local])
  info_list <- raw_info[uidx]
  unique_keys <- keys[uidx]
  block_centres <- lapply(unique_keys, function(k) idx[centres[keys == k]])
  info <- data.frame(
    m = vapply(info_list, `[[`, 1L, "m"),
    rank_C = vapply(info_list, `[[`, 0L, "rank_C"),
    d = vapply(info_list, `[[`, 1L, "d"))
  structure(blocks, theta0 = theta0, seed = seed, info = info,
            centres = block_centres)
}

## ---- post-diagnosis utilities -----------------------------------------------

#' Connected components of flagged blocks
#'
#' Two flagged blocks are linked if they share a node. Returns a cluster id
#' per flagged block.
#'
#' @param blocks list of blocks (all blocks, not only flagged).
#' @param flagged integer indices of flagged blocks.
#' @return integer vector of cluster ids, one per flagged block.
#' @export
sb_clusters <- function(blocks, flagged) {
  L <- length(flagged)
  if (L <= 1L) return(seq_len(L))
  parent <- seq_len(L)
  find <- function(x) {
    r <- x
    while (parent[r] != r) r <- parent[r]
    while (x != r) { nx <- parent[x]; parent[x] <<- r; x <- nx }
    r
  }
  max_node <- max(unlist(blocks[flagged]))
  owner <- integer(max_node)
  for (fi in seq_len(L)) {
    for (v in blocks[[flagged[fi]]]) {
      if (owner[v] > 0L) {
        ra <- find(fi); rb <- find(owner[v])
        if (ra != rb) parent[ra] <- rb
      } else {
        owner[v] <- fi
      }
    }
  }
  as.integer(factor(vapply(seq_len(L), find, 1L)))
}

#' Maximum Bayes factor per latent node
#'
#' For each latent node, the maximum BF over the blocks that contain it.
#' Nodes not in any block get `NA`.
#'
#' @param blocks list of blocks.
#' @param bf numeric vector of Bayes factors, one per block.
#' @param n total number of latent nodes.
#' @return numeric vector of length `n`.
#' @export
sb_node_max_bf <- function(blocks, bf, n) {
  out <- rep(NA_real_, n)
  for (i in seq_along(blocks)) {
    idx <- blocks[[i]]
    out[idx] <- pmax(out[idx], bf[i], na.rm = TRUE)
  }
  out
}
