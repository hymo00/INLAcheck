## blocks.R -- automatic and user-supplied block families.
## Blocks are grown from each seed's most correlated 2-hop neighbours
## under the prior at the modal theta. Half-overlap stride; linear time.

#' Neighbour lists of the graph of Q.
#' @noRd
sb_adjacency <- function(Q) {
  Qs <- methods::as(methods::as(Matrix::drop0(Q), "generalMatrix"), "TsparseMatrix")
  split(Qs@j + 1L, factor(Qs@i + 1L, levels = seq_len(nrow(Q))))
}

#' Extract the V-by-V submatrix of Q from CSC slots, returning a dense m x m matrix.
#' Q must be a dgCMatrix (general, not symmetric) so all entries are stored.
#' @noRd
.extract_QVV <- function(Q, V) {
  p <- Q@p; ii <- Q@i; xx <- Q@x
  m <- length(V)
  out <- matrix(0, m, m)
  map <- integer(nrow(Q))
  map[V] <- seq_len(m)
  for (jj in seq_len(m)) {
    col <- V[jj]
    start <- p[col] + 1L
    end <- p[col + 1L]
    if (end < start) next
    rows <- ii[start:end] + 1L
    vals <- xx[start:end]
    hit <- map[rows]
    sel <- hit > 0L
    if (any(sel)) out[hit[sel], jj] <- vals[sel]
  }
  out
}

#' Connected components via BFS on a sparse matrix (pre-allocated queue).
#' @noRd
.graph_components <- function(Q) {
  Qg <- methods::as(methods::as(Q, "generalMatrix"), "CsparseMatrix")
  p <- Qg@p; ii <- Qg@i
  n <- nrow(Q)
  comp <- integer(n)
  queue <- integer(n)
  cid <- 0L
  for (s in seq_len(n)) {
    if (comp[s] > 0L) next
    cid <- cid + 1L
    comp[s] <- cid
    queue[1L] <- s; head <- 1L; tail <- 1L
    while (head <= tail) {
      u <- queue[head]; head <- head + 1L
      start <- p[u] + 1L; end <- p[u + 1L]
      if (end >= start) {
        nbrs <- ii[start:end] + 1L
        for (v in nbrs) {
          if (comp[v] == 0L) {
            comp[v] <- cid; tail <- tail + 1L; queue[tail] <- v
          }
        }
      }
    }
  }
  list(id = comp, n_comp = cid, sizes = tabulate(comp, cid))
}

#' Markov blanket of V: neighbours outside V.
#' @noRd
sb_boundary <- function(adj, V) setdiff(unique(unlist(adj[V], use.names = FALSE)), V)

#' Validate a block family.
#'
#' Checks index range, size, admissibility at every hyperparameter node
#' (conditional pivot)
#' @noRd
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
  ds <- .block_free_dim(blocks, parts$constr)
  if (any(ds < 1L))
    problems <- c(problems, sprintf("block(s) %s have d < 1 (no free direction)",
                                    paste(which(ds < 1L), collapse = ", ")))
  if (length(ds))
    notes <- c(notes, sprintf("d per block: %s-%s", min(ds), max(ds)))
  if (!is.null(parts$contents)) {
    comp <- sb_block_component(parts, blocks)
    if (any(comp == "SPANS-COMPONENTS"))
      problems <- c(problems, sprintf("%d block(s) straddle two latent components",
                                      sum(comp == "SPANS-COMPONENTS")))
    ct <- parts$contents
    bl_sizes <- lengths(blocks)
    for (j in seq_along(ct$tag)) {
      cand <- which(bl_sizes == ct$length[j])
      if (!length(cand)) next
      comp_idx <- seq.int(ct$start[j], length.out = ct$length[j])
      for (i in cand) {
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

## ---- latent components (needs parts$contents, set by inla.check.parts) -------

#' Latent indices of a model component
#'
#' Returns the integer positions in the latent field \eqn{x} that belong
#' to the component named `tag`.
#'
#' @param parts An `sb_parts` object with `contents` (from
#'   [inla.check.parts()] or [inla.check.parts.manual()]).
#' @param tag Character. Component name as it appears in the INLA formula
#'   (e.g. `"idx"`, `"region"`, `"(Intercept)"`).
#' @return An integer vector of latent-field positions.
#' @seealso [inla.check.parts()], [inla.check.parts.manual()]
#' @export
inla.check.index <- function(parts, tag) {
  ct <- parts$contents
  if (is.null(ct)) stop("this sb_parts object carries no component information", call. = FALSE)
  i <- match(tag, ct$tag)
  if (is.na(i)) stop("no component '", tag, "'; available: ", paste(ct$tag, collapse = ", "),
                     call. = FALSE)
  seq.int(ct$start[i], length.out = ct$length[i])
}

#' @noRd
sb_block_component <- function(parts, blocks) {
  ## Components are contiguous index ranges: a block lies in component i
  ## iff min(V) and max(V) both lie in [start_i, end_i]. Vectorised over blocks.
  ct <- parts$contents; ends <- ct$start + ct$length - 1L
  if (!length(blocks)) return(character(0))
  bid <- rep.int(seq_along(blocks), lengths(blocks)); v <- unlist(blocks, use.names = FALSE)
  lo <- vapply(split(v, bid), min, 1); hi <- vapply(split(v, bid), max, 1)
  out <- rep("SPANS-COMPONENTS", length(blocks))
  hits <- vapply(seq_along(lo), function(b) {
    h <- which(lo[b] >= ct$start & hi[b] <= ends); if (length(h) == 1L) h else NA_integer_ }, 1L)
  out[!is.na(hits)] <- ct$tag[hits[!is.na(hits)]]
  out
}

## ---- correlation-based block builder (LGOCV) --------------------------------

.lgmdiag_env <- new.env(parent = emptyenv())

#' Free dimension (d = |V| - constr_rank) for each block, vectorised.
#' @noRd
.block_free_dim <- function(blocks, constr) {
  sz <- lengths(blocks)
  if (is.null(constr)) return(sz)
  r <- nrow(constr)
  if (r == 1L) {
    cv <- as.numeric(constr)
    ranks <- vapply(blocks, function(V) as.integer(any(cv[V] != 0)), 1L)
    return(sz - ranks)
  }
  cmat <- as.matrix(constr)
  vapply(blocks, function(V) {
    CV <- cmat[, V, drop = FALSE]
    if (all(CV == 0)) length(V) else length(V) - qr(t(CV), tol = 1e-10)$rank
  }, 1L)
}

#' Rank of the constraint matrix restricted to block V.
#' @noRd
sb_constr_rank <- function(constr, V) {
  if (is.null(constr) || !length(V)) return(0L)
  CV <- constr[, V, drop = FALSE]
  if (all(CV == 0)) return(0L)
  qr(t(as.matrix(CV)), tol = 1e-10)$rank
}

#' Prior precision at the modal theta for one component.
#' @noRd
sb_lgocv_Q <- function(parts, idx) {
  kmode <- which.max(parts$w)
  parts$Qprior[[kmode]][idx, idx, drop = FALSE]
}

#' 2-hop neighbourhood sets for each node of a sparse matrix.
#' @noRd
sb_2hop_sets <- function(Q_comp) {
  Q2 <- Q_comp %*% Q_comp
  Q2t <- methods::as(methods::as(Matrix::drop0(Q2), "generalMatrix"), "TsparseMatrix")
  split(Q2t@j + 1L, factor(Q2t@i + 1L, levels = seq_len(nrow(Q_comp))))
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

#' Correlation-based blocks for one latent component (LGOCV).
#' @noRd
sb_blocks_lgocv <- function(parts, tag, d_target = 3L, seed = 1L,
                            source = "prior") {
  idx <- inla.check.index(parts, tag)
  n_comp <- length(idx)
  Q_comp <- sb_lgocv_Q(parts, idx)
  Q_off <- Q_comp; Matrix::diag(Q_off) <- 0
  Q_off <- Matrix::drop0(Q_off, tol = 1e-12 * max(abs(Matrix::diag(Q_comp))))
  if (!length(Q_off@x)) {
    blocks <- sb_iid_partition(idx, seed)
    info <- data.frame(m = lengths(blocks), rank_C = 0L, d = lengths(blocks))
    return(structure(blocks, seed = seed, info = info, source = source))
  }
  constr_comp <- if (!is.null(parts$constr)) parts$constr[, idx, drop = FALSE] else NULL
  constr_dense <- if (!is.null(constr_comp)) as.matrix(constr_comp) else NULL

  constr_rank <- 0L
  if (!is.null(constr_dense) && any(constr_dense != 0))
    constr_rank <- qr(t(constr_dense))$rank
  m_target <- d_target + constr_rank

  ## ---- Step 1: selected inverse on hop2 pattern (one call) ------------------
  hop2 <- sb_2hop_sets(Q_comp)

  if (source == "posterior") {
    ## Posterior correlations from MARGINAL Sigma_post = Qpost^{-1} (full model)
    kmode <- which.max(parts$w)
    hop2_global <- lapply(hop2, function(h) idx[h])
    Si_full <- sb_selinv(parts$Qpost[[kmode]], constr = parts$constr,
                         pattern = .pair_pattern(hop2_global, idx, nrow(parts$Qpost[[kmode]])))
    if (is.null(Si_full))
      stop("sb_selinv failed; INLA's inla.qinv may not be available", call. = FALSE)
    sig_diag <- as.numeric(Si_full[cbind(idx, idx)])
    sig_diag <- pmax(sig_diag, 0)
    sig_diag[sig_diag < 1e-15] <- 1
    Si <- Si_full; kr <- NULL
  } else {
    intrinsic <- FALSE
    chol_Q <- withCallingHandlers(
      tryCatch(Matrix::Cholesky(Q_comp, LDL = FALSE, super = NA),
               error = function(e) { intrinsic <<- TRUE; NULL }),
      warning = function(w) {
        if (grepl("not positive definite", conditionMessage(w))) {
          intrinsic <<- TRUE; invokeRestart("muffleWarning")
        }
      })
    if (intrinsic) {
      eps <- 1e-8 * mean(Matrix::diag(Q_comp))
      Q_reg <- Q_comp + Matrix::Diagonal(n_comp, eps)
      chol_Q <- Matrix::Cholesky(Q_reg, LDL = FALSE, super = NA)
    }
    Q_prec <- if (intrinsic) Q_reg else Q_comp
    kr <- NULL
    if (intrinsic && !is.null(constr_dense) && any(constr_dense != 0)) {
      Ct <- t(constr_dense)
      SCt <- as.matrix(Matrix::solve(chol_Q, Ct))
      kr <- list(SCt = SCt, CSCt_inv = solve(crossprod(Ct, SCt)))
    }
    Si <- sb_selinv(Q_prec, pattern = .pair_pattern(hop2, seq_len(n_comp), n_comp))
    if (is.null(Si))
      stop("sb_selinv failed; INLA's inla.qinv may not be available", call. = FALSE)
    sig_diag <- Matrix::diag(Si)
    H <- NULL
    if (!is.null(kr)) {
      H <- kr$SCt %*% kr$CSCt_inv
      sig_diag <- sig_diag - rowSums(H * kr$SCt)
    }
    sig_diag <- pmax(sig_diag, 0)
    sig_diag[sig_diag < 1e-15] <- 1
  }

  ## ---- Step 2: all correlations vectorised (one S4 dispatch) ----------------
  hop2_no_self <- lapply(seq_len(n_comp), function(i) hop2[[i]][hop2[[i]] != i])
  n_nbrs <- lengths(hop2_no_self)
  pair_i <- rep(seq_len(n_comp), n_nbrs)
  pair_j <- unlist(hop2_no_self, use.names = FALSE)
  if (source == "posterior") {
    gi <- idx[pair_i]; gj <- idx[pair_j]
    sigma_ij <- as.numeric(Si_full[cbind(gi, gj)])
  } else {
    sigma_ij <- as.numeric(Si[cbind(pair_i, pair_j)])
    if (!is.null(kr))
      sigma_ij <- sigma_ij - rowSums(H[pair_i, , drop = FALSE] *
                                       kr$SCt[pair_j, , drop = FALSE])
  }
  r_abs <- abs(sigma_ij) / sqrt(sig_diag[pair_i] * sig_diag[pair_j])

  ## ---- Step 3: sorted neighbor lists (one order + split) --------------------
  ord <- order(pair_i, -r_abs, pair_j)
  sorted_nbrs <- split(pair_j[ord], pair_i[ord])
  nbr_lists <- vector("list", n_comp)
  ns <- as.integer(names(sorted_nbrs))
  for (k in seq_along(ns)) nbr_lists[[ns[k]]] <- sorted_nbrs[[k]]

  ## For seeds with < m-1 hop2 neighbours: 3-hop sets for those seeds only.
  ## Use abs(Q) so no numerical cancellation hides a reachable pair.
  short <- which(n_nbrs < m_target - 1L)
  if (length(short)) {
    Qa <- abs(Q_comp)
    Q2a <- Qa %*% Qa
    G_short <- Qa[short, , drop = FALSE]
    Q3_short <- G_short %*% Q2a; rm(Q2a, G_short, Qa)
    Q3t <- methods::as(methods::as(Matrix::drop0(Q3_short), "generalMatrix"),
                       "TsparseMatrix"); rm(Q3_short)
    hop3_sets <- vector("list", n_comp)
    ri <- Q3t@i + 1L; rj <- Q3t@j + 1L
    for (k in seq_along(ri)) {
      s <- short[ri[k]]
      hop3_sets[[s]] <- c(hop3_sets[[s]], rj[k])
    }
    for (s in short) hop3_sets[[s]] <- unique(hop3_sets[[s]])
    if (source == "posterior") {
      hop3_global <- lapply(hop3_sets, function(h) if (length(h)) idx[h] else integer(0))
      Si3 <- sb_selinv(parts$Qpost[[kmode]], constr = parts$constr,
                       pattern = .pair_pattern(hop3_global, idx, nrow(parts$Qpost[[kmode]])))
    } else {
      Si3 <- sb_selinv(Q_prec, pattern = .pair_pattern(hop3_sets, seq_len(n_comp), n_comp))
    }
    if (!is.null(Si3)) {
      if (source == "posterior") {
        sig3 <- as.numeric(Si3[cbind(idx, idx)])
      } else {
        sig3 <- Matrix::diag(Si3)
        if (!is.null(kr)) sig3 <- sig3 - rowSums(H * kr$SCt)
      }
      sig3 <- pmax(sig3, 0); sig3[sig3 < 1e-15] <- 1
      h3_no_self <- lapply(short, function(i) {
        h <- hop3_sets[[i]]; h[h != i]
      })
      p3_i <- rep(short, lengths(h3_no_self))
      p3_j <- unlist(h3_no_self, use.names = FALSE)
      if (source == "posterior") {
        s3 <- as.numeric(Si3[cbind(idx[p3_i], idx[p3_j])])
      } else {
        s3 <- as.numeric(Si3[cbind(p3_i, p3_j)])
        if (!is.null(kr))
          s3 <- s3 - rowSums(H[p3_i, , drop = FALSE] * kr$SCt[p3_j, , drop = FALSE])
      }
      r3 <- abs(s3) / sqrt(sig3[p3_i] * sig3[p3_j])
      ord3 <- order(p3_i, -r3, p3_j)
      h3_sorted <- split(p3_j[ord3], p3_i[ord3])
      ns3 <- as.integer(names(h3_sorted))
      for (k in seq_along(ns3)) nbr_lists[[ns3[k]]] <- h3_sorted[[k]]
    }
  }

  ## ---- Step 4: select with half-overlap (check admissibility, then mark) ----
  ## INLA jitters intrinsic priors (tau*R + c*I), so Cholesky succeeds even
  ## when the model is intrinsic.  Always compute connected components: a block
  ## that contains an entire piece can capture the near-null direction.
  gc <- .graph_components(Q_comp)
  small_pieces <- which(gc$sizes <= m_target)
  if (!length(small_pieces)) {
    need_eigen <- FALSE
    whole_piece <- NULL
    in_small <- NULL
  } else {
    need_eigen <- TRUE
    whole_piece <- gc
    in_small <- gc$id %in% small_pieces
  }
  n_constr_rows <- if (!is.null(constr_dense)) nrow(constr_dense) else 0L
  constr_vec <- if (n_constr_rows == 1L) as.numeric(constr_dense) else NULL
  constr_tol <- if (n_constr_rows == 1L) 1e-10 * max(abs(constr_vec)) else 0
  Q_csc <- methods::as(methods::as(Q_comp, "generalMatrix"), "CsparseMatrix")

  assigned <- logical(n_comp)
  raw <- vector("list", n_comp)
  raw_info <- vector("list", n_comp)
  n_raw <- 0L
  for (i in seq_len(n_comp)) {
    if (assigned[i]) next
    nbrs <- nbr_lists[[i]]
    if (is.null(nbrs)) next
    avail <- nbrs[!assigned[nbrs]]
    if (length(avail) < m_target - 1L) next
    V <- sort.int(c(i, avail[seq_len(m_target - 1L)]), method = "radix")
    m <- length(V)
    rc <- 0L
    if (n_constr_rows > 0L) {
      if (n_constr_rows == 1L) {
        rc <- as.integer(any(abs(constr_vec[V]) > constr_tol))
      } else {
        CV <- constr_dense[, V, drop = FALSE]
        if (any(CV != 0)) {
          qrD <- qr(t(CV), tol = 1e-10)
          rc <- qrD$rank
        }
      }
      if (rc > 0L) {
        d <- m - rc
        if (d < d_target) next
        if (need_eigen && any(in_small[V])) {
          QVV <- .extract_QVV(Q_csc, V)
          if (n_constr_rows == 1L) {
            cv <- constr_vec[V]
            B <- qr.Q(qr(cv, tol = 1e-10), complete = TRUE)[, 2:m, drop = FALSE]
          } else {
            B <- qr.Q(qrD, complete = TRUE)[, seq.int(rc + 1L, m), drop = FALSE]
          }
          J <- crossprod(B, QVV %*% B); J <- (J + t(J)) / 2
          ev <- eigen(J, symmetric = TRUE)$values
          if (min(ev) <= 1e-10 * max(ev)) next
        }
        n_raw <- n_raw + 1L
        raw[[n_raw]] <- V
        raw_info[[n_raw]] <- list(m = m, rank_C = rc, d = d)
        fresh <- V[!assigned[V]]
        n_mark <- ceiling(m / 2)
        assigned[fresh[seq_len(min(n_mark, length(fresh)))]] <- TRUE
        next
      }
    }
    d <- m
    if (d < d_target) next
    if (need_eigen && any(in_small[V])) {
      QVV <- .extract_QVV(Q_csc, V)
      ev <- eigen(QVV, symmetric = TRUE)$values
      if (min(ev) <= 1e-10 * max(ev)) next
    }
    n_raw <- n_raw + 1L
    raw[[n_raw]] <- V
    raw_info[[n_raw]] <- list(m = m, rank_C = 0L, d = d)
    fresh <- V[!assigned[V]]
    n_mark <- ceiling(m / 2)
    assigned[fresh[seq_len(min(n_mark, length(fresh)))]] <- TRUE
  }
  raw <- raw[seq_len(n_raw)]
  raw_info <- raw_info[seq_len(n_raw)]

  ## Coverage sweep: merge uncovered nodes into a graph neighbour's block.
  ## Nodes whose piece has no graph neighbour in any block (islands) are
  ## left unassessed rather than dumped into an unrelated block.
  owner <- integer(n_comp)
  for (bi in seq_len(n_raw)) owner[raw[[bi]]] <- bi
  uncov <- which(owner == 0L)
  unassessed <- integer(0)
  if (length(uncov)) {
    adj_comp <- sb_adjacency(Q_comp)
    for (u in uncov) {
      nbr_owners <- owner[adj_comp[[u]]]
      dest <- nbr_owners[nbr_owners > 0L]
      if (length(dest)) {
        bi <- dest[1L]
        raw[[bi]] <- sort(unique(c(raw[[bi]], u)))
        owner[u] <- bi
        rc <- sb_constr_rank(constr_comp, raw[[bi]])
        raw_info[[bi]] <- list(m = length(raw[[bi]]), rank_C = rc,
                                d = length(raw[[bi]]) - rc)
      } else {
        unassessed <- c(unassessed, u)
      }
    }
  }
  if (!length(raw))
    stop("no admissible block found for component '", tag, "'", call. = FALSE)

  blocks <- lapply(raw, function(v_local) idx[v_local])
  block_centres <- lapply(raw, function(v) idx[v[1]])
  info <- data.frame(
    m = vapply(raw_info, `[[`, 1L, "m"),
    rank_C = vapply(raw_info, `[[`, 0L, "rank_C"),
    d = vapply(raw_info, `[[`, 1L, "d"))
  unassessed_global <- if (length(unassessed)) idx[unassessed] else integer(0)
  structure(blocks, seed = seed, info = info,
            centres = block_centres,
            unassessed = unassessed_global,
            source = source)
}

#' Build blocks automatically
#'
#' Partitions every latent component into half-overlapping blocks grown
#' from correlation neighbourhoods. Returns a list of integer vectors
#' (latent indices), ready for [inla.check()].
#'
#' @param parts An `sb_parts` object (from [inla.check.parts()] or
#'   [inla.check.parts.manual()]) with `contents`, or an `inla` fit (which is
#'   converted internally).
#' @param d_target Integer. Minimum free dimension \eqn{d} per block
#'   (default 3). The actual block size is \eqn{m = d + r}, where
#'   \eqn{r} is the rank of the constraint matrix restricted to the block.
#' @param source Character. Which correlations to use for growing blocks:
#'   \describe{
#'     \item{`"prior"` (default)}{Correlations from the prior precision
#'       \eqn{Q(\hat\theta)}. These depend on the data only through
#'       \eqn{\hat\theta}.}
#'     \item{`"posterior"`}{Marginal correlations from the posterior
#'       precision \eqn{Q(\hat\theta) + D}, where
#'       \eqn{D = A^\top W A} is the likelihood curvature (the
#'       observation-precision contribution). This groups nodes the data
#'       inform jointly; for Gaussian likelihoods with constant noise,
#'       prior and posterior blocks are nearly identical.}
#'   }
#' @param seed Integer. RNG seed for the random partition of iid
#'   components (default 1).
#'
#' @details
#' The algorithm runs per component. For structured components (rw1,
#' besag, etc.):
#' \enumerate{
#'   \item Candidates: all nodes within 2 hops in the precision's graph.
#'   \item Rank by absolute correlation (after constraint correction for
#'     intrinsic models).
#'   \item Each seed takes the \eqn{m - 1} most correlated unused
#'     candidates.
#'   \item Check that the restricted prior precision \eqn{Q_{VV}}
#'     (projected onto the constraint null-space when needed) is
#'     positive definite. If not, skip the seed.
#'   \item Mark half the block's nodes as used (half-overlap stride).
#' }
#' Uncovered nodes are merged into a graph-neighbour's block. Nodes
#' in graph components (islands) with no neighbour in any block are
#' left unassessed.
#'
#' **iid components** are partitioned at random into blocks of size 3.
#'
#' **Skipped components**: the INLA predictor, fixed effects (length 1),
#' and components shorter than `d_target + 1`.
#'
#' @return A list of integer vectors (latent indices per block), with
#'   attributes:
#' \describe{
#'   \item{`component`}{Character. Component tag for each block.}
#'   \item{`info`}{`data.frame` with columns `m` (block size),
#'     `rank_C` (constraint rank in the block), `d` (free dimension).}
#'   \item{`source`}{`"prior"` or `"posterior"`.}
#'   \item{`centres`}{List of seed nodes.}
#'   \item{`skipped`}{Named character: components not assessed, with
#'     reason.}
#'   \item{`unassessed`}{List of latent indices not covered.}
#' }
#'
#' @seealso [inla.check()], [inla.check.parts()]
#' @export
inla.check.blocks <- function(parts, d_target = 3L, source = "prior", seed = 1L) {
  if (inherits(parts, "inla")) parts <- inla.check.parts(parts)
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
  all_unassessed <- list()
  for (j in which(!skip)) {
    tag <- ct$tag[j]
    bl <- tryCatch(
      sb_blocks_lgocv(parts, tag, d_target = d_target, seed = seed, source = source),
      error = function(e) {
        skipped[tag] <<- conditionMessage(e)
        message("inla.check.blocks: skipping '", tag, "': ", conditionMessage(e))
        NULL
      })
    if (is.null(bl)) next
    bl_info <- attr(bl, "info")
    bl_centres <- attr(bl, "centres")
    bl_unassessed <- attr(bl, "unassessed")
    if (length(bl_unassessed))
      all_unassessed[[tag]] <- bl_unassessed
    tsrc <- "modal"
    all_blocks <- c(all_blocks, bl)
    all_comp <- c(all_comp, rep(tag, length(bl)))
    all_centres <- c(all_centres, if (!is.null(bl_centres)) bl_centres else vector("list", length(bl)))
    if (!is.null(bl_info)) all_info[[length(all_info) + 1L]] <- bl_info
    all_tsrc <- c(all_tsrc, rep(tsrc, length(bl)))
  }
  if (!length(all_blocks)) {
    return(structure(list(), component = character(0), centres = list(),
                     info = data.frame(m = integer(0), rank_C = integer(0), d = integer(0)),
                     theta_source = character(0), seed = seed, source = source,
                     skipped = skipped, unassessed = all_unassessed))
  }
  info <- do.call(rbind, all_info); rownames(info) <- NULL
  structure(all_blocks, component = all_comp, centres = all_centres,
            info = info, theta_source = all_tsrc, seed = seed,
            source = source, skipped = skipped, unassessed = all_unassessed)
}

## ---- post-diagnosis utilities -----------------------------------------------

#' Connected components of flagged blocks.
#' @noRd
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

#' Maximum Bayes factor per latent node.
#' @noRd
sb_node_max_bf <- function(blocks, bf, n) {
  out <- rep(NA_real_, n)
  for (i in seq_along(blocks)) {
    idx <- blocks[[i]]
    out[idx] <- pmax(out[idx], bf[i], na.rm = TRUE)
  }
  out
}


## Sparse pattern of the pairs (seed_k, j) for j in sets[[k]]; seeds are seed_ids[k].
## Only these pairs (and the diagonal, always in P) are read downstream.
.pair_pattern <- function(sets, seed_ids, n) {
  len <- lengths(sets)
  Matrix::sparseMatrix(i = rep(seed_ids, len)[seq_len(sum(len))],
                       j = as.integer(unlist(sets, use.names = FALSE)),
                       x = 1, dims = c(n, n))
}
