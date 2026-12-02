## diagnose.R -- strain_test and its print/summary methods.
##
## Blocks are scored in vectorised batches: for each theta node k,
## .pivot_batch() extracts (a, d) for all blocks at once, and
## .score_batch() computes M, rho2, log B in one pass.
## Hyperparameters are integrated with the weights omega_k.
## p_spec is computed for flagged blocks only (Gaussian likelihood).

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

## ---- vectorised batch scoring -----------------------------------------------

.score_batch <- function(a_mat, d_mat, gamma) {
  d2 <- d_mat^2
  sum_d2 <- colSums(d2)
  sum_a  <- colSums(a_mat)
  sum_a2 <- colSums(a_mat^2)
  sum_a4 <- colSums(a_mat^4)
  sum_ad2 <- colSums(a_mat * d2)
  delta <- sum_d2 - sum_a
  M <- delta^2 / 4 + sum_a2 / 2 - sum_ad2
  m <- nrow(a_mat)
  rho2 <- (2 * sum_a4 + sum_a2^2) / (m * (m + 2))
  min_a <- apply(a_mat, 2, min)
  ok <- apply(a_mat > -1 / (gamma - 1), 2, all)
  Nb <- ncol(a_mat)
  logB_lo <- rep(NA_real_, Nb)
  logB_hi <- rep(NA_real_, Nb)
  if (any(ok)) {
    s_lo <- 1 / gamma; s_hi <- gamma
    a_ok <- a_mat[, ok, drop = FALSE]
    d2_ok <- d2[, ok, drop = FALSE]
    g_lo <- 1 + a_ok * (s_lo - 1)
    g_hi <- 1 + a_ok * (s_hi - 1)
    ok_lo <- apply(g_lo > 0, 2, all)
    ok_hi <- apply(g_hi > 0, 2, all)
    w_ok <- which(ok)
    if (any(ok_lo)) {
      gl <- g_lo[, ok_lo, drop = FALSE]
      logB_lo[w_ok[ok_lo]] <- -0.5 * colSums(log(gl)) +
        0.5 * (s_lo - 1) * colSums(d2_ok[, ok_lo, drop = FALSE] / gl)
    }
    if (any(ok_hi)) {
      gh <- g_hi[, ok_hi, drop = FALSE]
      logB_hi[w_ok[ok_hi]] <- -0.5 * colSums(log(gh)) +
        0.5 * (s_hi - 1) * colSums(d2_ok[, ok_hi, drop = FALSE] / gh)
    }
  }
  list(M = M, rho2 = rho2, min_a = min_a, logB_lo = logB_lo, logB_hi = logB_hi)
}

## ---- p_univ spline interpolation -------------------------------------------

.puniv_interp <- function(Mbar, dims) {
  p <- rep(1, length(Mbar))
  pos <- Mbar > 0 & is.finite(Mbar)
  if (!any(pos)) return(p)
  unique_d <- sort(unique(dims[pos]))
  for (d in unique_d) {
    sel <- which(pos & dims == d)
    if (!length(sel)) next
    M_sel <- Mbar[sel]
    M_lo <- min(M_sel) * 0.5
    if (M_lo < 1e-6) M_lo <- 1e-6
    M_hi <- max(M_sel) * 2
    if (M_lo >= M_hi) M_hi <- M_lo * 10
    grid <- exp(seq(log(M_lo), log(M_hi), length.out = 400L))
    p_grid <- vapply(grid, function(M) sb_puniv(M, d), 1)
    idx <- findInterval(M_sel, grid)
    idx[idx < 1L] <- 1L
    p[sel] <- p_grid[idx]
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
#' @param chunk number of blocks processed per memory chunk.
#' @return a named list of class `sb_control`.
#' @export
sb_control <- function(pivot = c("auto", "marginal", "conditional"),
                       R_spec = 1e5L, seed = 1L,
                       chunk = 5e4L) {
  pivot <- match.arg(pivot)
  stopifnot(is.numeric(R_spec), length(R_spec) == 1L,
            is.null(seed) || (is.numeric(seed) && length(seed) == 1L),
            is.numeric(chunk), length(chunk) == 1L)
  structure(list(pivot = pivot, R_spec = as.integer(R_spec), seed = seed,
                 chunk = as.integer(chunk)),
            class = "sb_control")
}

#' Check latent Gaussianity of a fitted INLA model
#'
#' @param fit an `inla` object fitted with
#'   `control.compute = list(config = TRUE)`, or an `sb_parts` object.
#' @param blocks `NULL` or `"prior"` (default) builds blocks from each
#'   component's prior correlation at the modal \eqn{\theta};
#'   `"posterior"` uses marginal posterior correlations from the full model,
#'   grouping nodes the data inform jointly; or a list of integer vectors
#'   of latent indices (overlap allowed), chosen without looking at the data.
#'   For a Gaussian likelihood the posterior covariance depends only on the
#'   design and noise precision, not on y, so posterior blocks are as
#'   predeclared as prior blocks.  For other likelihoods they depend on y
#'   through the mode curvature.  See [sb_component_index()].
#' @param kappa_design predeclared severity of the reciprocal alternative
#'   (default 3, so gamma = phi^2). Must not be tuned after seeing the data.
#' @param flag_bf Bayes factor threshold for flagging (default 10).
#' @param rho2_floor \eqn{\rho^2} threshold below which blocks are weakly informed
#'   and `p_spec` is set to NA (default 0.1).
#' @param control technical settings; see [sb_control()].
#' @return an object of class `strain_test` with `table` (per block) and
#'   `clusters` (per cluster). Call [sb_nodes()] for per-node results.
#'
#' @section Value / reading the output:
#' Each block gets a \emph{reading}:
#' \describe{
#'   \item{strain}{BF \eqn{\ge} `flag_bf` and \eqn{\rho^2} above `rho2_floor`:
#'     clear evidence of non-Gaussianity.}
#'   \item{no strain (informed)}{BF < `flag_bf` and \eqn{\rho^2} above `rho2_floor`:
#'     the data can see this block and find no departure.}
#'   \item{weakly informed}{\eqn{\rho^2} below `rho2_floor`: the data carry too little
#'     information about this block to judge.}
#' }
#' Key per-block quantities:
#' \describe{
#'   \item{BF}{Bayes factor of the reciprocal scale mixture against the fitted
#'     model; flagged at `flag_bf`.}
#'   \item{rho2}{\eqn{\rho^2}: how much the data inform the block.}
#'   \item{p_univ}{Conservative p-value valid for every likelihood.}
#'   \item{kappa_hat}{Attenuated excess kurtosis, for comparing blocks.}
#'   \item{p_spec}{Gaussian likelihoods only: exact spectral p-value at the
#'     modal \eqn{\theta}, computed only for flagged blocks; `NA` otherwise.}
#'   \item{p_approx}{Non-Gaussian likelihoods only: spectral p-value under
#'     the Gaussian approximation at the modal \eqn{\theta}; can be too small
#'     for low counts.  Computed only for flagged blocks; `NA` otherwise.}
#' }
#' `summary()` shows the flagged clusters block by block.
#' `as.data.frame()` gives the full block table; pass `full = TRUE` for
#' technical columns.
#' For components with prior \eqn{\tau R}, [sb_lift()] gives the matrices for a
#' scale refit.
#' Cost is linear in the number of \eqn{\theta} configurations; fitting with
#' `control.inla = list(int.strategy = "ccd")` (or `"eb"` for a quick screen)
#' reduces it.
#' @export
strain_test <- function(fit, blocks = NULL, kappa_design = 3,
                        flag_bf = 10, rho2_floor = 0.1,
                        control = sb_control()) {
  if (inherits(fit, "inla")) {
    if (is.null(fit$misc$configs))
      stop("refit with control.compute = list(config = TRUE)", call. = FALSE)
    parts <- sb_from_inla(fit)
    inla_fit <- fit
  } else if (inherits(fit, "sb_parts")) {
    parts <- fit
    inla_fit <- NULL
  } else {
    stop("fit must be an 'inla' object or an 'sb_parts' object", call. = FALSE)
  }
  pivot <- sb_resolve_pivot(parts, control$pivot)
  spec <- identical(parts$likelihood, "gaussian")

  ## Block source
  block_source <- "user"; skipped <- character(0); unassessed <- list()
  if (is.null(blocks) || identical(blocks, "prior") || identical(blocks, "posterior")) {
    src <- if (identical(blocks, "posterior")) "posterior" else "prior"
    blocks <- sb_blocks_auto(parts, source = src, seed = control$seed)
    block_source <- attr(blocks, "source") %||% src
    skipped <- attr(blocks, "skipped") %||% character(0)
    unassessed <- attr(blocks, "unassessed") %||% list()
  } else {
    if (!is.list(blocks)) stop("blocks must be NULL, \"prior\", \"posterior\", or a list of integer vectors", call. = FALSE)
    block_source <- attr(blocks, "source") %||% "user"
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
      p_univ = numeric(0), logBF = numeric(0),
      bf_ok = logical(0), logB_minus = numeric(0), logB_plus = numeric(0),
      D_conflict = numeric(0), n_obs_nodes = integer(0),
      reading = character(0), flagged = logical(0), stringsAsFactors = FALSE)
    return(structure(list(table = empty_tab, blocks = blocks, pivot = pivot,
      M_node = matrix(NA_real_, 0, K), w = w, likelihood = parts$likelihood,
      kappa_design = kappa_design, gamma = gamma,
      flag_bf = flag_bf, rho2_floor = rho2_floor,
      block_source = block_source, skipped = skipped, unassessed = unassessed,
      notes = "no blocks could be built", contents = parts$contents,
      component_info = .build_component_info(parts$contents, NULL, blocks, inla_fit)),
      class = "strain_test"))
  }
  R_spec <- control$R_spec; seed <- control$seed
  Mk <- rho2k <- lBm <- lBp <- mina <- matrix(NA_real_, N, K)
  dims <- integer(N); D_conflict <- rep(NA_real_, N)
  a_kmode <- vector("list", N); M_kmode <- rep(NA_real_, N)
  selinv_msg_shown <- FALSE; notes <- character(0)

  ## Block membership matrix (shared across nodes)
  MV <- Matrix::sparseMatrix(i = unlist(blocks), j = rep(seq_len(N), lengths(blocks)),
                             x = 1, dims = c(n, N))

  ## Precompute constraint null-space B per block (invariant across nodes)
  B_list <- vector("list", N)
  tB_list <- vector("list", N)
  has_constr <- pivot == "conditional" && !is.null(parts$constr)
  for (i in seq_len(N)) {
    V <- blocks[[i]]
    m_i <- length(V)
    if (has_constr) {
      qrD <- qr(t(as.matrix(parts$constr[, V, drop = FALSE])), tol = 1e-10)
      B <- qr.Q(qrD, complete = TRUE)[, seq.int(qrD$rank + 1L, m_i), drop = FALSE]
      dims[i] <- m_i - qrD$rank
    } else {
      B <- diag(m_i)
      dims[i] <- m_i
    }
    B_list[[i]] <- B
    tB_list[[i]] <- t(B)
  }

  ## Group blocks by pivot dimension for batched scoring
  unique_dims <- sort(unique(dims))
  dim_groups <- lapply(unique_dims, function(d) which(dims == d))
  names(dim_groups) <- as.character(unique_dims)

  for (k in seq_len(K)) {

    ## N-sets: V plus its prior Markov blanket (stays within the component)
    Qk_abs <- methods::as(abs(methods::as(parts$Qprior[[k]], "generalMatrix")),
                          "CsparseMatrix")
    MN <- methods::as((Qk_abs %*% MV) != 0 | MV != 0, "CsparseMatrix")
    Nsets <- lapply(seq_len(N), function(bi) {
      p1 <- MN@p[bi] + 1L; p2 <- MN@p[bi + 1L]
      if (p1 > p2) integer(0) else MN@i[p1:p2] + 1L
    })

    Si_raw <- sb_selinv(parts$Qpost[[k]], Nsets, MF = MN, constr = parts$constr)
    Si <- if (!is.null(Si_raw)) methods::as(methods::as(Si_raw, "generalMatrix"), "CsparseMatrix")
          else NULL
    if (is.null(Si) && !selinv_msg_shown) {
      message("INLA not available: per-block solves (slow for large n)")
      selinv_msg_shown <- TRUE
    }

    gk <- as.numeric(parts$Qprior[[k]] %*% (parts$mu[[k]] - parts$mu0[[k]]))

    use_identity <- !is.null(Si)
    if (use_identity) {
      tr_Q <- .sym_triplets(parts$Qprior[[k]])
      tr_Si <- .sym_triplets(Si)
    }

    chunk <- control$chunk
    for (start in seq(1L, N, by = chunk)) {
      ids <- start:min(N, start + chunk - 1L)
      if (use_identity) {
        QVV_mats  <- .gather_blocks(tr_Q,  blocks[ids], blocks[ids])
        QNV_mats  <- .gather_blocks(tr_Q,  Nsets[ids],  blocks[ids])
        SiNN_mats <- .gather_blocks(tr_Si, Nsets[ids],  Nsets[ids])
      }

      a_store <- vector("list", length(ids))
      d_store <- vector("list", length(ids))

      for (jj in seq_along(ids)) {
        i <- ids[jj]
        V <- blocks[[i]]
        B_i <- B_list[[i]]; tB_i <- tB_list[[i]]

        QVV <- if (use_identity) QVV_mats[[jj]]
               else as.matrix(parts$Qprior[[k]][V, V, drop = FALSE])

        ## Pivot with precomputed B: skip QR, inline eigen
        QVV_s <- (QVV + t(QVV)) / 2
        J <- base::crossprod(B_i, QVV_s %*% B_i)
        J <- (J + t(J)) / 2
        ev_J <- eigen(J, symmetric = TRUE)
        lam <- ev_J$values
        if (min(lam) <= 1e-12 * max(lam)) {
          Tv <- sym_isqrt(J) %*% tB_i
        } else {
          Tv <- ev_J$vectors %*% (t(ev_J$vectors) / sqrt(lam)) %*% tB_i
        }

        b_vec <- as.numeric(Tv %*% gk[V])

        if (use_identity) {
          QNV <- QNV_mats[[jj]]
          Psi <- base::crossprod(QNV, SiNN_mats[[jj]] %*% QNV)
          Psi <- (Psi + t(Psi)) / 2
          C <- Tv %*% Psi %*% t(Tv)
        } else {
          QcV <- parts$Qprior[[k]][, V, drop = FALSE]
          SQ <- sb_sigma_times(parts, k, QcV)
          Psi_sq <- as.matrix(Matrix::crossprod(QcV, SQ))
          Psi_sq <- (Psi_sq + t(Psi_sq)) / 2
          C <- Tv %*% Psi_sq %*% t(Tv)
        }
        C <- (C + t(C)) / 2

        ev <- eigen(C, symmetric = TRUE)
        a_store[[jj]] <- 1 - ev$values
        d_store[[jj]] <- as.numeric(crossprod(ev$vectors, b_vec))
      }
      if (use_identity) rm(QVV_mats, QNV_mats, SiNN_mats)

      ## Batch score by dimension group
      for (d_str in names(dim_groups)) {
        d_val <- as.integer(d_str)
        grp <- dim_groups[[d_str]]
        in_chunk <- which(ids %in% grp)
        if (!length(in_chunk)) next
        Ng <- length(in_chunk)

        a_mat <- matrix(NA_real_, d_val, Ng)
        d_mat <- matrix(NA_real_, d_val, Ng)
        for (gi in seq_along(in_chunk))  {
          a_mat[, gi] <- a_store[[in_chunk[gi]]]
          d_mat[, gi] <- d_store[[in_chunk[gi]]]
        }

        sc <- .score_batch(a_mat, d_mat, gamma)
        global_idx <- ids[in_chunk]
        Mk[global_idx, k]    <- sc$M
        rho2k[global_idx, k] <- sc$rho2
        mina[global_idx, k]  <- sc$min_a
        lBm[global_idx, k]   <- sc$logB_lo
        lBp[global_idx, k]   <- sc$logB_hi

        if (k == kmode) {
          for (gi in seq_along(in_chunk)) {
            i <- global_idx[gi]
            a_kmode[[i]] <- a_mat[, gi]
            M_kmode[i] <- sc$M[gi]
            if (all(a_mat[, gi] > 1e-12)) D_conflict[i] <- sum(d_mat[, gi]^2 / a_mat[, gi])
          }
        }
      }
      rm(a_store, d_store)
    }
    rm(Si)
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

  ## Per-block flags and reading
  flagged <- !is.na(logBF) & BF >= flag_bf

  ## p_spec (Gaussian) or p_approx (non-Gaussian) for flagged blocks
  p_pval_mode <- rep(NA_real_, N)
  pval_idx <- which(flagged & rho2_mode >= rho2_floor)
  if (length(pval_idx)) {
    max_m <- max(lengths(blocks[pval_idx]))
    G_mc <- with_seed(seed, matrix(stats::rchisq(max_m * R_spec, 1), max_m))
    for (i in pval_idx)
      p_pval_mode[i] <- sb_pspec(M_kmode[i], a_kmode[[i]], G = G_mc)
  }
  ## S5: compute diag(D) once for n_obs_nodes
  dg_kmode <- Matrix::diag(parts$D[[kmode]])
  n_obs_nodes <- vapply(blocks, function(V) sum(dg_kmode[V] != 0), 1L)
  reading <- ifelse(is.na(logBF), "BF unavailable",
             ifelse(rho2_mode < rho2_floor, "weakly informed, not assessed",
             ifelse(flagged, "strain", "no strain (informed)")))

  tab <- data.frame(
    block = seq_len(N), m = dims, size = lengths(blocks),
    boundary = vapply(blocks, function(V) length(sb_boundary(adj, V)), 1L),
    M = Mbar, kappa_hat = sb_kappa(Mbar, dims), rho2 = as.numeric(rho2k %*% w),
    rho2_mode = rho2_mode, min_a = apply(mina, 1, min),
    p_univ = .puniv_interp(Mbar, dims),
    logBF = logBF, bf_ok = ok, logB_minus = logB_minus, logB_plus = logB_plus,
    D_conflict = D_conflict, n_obs_nodes = n_obs_nodes,
    reading = reading, flagged = flagged,
    stringsAsFactors = FALSE)
  if (!is.null(block_component)) tab$component <- block_component
  if (spec) tab$p_spec <- p_pval_mode else tab$p_approx <- p_pval_mode

  ## Exact p_univ for flagged blocks (spline interpolation used elsewhere)
  flagged_idx <- which(flagged)
  if (length(flagged_idx))
    tab$p_univ[flagged_idx] <- mapply(sb_puniv, Mbar[flagged_idx], dims[flagged_idx])

  ## Clusters over flagged blocks
  tab$cluster <- NA_integer_
  if (length(flagged_idx)) {
    cl_ids <- sb_clusters(blocks, flagged_idx)
    tab$cluster[flagged_idx] <- cl_ids
  }

  ## Cluster table
  cl_tab <- .build_cluster_table(tab, blocks)

  ## Component info for plotting
  comp_info <- .build_component_info(parts$contents, block_component,
                                     blocks, inla_fit)

  structure(list(table = tab, blocks = blocks, pivot = pivot, M_node = Mk, w = w,
                 likelihood = parts$likelihood, kappa_design = kappa_design,
                 gamma = gamma,
                 flag_bf = flag_bf, rho2_floor = rho2_floor,
                 clusters = cl_tab,
                 block_source = block_source, skipped = skipped,
                 unassessed = unassessed, notes = notes,
                 contents = parts$contents,
                 component_info = comp_info),
            class = "strain_test")
}

## ---- internal table builders ------------------------------------------------

.build_component_info <- function(contents, block_component, blocks, inla_fit) {
  if (is.null(contents)) return(NULL)
  ct <- contents
  tags <- ct$tag
  ## Skip fixed effects (length-1 components)
  keep <- ct$length > 1L
  tags <- tags[keep]
  if (!length(tags)) return(NULL)
  starts <- ct$start[keep]; lengths_ <- ct$length[keep]

  ordered_models <- c("rw1", "rw2", "crw2", "ar1", "ar", "ou", "seasonal")
  info <- stats::setNames(vector("list", length(tags)), tags)

  for (j in seq_along(tags)) {
    tag <- tags[j]
    comp_idx <- seq.int(starts[j], length.out = lengths_[j])

    ci <- list(tag = tag, start = starts[j], length = lengths_[j])
    ## Model type and summaries from INLA fit
    if (!is.null(inla_fit)) {
      sr_names <- names(inla_fit$summary.random)
      mr <- inla_fit$model.random
      mi <- match(tag, sr_names)
      ci$model <- if (!is.na(mi) && mi <= length(mr)) tolower(gsub(" model$", "", mr[mi]))
                  else NA_character_
      sr <- tryCatch(inla_fit$summary.random[[tag]], error = function(e) NULL)
      if (!is.null(sr)) {
        ci$id <- sr$ID
        ci$mean <- sr$mean
        ci$lower <- sr[["0.025quant"]]
        ci$upper <- sr[["0.975quant"]]
      }
    } else {
      ci$model <- NA_character_
    }

    ## Component type for plotting
    model_lc <- tolower(ci$model %||% "")
    if (model_lc %in% ordered_models) {
      ci$type <- "ordered"
    } else if (identical(model_lc, "iid")) {
      ci$type <- "iid"
    } else {
      ci$type <- "graph"
    }

    ## Block positions within this component
    ci$block_idx <- integer(0)
    ci$block_lo <- integer(0)
    ci$block_hi <- integer(0)
    ci$block_positions <- list()
    if (!is.null(block_component) && length(blocks)) {
      bidx <- which(block_component == tag)
      if (length(bidx)) {
        ci$block_idx <- bidx
        positions <- lapply(blocks[bidx], function(V) V - starts[j] + 1L)
        ci$block_lo <- vapply(positions, min, 1.0)
        ci$block_hi <- vapply(positions, max, 1.0)
        ci$block_positions <- positions
      }
    }

    info[[tag]] <- ci
  }
  info
}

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
    rho2 = numeric(0), kappa_hat = numeric(0), p_univ = numeric(0), BF = numeric(0),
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
               p_univ = tab$p_univ[best], BF = exp(tab$logBF[best]),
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

#' Node table from a strain_test result
#'
#' @param x a `strain_test` object.
#' @return a data.frame with one row per covered node.
#' @export
sb_nodes <- function(x) .build_node_table(x$blocks, x$table, x$contents)

#' @exportS3Method base::as.data.frame
as.data.frame.strain_test <- function(x, ..., component = NULL, flagged = NULL,
                                      cluster = NULL, full = FALSE) {
  tab <- x$table; N <- nrow(tab)
  spec <- identical(x$likelihood, "gaussian")
  pval_col <- if (spec) "p_spec" else "p_approx"
  pval_vals <- if (!is.null(tab[[pval_col]])) tab[[pval_col]] else rep(NA_real_, N)
  out <- data.frame(
    block     = tab$block,
    component = if (!is.null(tab$component)) tab$component else rep(NA_character_, N),
    nodes     = vapply(x$blocks[seq_len(N)], .compact_range, ""),
    BF        = exp(tab$logBF),
    rho2      = tab$rho2,
    p_univ    = tab$p_univ,
    reading   = tab$reading,
    cluster   = tab$cluster,
    kappa_hat = tab$kappa_hat,
    stringsAsFactors = FALSE, check.names = FALSE)
  out[[pval_col]] <- pval_vals
  if (full) {
    tech <- c("m", "size", "n_obs_nodes", "rho2_mode", "M",
              "logBF", "logB_minus", "logB_plus", "min_a", "D_conflict")
    already <- c("block", "component", "rho2", "p_univ", "reading",
                 "cluster", "kappa_hat", pval_col)
    extra <- setdiff(names(tab), c(already, tech))
    for (nm in c(intersect(tech, names(tab)), extra)) out[[nm]] <- tab[[nm]]
  }
  if (!is.null(component)) out <- out[!is.na(out$component) & out$component == component, , drop = FALSE]
  if (!is.null(flagged)) out <- out[!is.na(tab$flagged) & tab$flagged == flagged, , drop = FALSE]
  if (!is.null(cluster)) out <- out[!is.na(out$cluster) & out$cluster == cluster, , drop = FALSE]
  rownames(out) <- NULL
  out
}

## ---- print helpers -----------------------------------------------------------

.sb_utf8 <- function() isTRUE(l10n_info()[["UTF-8"]])

.sb_has_cli <- function() requireNamespace("cli", quietly = TRUE)

.sb_style <- function(x, style) {
  if (!.sb_has_cli()) return(x)
  switch(style,
    dim    = cli::col_grey(x),
    red    = cli::col_red(x),
    yellow = cli::col_yellow(x),
    green  = cli::col_green(x),
    x)
}

.sb_rule <- function(title, width = 72L) {
  ch <- if (.sb_utf8()) intToUtf8(0x2500L) else "-"
  left <- paste0(ch, ch, " ", title, " ")
  n_right <- max(1L, width - nchar(left, type = "width"))
  .sb_style(paste0(left, strrep(ch, n_right)), "dim")
}

.fmt_bf <- function(bf) {
  vapply(bf, function(b) {
    if (is.na(b)) return("NA")
    if (b >= 1000) {
      e <- floor(log10(b))
      sprintf("%.1fe%d", b / 10^e, e)
    } else sprintf("%.1f", b)
  }, "")
}

.fmt_rho2 <- function(r) ifelse(is.na(r), "NA", sprintf("%.2f", r))

.fmt_puniv <- function(p) {
  ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

.fmt_pspec <- function(p) {
  ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

.fmt_kappa <- function(k) ifelse(is.na(k), "NA", sprintf("%.1f", k))

.sb_range_str <- function(nodes) {
  s <- .compact_range(nodes)
  if (.sb_utf8()) gsub("-", intToUtf8(0x2013L), s) else s
}

.pad_right <- function(x, w) formatC(x, width = w, flag = "-")
.pad_left  <- function(x, w) formatC(x, width = w)

.sb_print_table <- function(headers, rows, align) {
  vals_list <- lapply(rows, function(r) as.character(r))
  mat <- rbind(headers, do.call(rbind, vals_list))
  widths <- apply(nchar(mat, type = "width"), 2, max)
  fmt_row <- function(vals, suffix = NULL, style = NULL) {
    cells <- mapply(function(v, w, a) {
      if (a == "r") .pad_left(v, w) else .pad_right(v, w)
    }, vals, widths, align, USE.NAMES = FALSE)
    line <- paste0("  ", paste(cells, collapse = "  "))
    if (!is.null(suffix)) line <- paste0(line, suffix)
    if (!is.null(style)) line <- .sb_style(line, style)
    line
  }
  cat(fmt_row(headers), "\n")
  for (i in seq_along(rows))
    cat(fmt_row(vals_list[[i]], attr(rows[[i]], "suffix"),
                attr(rows[[i]], "style")), "\n")
}

## ---- print ------------------------------------------------------------------

#' @exportS3Method base::print
print.strain_test <- function(x, ...) {
  tab <- x$table
  utf8 <- .sb_utf8()
  ge_sym  <- if (utf8) intToUtf8(0x2265L) else ">="
  tick    <- if (utf8) intToUtf8(0x2714L) else "OK"
  endash  <- if (utf8) intToUtf8(0x2013L) else "-"
  middot  <- if (utf8) intToUtf8(0x00b7L) else "*"

  ## -- Header -----------------------------------------------------------------
  cat(.sb_rule("Strain test"), "\n")
  theta <- if (utf8) intToUtf8(0x03b8L) else "theta"
  cat(sprintf("  %s likelihood %s %d %s integration point%s %s %s pivot\n",
              x$likelihood, middot, length(x$w), theta,
              if (length(x$w) != 1L) "s" else "", middot, x$pivot))
  block_src <- if (x$block_source %in% c("prior", "posterior")) {
    paste0(x$block_source, " correlation")
  } else if (identical(x$block_source, "auto")) "automatic" else "user-supplied"
  cat(sprintf("  %d blocks (%s)\n", nrow(tab), block_src))

  ## -- Component table --------------------------------------------------------
  comps <- if (!is.null(tab$component)) unique(tab$component) else NULL
  skipped <- x$skipped
  all_comps <- unique(c(comps, names(skipped)))

  ## Identify fixed effects (length-1 components)
  fe_names <- character(0)
  if (!is.null(x$contents)) {
    ct <- x$contents
    comp_len <- ct$length; names(comp_len) <- ct$tag
    fe_names <- names(comp_len)[comp_len == 1L]
  }
  re_comps <- setdiff(all_comps, fe_names)

  if (length(re_comps)) {
    headers <- c("Component", "Blocks", "Assessed", "Weakly informed",
                 "Flagged", "Clusters")
    align   <- c("l", "r", "r", "r", "r", "r")
    rows <- list()
    for (comp in re_comps) {
      if (comp %in% names(skipped)) {
        reason <- skipped[comp]
        r <- c(comp, "0", "0", "0", "0", "0")
        attr(r, "suffix") <- paste0("  ! not assessed: ", reason)
        attr(r, "style") <- "yellow"
      } else {
        idx <- which(tab$component == comp)
        n_blocks   <- length(idx)
        n_assessed <- n_blocks
        n_weak     <- sum(tab$rho2_mode[idx] < x$rho2_floor, na.rm = TRUE)
        n_flagged  <- sum(tab$flagged[idx], na.rm = TRUE)
        cl_ids     <- unique(tab$cluster[idx])
        n_cl       <- sum(!is.na(cl_ids))
        r <- c(comp, as.character(c(n_blocks, n_assessed, n_weak, n_flagged, n_cl)))
      }
      rows <- c(rows, list(r))
    }
    cat("\n")
    .sb_print_table(headers, rows, align)
  }

  if (length(fe_names))
    cat(.sb_style(sprintf("  Fixed effects (not diagnosed): %s",
                          paste(fe_names, collapse = ", ")), "dim"), "\n")

  ua <- x$unassessed
  if (length(ua)) {
    for (comp in names(ua)) {
      nodes <- ua[[comp]]
      cat(.sb_style(sprintf("  %s: not assessed: piece too small (%d node%s)",
                            comp, length(nodes),
                            if (length(nodes) != 1L) "s" else ""), "yellow"), "\n")
    }
  }

  ## -- Flagged-clusters table or no-flag message ------------------------------
  n_flagged <- sum(tab$flagged, na.rm = TRUE)
  cl_tab <- x$clusters

  cat("\n")
  if (n_flagged > 0 && nrow(cl_tab) > 0) {
    cat(.sb_rule(sprintf("Flagged clusters (BF %s %g)", ge_sym, x$flag_bf)), "\n")
    headers <- c("#", "Component", "Nodes", "Best block", "BF", "\u03c1\u00b2", "p_univ")
    align   <- c("r", "l", "l", "l", "r", "r", "r")
    ord <- order(cl_tab$BF, decreasing = TRUE)
    rows <- list()
    for (i in ord) {
      best_nodes <- .sb_range_str(x$blocks[[cl_tab$best_block[i]]])
      cl_nodes <- if (utf8) gsub("-", endash, cl_tab$nodes[i]) else cl_tab$nodes[i]
      comp_str <- if (!is.null(cl_tab$component)) cl_tab$component[i] else ""
      bi <- cl_tab$best_block[i]
      r <- c(as.character(cl_tab$cluster[i]), comp_str, cl_nodes, best_nodes,
             .fmt_bf(cl_tab$BF[i]), .fmt_rho2(tab$rho2[bi]),
             .fmt_puniv(tab$p_univ[bi]))
      attr(r, "style") <- "red"
      rows <- c(rows, list(r))
    }
    .sb_print_table(headers, rows, align)
  } else {
    cat(.sb_style(paste(" ", tick, "No block flagged."), "green"), "\n")
    n_weak <- sum(tab$rho2_mode < x$rho2_floor, na.rm = TRUE)
    if (n_weak > 0)
      cat(.sb_style(sprintf("  ! %d of %d blocks weakly informed (\u03c1\u00b2 < %g)",
                            n_weak, nrow(tab), x$rho2_floor), "yellow"), "\n")
  }

  cat("\n")
  cat(.sb_style("  More: summary(res), as.data.frame(res), sb_nodes(res)", "dim"), "\n")
  invisible(x)
}

#' @exportS3Method base::summary
summary.strain_test <- function(object, ...) {
  tab <- object$table
  utf8 <- .sb_utf8()
  middot <- if (utf8) intToUtf8(0x00b7L) else "*"
  spec <- identical(object$likelihood, "gaussian")

  ## Readings line
  n_strain   <- sum(tab$reading == "strain", na.rm = TRUE)
  n_nostrain <- sum(tab$reading == "no strain (informed)", na.rm = TRUE)
  n_weak     <- sum(grepl("weakly informed", tab$reading))
  n_bfna     <- sum(tab$reading == "BF unavailable", na.rm = TRUE)
  parts <- sprintf("%d strain %s %d no strain (informed) %s %d weakly informed",
                   n_strain, middot, n_nostrain, middot, n_weak)
  if (n_bfna > 0L) parts <- paste0(parts, sprintf(" %s %d BF unavailable", middot, n_bfna))
  cat(paste0("Readings: ", parts, "\n"))

  cl_tab <- object$clusters
  if (!nrow(cl_tab) || !any(tab$flagged, na.rm = TRUE)) {
    cat("\nNo flagged clusters.\n")
    return(invisible(list()))
  }

  ord <- order(cl_tab$BF, decreasing = TRUE)
  result <- list()
  for (ci in ord) {
    cid <- cl_tab$cluster[ci]
    comp <- if (!is.null(cl_tab$component)) cl_tab$component[ci] else ""
    nodes_str <- .sb_range_str(sort(unique(unlist(object$blocks[
      which(tab$cluster == cid & tab$flagged)]))))
    n_fb <- cl_tab$n_blocks[ci]

    cat("\n")
    cat(.sb_rule(sprintf("Cluster %d %s %s %s nodes %s %s %d flagged block%s",
                         cid, middot, comp, middot, nodes_str, middot, n_fb,
                         if (n_fb != 1L) "s" else "")), "\n")

    bidx <- which(tab$cluster == cid & tab$flagged)
    bf_vec <- exp(tab$logBF[bidx])
    bidx <- bidx[order(bf_vec, decreasing = TRUE)]

    pval_col <- if (spec) "p_spec" else "p_approx"
    headers <- c("Block", "Nodes", "BF", "\u03c1\u00b2", "p_univ")
    align   <- c("r", "l", "r", "r", "r")
    headers <- c(headers, pval_col); align <- c(align, "r")
    headers <- c(headers, "kappa_hat"); align <- c(align, "r")

    rows <- list(); block_data <- list()
    for (bi in bidx) {
      block_nodes <- .sb_range_str(object$blocks[[bi]])
      pval <- if (!is.null(tab[[pval_col]])) tab[[pval_col]][bi] else NA_real_
      r <- c(as.character(tab$block[bi]), block_nodes,
             .fmt_bf(exp(tab$logBF[bi])), .fmt_rho2(tab$rho2[bi]),
             .fmt_puniv(tab$p_univ[bi]), .fmt_pspec(pval))
      r <- c(r, .fmt_kappa(tab$kappa_hat[bi]))
      attr(r, "style") <- "red"
      rows <- c(rows, list(r))
      d <- data.frame(block = tab$block[bi],
                      nodes = .compact_range(object$blocks[[bi]]),
                      BF = exp(tab$logBF[bi]), rho2 = tab$rho2[bi],
                      p_univ = tab$p_univ[bi], stringsAsFactors = FALSE)
      d[[pval_col]] <- pval
      d$kappa_hat <- tab$kappa_hat[bi]
      block_data <- c(block_data, list(d))
    }
    .sb_print_table(headers, rows, align)
    if (!spec)
      cat(.sb_style("  p_approx: Gaussian approximation at the mode; can be too small for low counts.", "dim"), "\n")
    result[[as.character(cid)]] <- do.call(rbind, block_data)
  }
  invisible(result)
}
