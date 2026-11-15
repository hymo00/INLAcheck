## blocks.R -- predeclared block families (v17 Sec. "Predeclaration").
## Blocks are fixed from model geometry before the data are seen; blocks
## chosen after looking at the data carry no calibration.

#' Neighbour lists of the graph of Q.
#' @noRd
sb_adjacency <- function(Q) {
  Qs <- methods::as(Matrix::drop0(Q), "TsparseMatrix")
  split(Qs@j + 1L, factor(Qs@i + 1L, levels = seq_len(nrow(Q))))
}

#' Markov blanket of V: neighbours outside V.
#' @noRd
sb_boundary <- function(adj, V) setdiff(unique(unlist(adj[V], use.names = FALSE)), V)

#' Contiguous windows of an index vector
#'
#' @param idx latent indices in their natural order (time, 1-d space).
#' @param width window size.
#' @param step step between windows; `step < width` gives overlapping windows.
#' @return a list of integer vectors.
#' @export
sb_blocks_windows <- function(idx, width, step = width) {
  starts <- seq(1L, length(idx) - width + 1L, by = step)
  lapply(starts, function(s) as.integer(idx[s:(s + width - 1L)]))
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

#' Split a block into J contiguous predeclared sub-blocks
#'
#' Used by the sub-block tests of the extension and the region scale check
#' (prop:subblock).
#' @param V a block.
#' @param J number of pieces.
#' @export
sb_subblocks <- function(V, J = 2L) {
  J <- min(J, length(V))
  unname(split(as.integer(V), cut(seq_along(V), J, labels = FALSE)))
}

#' Validate a block family
#'
#' Checks index range, size, that every pivot is admissible under the chosen
#' pivot (v17 Step 1), and, when the fit carries component information, that
#' no block straddles two latent components.
#' @param blocks list of blocks.
#' @param parts an `sb_parts` object.
#' @param pivot as in [strain_test()].
#' @param max_size largest allowed block.
#' @return `list(ok, problems, notes)`.
#' @export
sb_validate_blocks <- function(blocks, parts, pivot = c("auto", "marginal", "conditional"),
                               max_size = 50L) {
  pivot <- sb_resolve_pivot(parts, match.arg(pivot))
  Q <- parts$Qprior[[1]]; n <- parts$n
  all_idx <- unlist(blocks); problems <- notes <- character(0)
  if (any(all_idx < 1 | all_idx > n)) problems <- c(problems, "block indices out of range")
  if (anyDuplicated(all_idx)) notes <- c(notes, "blocks overlap (allowed for diagnosis; merged in the extension)")
  if (any(lengths(blocks) > max_size))
    problems <- c(problems, sprintf("%d block(s) exceed max_size = %d",
                                    sum(lengths(blocks) > max_size), max_size))
  bad <- which(vapply(blocks, function(V)
    inherits(try(sb_pivot_map(Q[V, V, drop = FALSE], V, parts$constr, pivot), silent = TRUE), "try-error"), TRUE))
  if (length(bad))
    problems <- c(problems, sprintf("inadmissible %s pivot for block(s) %s", pivot,
                                    paste(utils::head(bad, 5), collapse = ", ")))
  if (!is.null(parts$contents)) {
    comp <- sb_block_component(parts, blocks)
    if (any(comp == "SPANS-COMPONENTS"))
      problems <- c(problems, sprintf("%d block(s) straddle two latent components",
                                      sum(comp == "SPANS-COMPONENTS")))
  }
  list(ok = !length(problems), problems = problems, notes = notes)
}

#' Merge blocks that overlap or are adjacent (Q_{V1 V2} != 0) into their
#' unions. Required by the extension: the product of tilts is only a proper
#' Gaussian for non-adjacent blocks (prop:multi).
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

#' Graph blocks inside one model component
#' @inheritParams sb_component_index
#' @param target_size block size to aim for.
#' @export
sb_blocks_component <- function(parts, tag, target_size = 4L) {
  sb_blocks_from_graph(parts$Qprior[[1]], target_size, idx = sb_component_index(parts, tag))
}

#' @noRd
sb_block_component <- function(parts, blocks) {
  ct <- parts$contents; ends <- ct$start + ct$length - 1L
  vapply(blocks, function(V) {
    hit <- which(vapply(seq_along(ct$tag), function(i) all(V >= ct$start[i] & V <= ends[i]), TRUE))
    if (length(hit) == 1L) ct$tag[hit] else "SPANS-COMPONENTS"
  }, "")
}
