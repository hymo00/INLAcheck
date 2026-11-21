## learn-blocks.R -- Understanding how blocks work in LGMdiag
##
## A "block" = a subset of indices in Q that you diagnose together.
## Blocks must come from model geometry (the graph of Q), not from data.

library(INLA)
library(Matrix)
library(LGMdiag)
devtools::load_all()


## =========================================================================
##  SETUP: same multi-component model from learn-inla.R
## =========================================================================

set.seed(42)
n <- 30
x_true <- cumsum(rnorm(n, sd = 0.5))
y <- x_true + rnorm(n, sd = 1)

dat <- data.frame(y = y, spatial = 1:n, noise = 1:n)
fit <- inla(y ~ 1 + f(spatial, model = "rw1", constr = TRUE)
                   + f(noise, model = "iid"),
            data = dat,
            control.compute = list(config = TRUE))

parts <- sb_from_inla(fit)
Q <- parts$Qprior[[1]]

cat("Model components:\n")
ct <- parts$contents
for (i in seq_along(ct$tag)) {
  cat(sprintf("  %-15s  Q rows %2d-%2d  (%d nodes)\n",
              ct$tag[i], ct$start[i],
              ct$start[i] + ct$length[i] - 1, ct$length[i]))
}
cat("\n")


## =========================================================================
##  STEP 1: The graph of Q
##
##  Q's sparsity pattern IS the graph. If Q[i,j] != 0, nodes i and j
##  are neighbours. sb_adjacency() reads this graph from Q.
## =========================================================================

cat("=== STEP 1: The graph of Q ===\n\n")

adj <- sb_adjacency(Q)

sp_idx <- sb_component_index(parts, "spatial")
cat("Spatial component indices:", sp_idx[1], "to", sp_idx[length(sp_idx)], "\n\n")

cat("Neighbours of spatial nodes (excluding self):\n")
for (node in sp_idx[1:5]) {
  nb <- setdiff(adj[[node]], node)
  cat(sprintf("  node %2d:  neighbours = {%s}\n",
              node, paste(nb, collapse = ", ")))
}
cat("  ...\n")
cat("  (each RW1 node connects to its left and right neighbour)\n\n")

noise_idx <- sb_component_index(parts, "noise")
cat("Noise component indices:", noise_idx[1], "to", noise_idx[length(noise_idx)], "\n")
cat("Neighbours of noise node", noise_idx[1], ": {",
    paste(adj[[noise_idx[1]]], collapse = ", "), "}\n")
cat("  (iid nodes are independent -- no neighbours within the component)\n\n")


## =========================================================================
##  STEP 2: Window blocks (sb_blocks_windows)
##
##  Simplest approach: chop a 1-d index vector into fixed-width windows.
##  Good for time series or 1-d spatial models like RW1.
## =========================================================================

cat("=== STEP 2: Window blocks ===\n\n")

blocks_w4 <- sb_blocks_windows(sp_idx, width = 4)
cat("Windows of width 4 (non-overlapping):\n")
for (i in seq_along(blocks_w4)) {
  cat(sprintf("  block %2d: {%s}\n", i, paste(blocks_w4[[i]], collapse = ", ")))
}

cat("\nWindows of width 6, step 3 (overlapping):\n")
blocks_overlap <- sb_blocks_windows(sp_idx, width = 6, step = 3)
for (i in seq_along(blocks_overlap)) {
  cat(sprintf("  block %2d: {%s}\n", i, paste(blocks_overlap[[i]], collapse = ", ")))
}
cat("\n")


## =========================================================================
##  STEP 3: Graph-grown blocks (sb_blocks_from_graph)
##
##  For non-1d models (2d spatial, irregular graphs), you can't just chop
##  windows. Instead, grow connected blocks on Q's graph.
## =========================================================================

cat("=== STEP 3: Graph-grown blocks ===\n\n")

blocks_graph <- sb_blocks_from_graph(Q, target_size = 5, idx = sp_idx)
cat("Graph-grown blocks (target_size = 5):\n")
for (i in seq_along(blocks_graph)) {
  cat(sprintf("  block %2d: {%s}\n", i, paste(blocks_graph[[i]], collapse = ", ")))
}
cat("\n")


## =========================================================================
##  STEP 4: Correlation-based blocks (sb_blocks_lgocv)
##
##  The new default block builder. For each node, it:
##  1. Computes the prior correlation between that node and all others
##  2. Grows a block by adding the most correlated nodes first
##  3. Stops when d = |V| - rank(C_V) >= d_target and the pivot is admissible
##  4. Deduplicates identical blocks
##
##  For the spatial component (RW1 with sum-to-zero), the constraint
##  eats one direction: a block of 4 nodes has d = 4 - 1 = 3.
## =========================================================================

cat("=== STEP 4: Correlation-based blocks (LGOCV) ===\n\n")

## sb_blocks_lgocv needs a data-independent prior precision to build blocks
## from. For scale-only models (Q = tau*R + c*I across configs), it detects
## this automatically: off-diagonals proportional, diagonal shift constant.
## This covers INLA's RW1/iid storage where Q(theta) = tau(theta)*R + c(theta)*I.
## For non-scale-only models, you must supply Qprior0 (sb_Qprior_at_theta0).
blocks_lgocv <- sb_blocks_lgocv(parts, "spatial", d_target = 3)
info <- attr(blocks_lgocv, "info")

cat("LGOCV blocks for spatial (d_target = 3):\n")
for (i in seq_along(blocks_lgocv)) {
  cat(sprintf("  block %2d: {%s}  m=%d, d=%d\n", i,
              paste(blocks_lgocv[[i]], collapse = ", "),
              info$m[i], info$d[i]))
}
cat("\n")

## sb_blocks_component is the shortcut that calls sb_blocks_lgocv:
blocks_auto <- sb_blocks_component(parts, "spatial")
cat("sb_blocks_component gives the same thing:\n")
cat("  identical?", identical(blocks_lgocv, blocks_auto), "\n\n")

## For the noise (iid), all off-diagonals are zero -> random partition:
blocks_noise <- sb_blocks_lgocv(parts, "noise", seed = 1)
cat("Noise blocks (iid -> random partition of size 3):\n")
for (i in seq_along(blocks_noise)) {
  cat(sprintf("  block %2d: {%s}\n", i, paste(blocks_noise[[i]], collapse = ", ")))
}
cat("\n")

## sb_blocks_auto: the shortcut for all components at once.
## This is what strain_test(parts, blocks = "auto") calls internally.
## It loops over components, skips Predictor/APredictor/length-1, and
## calls sb_blocks_lgocv for each.
blocks_all <- sb_blocks_auto(parts)
cat("sb_blocks_auto: all components in one call:\n")
cat("  Total blocks:", length(blocks_all), "\n")
cat("  Components:", paste(unique(attr(blocks_all, "component")), collapse = ", "), "\n\n")


## =========================================================================
##  STEP 5: Validation (sb_validate_blocks)
##
##  Before running the diagnostic, check that your blocks make sense:
##  - indices in range?
##  - blocks not too big?
##  - d >= 1 for every block?
##  - admissible conditional pivot at every hyperparameter config?
##  - no block straddles two latent components?
##  - no block equals a whole component?
## =========================================================================

cat("=== STEP 5: Validation ===\n\n")

good <- sb_blocks_windows(sp_idx, 4)
suppressMessages(val <- sb_validate_blocks(good, parts))
cat("Good blocks (windows on spatial):\n")
cat("  ok:", val$ok, "\n")
cat("  problems:", if (length(val$problems)) val$problems else "none", "\n")
cat("  notes:", val$notes, "\n\n")

bad <- list(c(sp_idx[28:30], noise_idx[1:3]))
suppressMessages(val_bad <- sb_validate_blocks(bad, parts))
cat("Bad block (straddles spatial and noise):\n")
cat("  ok:", val_bad$ok, "\n")
cat("  problems:", val_bad$problems, "\n\n")

## Whole-component block is rejected:
suppressMessages(val_whole <- sb_validate_blocks(list(sp_idx), parts))
cat("Whole-component block:\n")
cat("  ok:", val_whole$ok, "\n")
cat("  problems:", val_whole$problems, "\n\n")


## =========================================================================
##  STEP 6: Merging adjacent blocks (sb_merge_adjacent)
##
##  The extension's conjugate tilt requires non-adjacent blocks.
##  Two blocks are adjacent if they overlap OR if Q has nonzero entries
##  between them (i.e. they share an edge in the graph).
##  sb_merge_adjacent fuses such blocks into their union.
## =========================================================================

cat("=== STEP 6: Merging adjacent blocks ===\n\n")

b1 <- sp_idx[1:4]
b2 <- sp_idx[3:6]    # overlaps with b1
b3 <- sp_idx[10:13]  # far away, no overlap or adjacency
blocks_to_merge <- list(b1, b2, b3)

cat("Before merge:\n")
for (i in seq_along(blocks_to_merge)) {
  cat(sprintf("  block %d: {%s}\n", i, paste(blocks_to_merge[[i]], collapse = ", ")))
}

merged <- sb_merge_adjacent(blocks_to_merge, Q)
cat("\nAfter merge:\n")
for (i in seq_along(merged)) {
  cat(sprintf("  block %d: {%s}\n", i, paste(merged[[i]], collapse = ", ")))
}
cat("  (blocks 1 and 2 overlapped, so they were fused)\n\n")

b4 <- sp_idx[1:3]
b5 <- sp_idx[4:6]    # node 4 is a neighbour of node 3 in RW1
b6 <- sp_idx[20:22]
adj_blocks <- list(b4, b5, b6)

cat("Adjacent but non-overlapping:\n")
for (i in seq_along(adj_blocks)) {
  cat(sprintf("  block %d: {%s}\n", i, paste(adj_blocks[[i]], collapse = ", ")))
}

merged2 <- sb_merge_adjacent(adj_blocks, Q)
cat("\nAfter merge:\n")
for (i in seq_along(merged2)) {
  cat(sprintf("  block %d: {%s}\n", i, paste(merged2[[i]], collapse = ", ")))
}
cat("  (blocks 1 and 2 are neighbours in Q's graph, so they fuse too)\n")


## =========================================================================
##  STEP 7: Post-diagnosis utilities
##
##  sb_clusters:    group overlapping flagged blocks into clusters
##  sb_node_max_bf: for each node, the max BF across blocks containing it
## =========================================================================

cat("\n=== STEP 7: Post-diagnosis utilities ===\n\n")

## Suppose blocks 1, 2, 4 are flagged (1 and 2 overlap, 4 is separate)
example_blocks <- list(sp_idx[1:4], sp_idx[3:6], sp_idx[8:11], sp_idx[15:18])
cl <- sb_clusters(example_blocks, c(1L, 2L, 4L))
cat("Flagged blocks: 1, 2, 4\n")
cat("Cluster IDs:", cl, "\n")
cat("  (blocks 1 and 2 overlap -> same cluster; block 4 is separate)\n\n")

example_bf <- c(5.0, 12.3, 1.1, 0.8)
node_bf <- sb_node_max_bf(example_blocks, example_bf, parts$n)
cat("Max BF per node (first 20 nodes):\n")
cat(sprintf("  %s\n", paste(round(node_bf[1:20], 1), collapse = " ")))
cat("  (useful for spatial maps of evidence)\n")
