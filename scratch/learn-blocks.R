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

adj <- LGMdiag:::sb_adjacency(Q)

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
##  STEP 2: Automatic blocks (sb_blocks_auto)
##
##  The standard entry point. Loops over all latent components, builds
##  correlation-based blocks via the internal LGOCV builder.
##  This is what strain_test() calls when blocks = NULL (default).
## =========================================================================

cat("=== STEP 2: Automatic blocks (sb_blocks_auto) ===\n\n")

blocks_all <- sb_blocks_auto(parts)
cat("sb_blocks_auto: all components in one call:\n")
cat("  Total blocks:", length(blocks_all), "\n")
cat("  Components:", paste(unique(attr(blocks_all, "component")), collapse = ", "), "\n")
info <- attr(blocks_all, "info")
cat("  d per block:", paste(info$d, collapse = ", "), "\n\n")


## =========================================================================
##  STEP 3: How it works internally
##
##  For each component, the LGOCV builder:
##  1. Computes the prior correlation between each node and its 2-hop
##     neighbours (via the INLA selected inverse)
##  2. Grows a block by adding the most correlated nodes first
##  3. Stops when d = |V| - rank(C_V) >= d_target and the pivot is admissible
##  4. Deduplicates identical blocks
##
##  For RW1 with sum-to-zero, the constraint eats one direction:
##  a block of 4 nodes has d = 4 - 1 = 3.
## =========================================================================

cat("=== STEP 3: How the LGOCV builder works ===\n\n")

## For scale-only models (Q = tau*R + c*I), the builder auto-detects
## this from the first two hyperparameter configs. For non-scale-only
## models, supply Qprior0 from sb_Qprior_at_theta0().

## For the noise (iid), all off-diagonals are zero -> random partition:
noise_blocks <- blocks_all[attr(blocks_all, "component") == "noise"]
cat("Noise blocks (iid -> random partition of size 3):\n")
for (i in seq_along(noise_blocks)) {
  cat(sprintf("  block %2d: {%s}\n", i, paste(noise_blocks[[i]], collapse = ", ")))
}
cat("\n")


## =========================================================================
##  STEP 4: Validation
##
##  strain_test() validates user-supplied blocks internally.
##  The checks:
##  - indices in range? blocks not too big?
##  - d >= 1 for every block?
##  - no block straddles two latent components?
##  - no block equals a whole component?
## =========================================================================

cat("=== STEP 4: Validation ===\n\n")

good <- list(sp_idx[1:4], sp_idx[5:8])
suppressMessages(val <- LGMdiag:::sb_validate_blocks(good, parts))
cat("Good blocks:\n")
cat("  ok:", val$ok, "\n")
cat("  problems:", if (length(val$problems)) val$problems else "none", "\n\n")

bad <- list(c(sp_idx[28:30], noise_idx[1:3]))
suppressMessages(val_bad <- LGMdiag:::sb_validate_blocks(bad, parts))
cat("Bad block (straddles spatial and noise):\n")
cat("  ok:", val_bad$ok, "\n")
cat("  problems:", val_bad$problems, "\n\n")

suppressMessages(val_whole <- LGMdiag:::sb_validate_blocks(list(sp_idx), parts))
cat("Whole-component block:\n")
cat("  ok:", val_whole$ok, "\n")
cat("  problems:", val_whole$problems, "\n\n")


## =========================================================================
##  STEP 5: Merging adjacent blocks
##
##  The extension's conjugate tilt requires non-adjacent blocks.
##  sb_merge_adjacent fuses overlapping or Q-adjacent blocks.
## =========================================================================

cat("=== STEP 5: Merging adjacent blocks ===\n\n")

b1 <- sp_idx[1:4]
b2 <- sp_idx[3:6]    # overlaps with b1
b3 <- sp_idx[10:13]  # far away
blocks_to_merge <- list(b1, b2, b3)

cat("Before merge:\n")
for (i in seq_along(blocks_to_merge)) {
  cat(sprintf("  block %d: {%s}\n", i, paste(blocks_to_merge[[i]], collapse = ", ")))
}

merged <- LGMdiag:::sb_merge_adjacent(blocks_to_merge, Q)
cat("\nAfter merge:\n")
for (i in seq_along(merged)) {
  cat(sprintf("  block %d: {%s}\n", i, paste(merged[[i]], collapse = ", ")))
}
cat("  (blocks 1 and 2 overlapped, so they were fused)\n\n")


## =========================================================================
##  STEP 6: The standard workflow
##
##  strain_test() with blocks = NULL (default) calls sb_blocks_auto.
##  Pass a list of blocks to use your own.
## =========================================================================

cat("=== STEP 6: Standard workflow ===\n\n")

res <- strain_test(parts)              # auto blocks
cat("Auto blocks:\n")
print(res)
cat("\n")

res2 <- strain_test(parts, blocks = list(sp_idx[1:4], sp_idx[10:13]))
cat("User-supplied blocks:\n")
print(res2)
