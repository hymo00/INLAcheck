## learn-diagnose.R -- Walk through diagnose.R.
##
## diagnose.R is the entry point: strain_test() loops over blocks and nodes,
## calls everything from pivot.R and inference.R, integrates over
## hyperparameters, and returns the final table.
##
## PART 1 (A-D): strain_test() internals, manually reproduced
## PART 2 (E):   flagging and reporting -- BF-based, cluster table
## PART 3 (F):   verify against the package
devtools::load_all()
library(INLA)
library(Matrix)
library(LGMdiag)

rm(list = ls())
## =========================================================================
##
##  SETUP: Fit a model with MULTIPLE hyperparameter nodes (K > 1).
##  strain_test integrates over these nodes -- that's its main job.
##
## =========================================================================

set.seed(42)
n <- 200
x_true <- cumsum(rnorm(n, sd = 0.5))
y <- x_true + rnorm(n, sd = 1)

fit <- inla(y ~ -1 + f(idx, model = "rw1", constr = FALSE),
            data = data.frame(y = y, idx = 1:n),
            control.compute = list(config = TRUE))

parts <- sb_from_inla(fit)

cat("=== Setup ===\n")
cat("n =", parts$n, "\n")
cat("K =", parts$K, " hyperparameter nodes\n")
cat("weights w =", round(parts$w, 4), "\n")
cat("  Most nodes have tiny weight; a few dominate.\n")
cat("  The modal node (largest weight) is k =", which.max(parts$w), "\n\n")


## =========================================================================
##
##  PART 1: WHAT strain_test() DOES INTERNALLY
##
## =========================================================================

## =========================================================================
## A. Predeclare blocks.
##    Blocks must be fixed from the model geometry BEFORE seeing data.
##    Here: sliding windows of width 4.
## =========================================================================

blocks <- sb_blocks_windows(1:n, width = 4, step = 2)

cat("=== A. Predeclared blocks ===\n")
cat("Number of blocks N =", length(blocks), "\n")
for (i in seq_along(blocks)) cat("  Block", i, ":", blocks[[i]], "\n")
cat("\n")


## =========================================================================
## B. The double loop: for each node k, for each block i.
##    At each (k, i): call sb_block_core -> get (a, d) -> compute M, rho2, BF.
##    This is the inner engine of strain_test().
## =========================================================================

K <- parts$K
N <- length(blocks)
w <- parts$w
gamma <- sb_gamma(kappa = 3)

## Storage: one value per (block, node)
Mk    <- matrix(NA, N, K)   # M at each (block, node)
rho2k <- matrix(NA, N, K)   # rho2 at each (block, node)
lBm   <- matrix(NA, N, K)   # log B(1/gamma) at each (block, node)
lBp   <- matrix(NA, N, K)   # log B(gamma) at each (block, node)

kmode <- which.max(w)        # modal node: p_spec evaluated here only
p_spec_mode <- rep(NA, N)

cat("=== B. The double loop ===\n")

for (k in seq_len(K)) {
  for (i in seq_len(N)) {
    V <- blocks[[i]]
    cr <- sb_block_core(parts, V, k, pivot = "marginal")

    Mk[i, k]    <- sb_M_node(cr$a, cr$d)
    rho2k[i, k] <- sb_rho2(cr$a)

    bf <- sb_logbf_node(cr$a, cr$d, gamma)
    lBm[i, k] <- bf[1]   # log B(1/gamma)
    lBp[i, k] <- bf[2]   # log B(gamma)
    
    ## p_spec only at the modal node (Gaussian likelihood)
    if (k == kmode) p_spec_mode[i] <- sb_pspec(Mk[i, k], cr$a)
  }
}

cat("Done:", N, "blocks x", K, "nodes =", N * K, "calls to sb_block_core.\n")
cat("M at block 1 across nodes: ", round(Mk[1, 1:min(5, K)], 4), "...\n")
cat("  Each node gives a different M because theta (and hence Q, Sigma) differ.\n")
cat("p_spec at modal node k =", kmode, ":", round(p_spec_mode[1:min(5, N)], 4), "...\n\n")


## =========================================================================
## C. Integrate over hyperparameters.
##    The final reported numbers are weighted averages over nodes.
##
##    Mbar = sum_k  w_k * M_k           (tower property: E[E[S|Y,theta]|Y])
##    BF   = sum_k  w_k * BF_k          (mixture of Bayes factors)
##    rho2 = sum_k  w_k * rho2_k        (average informativeness)
##
##    Then p_cert is computed from the INTEGRATED Mbar (not per-node).
## =========================================================================

## Mbar: weighted average of M across nodes
Mbar <- as.numeric(Mk %*% w)

## rho2: weighted average
rho2 <- as.numeric(rho2k %*% w)

## BF: for each block, combine the per-node BFs with weights
## This is done on the log scale to avoid overflow.
logBF <- numeric(N)
for (i in seq_len(N)) {
  ## log(sum_k w_k * B_minus_k) = logsumexp(log(w_k) + logB_minus_k)
  logB_minus_i <- logsumexp(log(w) + lBm[i, ])
  logB_plus_i  <- logsumexp(log(w) + lBp[i, ])

  ## BF = w- * B_minus + w+ * B_plus
  logBF[i] <- logsumexp(c(
    log(gamma / (gamma + 1)) + logB_minus_i,
    log(1 / (gamma + 1))    + logB_plus_i
  ))
}

## p_cert: from the integrated Mbar, not per-node.
## Inside strain_test, p_cert is spline-interpolated per distinct d
## (400-point log-spaced grid) for speed; exact sb_pcert is used only
## for flagged blocks (the ones shown in the cluster table).
## Here we show the exact computation for clarity:
dims <- sapply(blocks, length)   # m = |V| for marginal pivot
p_cert <- mapply(sb_pcert, Mbar, dims)

## kappa_hat
khat <- sb_kappa(Mbar, dims)

## P(H1 | Y): posterior probability of the non-Gaussian component
## Uses the predeclared prior pi1 (default 0.5) and the BF.
pi1 <- 0.5
BF  <- exp(logBF)
P_H1 <- pi1 * BF / ((1 - pi1) + pi1 * BF)

## rho2_mode: informativeness at the modal node (used for the rho2 guard)
rho2_mode <- rho2k[, kmode]

cat("=== C. Integrated results (what strain_test() reports) ===\n")
cat("Block  |  Mbar     khat    rho2    rho2_mode   p_cert    P_H1   p_spec\n")
cat("-------|-----------------------------------------------------------------\n")
rho2_floor <- 0.1
## C5: p_spec is set to NA when rho2_mode < rho2_floor (single threshold)
p_spec_display <- p_spec_mode
p_spec_display[rho2_mode < rho2_floor] <- NA
for (i in seq_len(N)) {
  r2_str <- sprintf("%9.2e", rho2_mode[i])
  if (rho2_mode[i] < rho2_floor) r2_str <- paste0("\033[31m", r2_str, "\033[0m")
  ps <- if (is.na(p_spec_display[i])) "    NA" else sprintf("%6.4f", p_spec_display[i])
  cat(sprintf("  %2d   | %7.4f  %6.3f  %6.4f  %s  %7.4f  %6.4f  %s\n",
              i, Mbar[i], khat[i], rho2[i], r2_str, p_cert[i], P_H1[i], ps))
}
cat("  (rho2_mode in \033[31mred\033[0m = below rho2_floor; p_spec = NA for weakly informed)\n\n")


## =========================================================================
## D. What each column means.
## =========================================================================

cat("=== D. Reading the table ===\n")
cat("
  Mbar       : integrated strain. Large = posterior radius exceeds chi^2_m.
  khat       : attenuated excess kurtosis. Underestimates truth by factor ~rho2.
  rho2       : informativeness. Near 0 = data can't see this block.
  rho2_mode  : informativeness at the modal node. Used for the weakly-informed
               guard: when below rho2_floor (0.1), the block is 'weakly informed'.
  p_cert     : conservative p-value. Valid for ANY likelihood.
               Computed from Mbar and m only -- no simulation.
  BF         : Bayes factor against the reciprocal mixture.
               When BF >= flag_bf (default 10), the block is FLAGGED.
  P_H1       : posterior probability of H1 (non-Gaussian).
               = pi1 * BF / ((1 - pi1) + pi1 * BF), with pi1 = 0.5 by default.
  p_spec     : spectral p-value at the modal node (Gaussian likelihood only).
               Exact at fixed theta; no doubling or averaging.
  D_conflict : sum(d^2/a) at the modal node. Diagnostic, not used for flagging.
  reading    : 'strain' / 'no strain (informed)' / 'weakly informed, not assessed'
  flagged    : TRUE when BF >= flag_bf
  cluster    : cluster id (flagged blocks that share nodes are grouped)

  Three-way reading:
    BF >= flag_bf + good rho2              -> strain detected (flagged)
    Low rho2 (< rho2_floor)               -> weakly informed (NOT 'Gaussian')
    Good rho2 + BF < flag_bf              -> no strain (informed)

  C5: rho2_floor is now the single threshold for both the weakly-informed
  reading AND the p_spec guard. p_spec = NA when rho2_mode < rho2_floor.

  C7: when blocks = 'auto', skipped components (predictor, single node,
  too short, error) are tracked and printed.
\n")


## =========================================================================
##
##  PART 2: FLAGGING AND REPORTING (v17 Step 10)
##
## =========================================================================

## =========================================================================
## E. Flagging is now built into strain_test(), not a separate function.
##    A block is flagged when BF >= flag_bf (default 10).
##    Flagged blocks that share nodes are grouped into clusters.
## =========================================================================

cat("=== E. Flagging and reporting ===\n")
cat("
  Flagging is BF-based: a block is flagged when BF >= flag_bf.
  This replaces the old three-category system (certified/evidence/spectral).

  strain_test() returns three tables:
    res$table    -- per-block (M, rho2, BF, flagged, reading, cluster, ...)
    res$nodes    -- per-node (max_BF, max_rho2, cluster); built vectorised
                    via tapply + order/duplicated, no per-block loop
    res$clusters -- per-cluster (best_block, peak_node, BF, rho2, ...)

  Accessors:
    sb_groups(res)                 -- all blocks
    sb_groups(res, flagged = TRUE) -- flagged blocks only
    sb_nodes(res)                  -- per-node summary
    sb_clusters_table(res)         -- cluster table
    plot(res)                      -- log10(max BF) vs node index
\n")

## Run it on our results
res <- strain_test(parts, blocks)
print(res)

cat("\n--- Flagged blocks ---\n")
print(sb_groups(res, flagged = TRUE))

cat("\n--- Per-node summary (first 10 rows) ---\n")
print(head(sb_nodes(res), 10))

cat("\n--- Cluster table ---\n")
print(sb_clusters_table(res))

cat("\nAggregate strain T =", round(sum(res$table$M), 4), "  (sum of all Mbar, descriptive)\n\n")
## =========================================================================
##
##  PART 3: VERIFY
##
## =========================================================================

## =========================================================================
## F. Compare our manual computation against strain_test().
## =========================================================================

tab <- res$table

cat("=== F. Manual vs strain_test() ===\n")
cat("Mbar matches? ", max(abs(Mbar - tab$M)) < 1e-8, "\n")
cat("rho2 matches? ", max(abs(rho2 - tab$rho2)) < 1e-8, "\n")
cat("logBF matches?", max(abs(logBF - tab$logBF), na.rm = TRUE) < 1e-8, "\n")
cat("p_cert matches?", max(abs(p_cert - tab$p_cert)) < 1e-8, "\n")
cat("P_H1 matches? ", max(abs(P_H1 - tab$P_H1), na.rm = TRUE) < 1e-8, "\n")
cat("flagged matches?", identical(tab$flagged, BF >= 10), "\n")
cat("p_spec NA guard?", all(is.na(tab$p_spec[tab$rho2_mode < 0.1]) | tab$rho2_mode[tab$rho2_mode < 0.1] >= 0.1), "\n")

cat("\nNew columns in the table:\n")
cat("  reading:    ", head(tab$reading, 3), "...\n")
cat("  flagged:    ", head(tab$flagged, 3), "...\n")
cat("  D_conflict: ", round(head(tab$D_conflict, 3), 4), "...\n")
cat("  n_obs_nodes:", head(tab$n_obs_nodes, 3), "...\n")

cat("\nThat's the whole pipeline:\n")
cat("  INLA fit -> parts -> blocks -> pivot (a,d) per (block,node)\n")
cat("  -> M, rho2, BF per (block,node) -> integrate over nodes\n")
cat("  -> p_cert from Mbar, BF from mixture, flag when BF >= flag_bf\n")
cat("  -> cluster flagged blocks -> sb_groups / sb_nodes / plot -> done.\n")

