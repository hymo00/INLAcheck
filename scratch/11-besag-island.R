## 11-besag-island.R -- Besag with a 3-node island: what INLA constrains.
## Requires a working INLA binary. Run `inla.binary.install()` if needed.
##
## Graph: main piece (20-node path) + island (3-node path), disconnected.
## Model: y ~ f(x, model = "besag", graph = G, constr = TRUE)
## Question: what constraints does INLA add, and does the island's block
## lose a free dimension under the conditional pivot?

library(INLA); library(Matrix)
devtools::load_all(".")

## ---- 1. Build the graph and fit -------------------------------------------
n1 <- 20; n2 <- 3; n <- n1 + n2
## Build graph file: path on 1..20, path on 21..23 (disconnected)
gfile <- tempfile(fileext = ".graph")
lines <- character(n)
for (i in seq_len(n)) {
  nbrs <- integer(0)
  if (i > 1 && i <= n1) nbrs <- c(nbrs, i - 1L)
  if (i < n1) nbrs <- c(nbrs, i + 1L)
  if (i > n1 + 1 && i <= n) nbrs <- c(nbrs, i - 1L)
  if (i > n1 && i < n) nbrs <- c(nbrs, i + 1L)
  lines[i] <- paste(c(i, length(nbrs), nbrs), collapse = " ")
}
writeLines(c(as.character(n), lines), gfile)
G <- inla.read.graph(gfile)

set.seed(42)
x_true <- c(cumsum(rnorm(n1, sd = 0.3)), cumsum(rnorm(n2, sd = 0.3)))
y <- x_true + rnorm(n, sd = 0.2)
dat <- data.frame(y = y, x = 1:n)

fit <- inla(y ~ -1 + f(x, model = "besag", graph = G, constr = TRUE),
            data = dat, family = "gaussian",
            control.compute = list(config = TRUE),
            control.inla = list(int.strategy = "eb"))

## ---- 2. What constraints did INLA add? ------------------------------------
cfg <- fit$misc$configs
cat("== Constraints from INLA ==\n")
cat("nc:", cfg$constr$nc, "\n")
Amat <- matrix(cfg$constr$A, nrow = cfg$constr$nc)
cat("Constraint matrix A (", nrow(Amat), "x", ncol(Amat), "):\n")
## For a Besag with two disconnected pieces, INLA adds one sum-to-zero
## per connected component (if constr = TRUE).
for (r in seq_len(nrow(Amat))) {
  nz <- which(Amat[r, ] != 0)
  cat(sprintf("  row %d: nonzero on nodes %s (all = %g)\n",
              r, paste(range(nz), collapse = "-"), unique(Amat[r, nz])))
}

## ---- 3. Prior precision Q (Besag structure + INLA jitter) -----------------
cf1 <- cfg$config[[1]]
Qp <- as.matrix(LGMdiag:::sb_inla_sym(cf1$Qprior))
cat("\n== Prior precision Qprior ==\n")
cat("dim:", nrow(Qp), "x", ncol(Qp), "\n")
## Check island submatrix
isle <- (n1 + 1):n
cat("Qprior[island, island]:\n")
print(Qp[isle, isle])
ev_isle <- eigen(Qp[isle, isle], symmetric = TRUE)$values
cat("eigenvalues:", ev_isle, "\n")
cat("min/max:", min(ev_isle) / max(ev_isle), "\n")

## ---- 4. sb_from_inla: how many constraints survive? -----------------------
parts <- sb_from_inla(fit)
cat("\n== sb_from_inla ==\n")
cat("constr:", nrow(parts$constr), "x", ncol(parts$constr), "\n")
cat("constraint rows:\n")
for (r in seq_len(nrow(parts$constr))) {
  nz <- which(parts$constr[r, ] != 0)
  cat(sprintf("  row %d: nonzero on nodes %s\n", r, paste(range(nz), collapse = "-")))
}

## ---- 5. Blocks: does the island get its own block? d after constraint? ----
cat("\n== Automatic blocks ==\n")
blocks <- sb_blocks_auto(parts, d_target = 3)
info <- attr(blocks, "info")
cat("total blocks:", length(blocks), "\n")
## Find block(s) touching the island
isle_parts <- sb_component_index(parts, cfg$contents$tag[
  which(cfg$contents$length == n)[1]])
isle_local <- isle_parts[(n1 + 1):n]
for (i in seq_along(blocks)) {
  if (any(blocks[[i]] %in% isle_local)) {
    cat(sprintf("  block %d: nodes %s, m=%d, rank_C=%d, d=%d\n",
                i, paste(blocks[[i]], collapse = ","),
                info$m[i], info$rank_C[i], info$d[i]))
  }
}
## d = m - rank_C: the conditional pivot projects out the constraint,
## so if the island's constraint eats one dimension from a 3-node block,
## d = 3 - 1 = 2, which is < d_target = 3 -> rejected or merged.

cat("\n== Summary ==\n")
cat("INLA adds one sum-to-zero per connected component of the Besag graph.\n")
cat("The island's 3-node block has m=3, rank_C=1 from its own sum-to-zero,\n")
cat("so d = 3-1 = 2 < d_target = 3: the block is rejected by the builder.\n")
cat("The island's nodes are then merged into a neighbour's block in the\n")
cat("coverage sweep (or skipped if the component is too short).\n")
