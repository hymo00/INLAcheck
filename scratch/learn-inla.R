## learn-inla.R -- Understanding Q indexing in INLA
##
## Question: INLA's Q matrix and its "contents" have different sizes.
## Which components are in Q? Which aren't? How do you index into Q?

library(INLA)
library(Matrix)
library(LGMdiag)
devtools::load_all()


## =========================================================================
##  FIT: a model with three latent components
##
##    y ~ 1 + f(spatial, model="rw1", constr=TRUE) + f(noise, model="iid")
##
##  This gives us an intercept, an RW1, and an iid effect.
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


## =========================================================================
##  STEP 1: What INLA says is inside the model (contents)
## =========================================================================

cfg <- fit$misc$configs
ct  <- cfg$contents
Q   <- sb_inla_sym(cfg$config[[1]]$Q)

cat("=== STEP 1: contents vs Q ===\n\n")

cat("INLA's contents (its internal numbering of everything):\n")
for (i in seq_along(ct$tag)) {
  s <- ct$start[i]
  e <- s + ct$length[i] - 1
  cat(sprintf("  %-15s  indices %2d to %2d   (%d nodes)\n",
              ct$tag[i], s, e, ct$length[i]))
}
cat(sprintf("\n  Contents total: %d nodes\n",
            sum(ct$length)))

cat(sprintf("  Q dimension:    %d x %d\n\n",
            nrow(Q), ncol(Q)))

cat("These two numbers don't match. Why?\n\n")


## =========================================================================
##  STEP 2: The Predictor is NOT in Q
##
##  INLA's "Predictor" = the linear predictor eta_i.
##  It's deterministic: eta_i = intercept + spatial_i + noise_i.
##  Since it's just a sum of other things, it has no precision of its own.
##  INLA tracks it in contents but does NOT put it in Q.
##
##  Q holds only the stochastic components:
##    spatial (30) + noise (30) + intercept (1) = 61
## =========================================================================

cat("=== STEP 2: What's in Q and what's not ===\n\n")

for (i in seq_along(ct$tag)) {
  s <- ct$start[i]
  e <- s + ct$length[i] - 1
  if (ct$tag[i] == "Predictor") {
    cat(sprintf("  %-15s  contents %2d-%2d   NOT in Q (deterministic)\n",
                ct$tag[i], s, e))
  } else {
    cat(sprintf("  %-15s  contents %2d-%2d   IN Q (stochastic)\n",
                ct$tag[i], s, e))
  }
}

in_Q <- sum(ct$length[ct$tag != "Predictor"])
cat(sprintf("\n  Stochastic nodes: %d  =  Q dimension: %d  ✓\n\n", in_Q, nrow(Q)))


## =========================================================================
##  STEP 3: Mapping contents indices to Q rows
##
##  The contents indices start at 1 with the Predictor.
##  Q rows start at 1 with the first stochastic component.
##  To go from a contents index to a Q row: subtract the Predictor length.
## =========================================================================

cat("=== STEP 3: Contents index -> Q row ===\n\n")

pred_n <- ct$length[ct$tag == "Predictor"]
cat(sprintf("  Predictor has %d nodes (contents 1-%d)\n", pred_n, pred_n))
cat(sprintf("  Rule: Q_row = contents_index - %d\n\n", pred_n))

for (i in seq_along(ct$tag)) {
  s <- ct$start[i]
  e <- s + ct$length[i] - 1
  if (ct$tag[i] == "Predictor") {
    cat(sprintf("  %-15s  contents %2d-%2d  ->  (not in Q)\n",
                ct$tag[i], s, e))
  } else {
    cat(sprintf("  %-15s  contents %2d-%2d  ->  Q rows %2d-%2d\n",
                ct$tag[i], s, e, s - pred_n, e - pred_n))
  }
}


## =========================================================================
##  STEP 4: Verify by looking at the actual Q blocks
## =========================================================================

cat("\n\n=== STEP 4: What each block looks like in Q ===\n")

for (i in seq_along(ct$tag)) {
  if (ct$tag[i] == "Predictor") next

  q_start <- ct$start[i] - pred_n
  q_end   <- q_start + ct$length[i] - 1
  Qsub    <- Q[q_start:q_end, q_start:q_end, drop = FALSE]

  cat(sprintf("\n  %s  (Q rows %d-%d, %dx%d)\n",
              ct$tag[i], q_start, q_end, nrow(Qsub), ncol(Qsub)))

  m <- min(5, nrow(Qsub))
  print(round(as.matrix(Qsub[1:m, 1:m]), 3))
}

cat("\n")
cat("spatial:    tridiagonal  (RW1 -- each node linked to neighbours)\n")
cat("noise:     diagonal     (iid -- nodes are independent)\n")
cat("Intercept: 1x1 scalar   (one fixed-effect coefficient)\n")


## =========================================================================
##  STEP 5: Extract Q for just one latent component
##
##  Say you want Q_spatial -- the 30x30 precision for the RW1.
##  Find "spatial" in contents, map to Q rows, and slice.
## =========================================================================

cat("\n=== STEP 5: Extracting Q for a single component ===\n\n")

## Find the component by name
tag_name <- "spatial"
idx <- which(ct$tag == tag_name)
q_rows <- (ct$start[idx] - pred_n):(ct$start[idx] - pred_n + ct$length[idx] - 1)

cat(sprintf("Component '%s': contents %d-%d -> Q rows %d-%d\n",
            tag_name, ct$start[idx], ct$start[idx] + ct$length[idx] - 1,
            min(q_rows), max(q_rows)))

## Slice Q to get just the spatial block
Q_spatial <- Q[q_rows, q_rows, drop = FALSE]
cat(sprintf("Q_spatial: %dx%d\n\n", nrow(Q_spatial), ncol(Q_spatial)))
print(round(as.matrix(Q_spatial[1:6, 1:6]), 3))

## Same for noise
tag_name <- "noise"
idx <- which(ct$tag == tag_name)
q_rows <- (ct$start[idx] - pred_n):(ct$start[idx] - pred_n + ct$length[idx] - 1)
Q_noise <- Q[q_rows, q_rows, drop = FALSE]

cat(sprintf("\nQ_noise: %dx%d  (should be diagonal)\n", nrow(Q_noise), ncol(Q_noise)))
print(round(as.matrix(Q_noise[1:6, 1:6]), 3))

## Also check: are there off-diagonal connections BETWEEN components?
## i.e. does the spatial block interact with the noise block in Q?
tag_s <- which(ct$tag == "spatial")
tag_n <- which(ct$tag == "noise")
rows_s <- (ct$start[tag_s] - pred_n):(ct$start[tag_s] - pred_n + ct$length[tag_s] - 1)
rows_n <- (ct$start[tag_n] - pred_n):(ct$start[tag_n] - pred_n + ct$length[tag_n] - 1)
Q_cross <- Q[rows_s, rows_n, drop = FALSE]
cat(sprintf("\nCross-block (spatial x noise): nnz = %d", Matrix::nnzero(Q_cross)))
cat("  (0 = components are conditionally independent in the prior)\n")
