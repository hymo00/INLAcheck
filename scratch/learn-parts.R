## learn-parts.R -- Walk through parts.R line by line.
## Run in RStudio with Ctrl+Enter. Each section maps to specific lines in parts.R.

library(Matrix)
devtools::load_all()

## =========================================================================
## SETUP: a simple model where we know everything analytically.
## y_i = x_i + e_i,  x ~ RW1(tau_x),  e ~ N(0, 1/tau_e)
## Posterior: N(mu, P^{-1}),  P = Q + tau_e * I,  mu = P^{-1}(tau_e * y)
## =========================================================================
set.seed(42)
n <- 50
tau_x <- 2
tau_e <- 4
Q <- tau_x * crossprod(diff(Diagonal(n)))   # RW1 prior precision (n x n, sparse, singular)
x_true <- cumsum(rnorm(n, sd = 1 / sqrt(tau_x)))
y <- x_true + rnorm(n, sd = 1 / sqrt(tau_e))

P <- Q + Diagonal(n, tau_e)                  # posterior precision (full rank)
mu <- as.numeric(solve(P, tau_e * y))         # posterior mean

## =========================================================================
## SECTION A: what sb_fit_parts() receives (parts.R lines 29-31)
##
## It takes lists because in general there are K integration nodes, each
## with its own (Qprior, Qpost, mu). Here K = 1 (fixed hyperparameters).
## =========================================================================
Qprior_list <- list(Q)     # one prior precision per node
Qpost_list  <- list(P)     # one posterior precision per node
mu_list     <- list(mu)    # one posterior mean per node
weights     <- 1            # one weight (trivially 1)

## =========================================================================
## SECTION B: what sb_fit_parts() does internally (parts.R lines 32-65)
##
## Step 1 (line 33): validate inputs -- lengths match, weights nonneg.
## =========================================================================
K <- length(Qprior_list)
stopifnot(length(Qpost_list) == K, length(mu_list) == K)
cat("K =", K, "integration nodes\n")
cat("n =", nrow(Q), "latent dimensions\n")

## =========================================================================
## Step 2 (line 36): force every precision to sparse symmetric format.
## INLA sometimes stores only one triangle; this guarantees full symmetry.
## =========================================================================
Q_sym <- forceSymmetric(as(Q, "CsparseMatrix"))
P_sym <- forceSymmetric(as(P, "CsparseMatrix"))

## Verify: the original and symmetrised are identical
max(abs(Q_sym - Q))   # 0

## =========================================================================
## Step 3 (line 40): precompute the Cholesky factor of each Qpost.
##
## This is THE expensive step -- done once, reused by every block.
## L L' = P, so solving P^{-1} B = L'^{-1} (L^{-1} B): two triangular solves.
## =========================================================================
L <- Cholesky(P_sym, LDL = FALSE, super = NA)

## L is a sparse Cholesky object. It's NOT a dense triangle -- it uses a
## fill-reducing permutation internally so the factor stays sparse.
cat("Cholesky class:", class(L), "\n")

## =========================================================================
## Step 4 (line 41): normalise the integration weights.
## With K = 1 this is trivial. With K > 1, nodes where the hyperparameter
## posterior is high get more weight.
## =========================================================================
w <- weights / sum(weights)
cat("Normalised weights:", w, "\n")

## =========================================================================
## Step 5 (lines 43-58): handle constraints (if any).
##
## For an intrinsic model (e.g. RW1 with sum-to-zero), constr = A where
## A x = 0. The posterior covariance must be kriging-corrected:
##   Sigma_c = Sigma - Sigma A' (A Sigma A')^{-1} A Sigma
##
## The precomputed pieces (line 55-57):
##   SAt      = Sigma A'           (solve with L)
##   ASAt_inv = (A Sigma A')^{-1}  (small dense inverse)
##
## Here constr = NULL so none of this runs. Uncomment below to see it:
## =========================================================================

## -- Uncomment to see the constrained case --
# Acon <- matrix(1, 1, n)   # sum-to-zero constraint
# SAt <- as.matrix(solve(L, t(Acon)))
# ASAt_inv <- solve(Acon %*% SAt)
# cat("kriging pieces ready: SAt is", nrow(SAt), "x", ncol(SAt), "\n")

## =========================================================================
## Step 6 (lines 60-65): assemble the sb_parts object.
## It's a named list with class "sb_parts".
## =========================================================================
parts <- sb_fit_parts(Qprior_list, Qpost_list, mu_list, weights,
                      likelihood = "gaussian")

## What's inside:
names(parts)
#  Qprior, Qpost, factors, D, mu, mu0, w, K, n, constr, kriging, theta, likelihood
#  (D is new: D[[k]] = Qpost[[k]] - Qprior[[k]], the data curvature per node)

## =========================================================================
## SECTION C: sb_sigma_times() -- the ONLY place the covariance is touched.
## (parts.R lines 72-79)
##
## It computes Sigma %*% B by solving L L' x = B (two triangular solves).
## If constraints exist, it subtracts the kriging correction.
## =========================================================================

## Pick a block V and form the right-hand side B = Qprior[, V].
## This is what the pivot (pivot.R) will ask for: Sigma %*% Q[, V].
V <- 20:23
B <- as.matrix(parts$Qprior[[1]][, V])
cat("B is", nrow(B), "x", ncol(B), "-- only", length(V), "columns, not all n\n")

## The package way: sparse solve, never forms the n x n Sigma
SB_fast <- LGMdiag:::sb_sigma_times(parts, 1, B)

## What this does internally (line 73):
##   solve(factors[[k]], B)  =  L'^{-1} (L^{-1} B)  =  P^{-1} B
SB_manual <- as.matrix(solve(L, B))

cat("Match:", max(abs(SB_fast - SB_manual)), "\n")  # ~0

## Compare with the brute-force n x n inverse (DON'T do this for large n):
Sigma_full <- solve(as.matrix(P))
SB_brute <- Sigma_full %*% as.matrix(B)
cat("Brute-force match:", max(abs(SB_fast - SB_brute)), "\n")  # ~1e-12

## KEY POINT: SB_fast gives us the 4 columns of Sigma we need (Sigma[, V]
## weighted by Q) without ever forming the other n-4 columns. For n = 50
## this doesn't matter; for n = 50000 it's the difference between seconds
## and hours.

## =========================================================================
## SECTION D: parts$D -- the data curvature (likelihood precision).
##
## sb_fit_parts() computes D_k = Qpost_k - Qprior_k for each node k
## and stores it in parts$D[[k]]. This is the information the data
## contributes at node k. For a Gaussian likelihood, D = tau_e * I
## (diagonal, constant). For non-Gaussian, D varies across nodes and
## may have off-diagonals.
##
## D is used by the identity path (Q - D + D Sigma D) and by F(V):
## the block's "footprint" = V plus every node j where D[v,j] != 0
## for some v in V.
## =========================================================================

## For our model: D_k = tau_e * I, stored as a sparse matrix.
Dk <- parts$D[[1]]
cat("D class:", class(Dk), "\n")
cat("D diagonal unique values:", unique(round(Matrix::diag(Dk), 6)), "\n")  # all tau_e
cat("D max off-diagonal:", max(abs(Dk - Diagonal(n, Matrix::diag(Dk)))), "\n")  # 0
cat("Expected curvature:", tau_e, "\n")

## Verify by hand:
D_manual <- as.matrix(parts$Qpost[[1]] - parts$Qprior[[1]])
cat("D matches Qpost - Qprior?", max(abs(as.matrix(Dk) - D_manual)) < 1e-14, "\n")

## Safety: when D is exactly zero (Qpost == Qprior), raw@x is empty.
## The code guards this: thr = if(length(raw@x)) 1e-12*max(|raw@x|) else 0.
## Without the guard, max(numeric(0)) = -Inf would corrupt the threshold.

## F(V): the data footprint of a block. For Gaussian data with diagonal D,
## F(V) = V (observations only load on themselves). For models where an
## observation loads on several latent nodes (e.g. a likelihood factor
## connecting two nodes), F(V) expands beyond V.
Fv <- sort(unique(c(V, which(Matrix::colSums(abs(Dk[V, , drop = FALSE])) > 0))))
cat("F(V) for V =", paste(V, collapse = ":"), ":", paste(Fv, collapse = ", "), "\n")
cat("  F(V) = V because D is diagonal (Gaussian likelihood)\n")

## =========================================================================
## SECTION E: how downstream functions use sb_parts
##
## Everything in the package reads parts through three access paths:
##   1. parts$Qprior[[k]]  -- the prior precision (to build the whitening map)
##   2. parts$D[[k]]       -- the data curvature (to build F(V) and Psi)
##   3. sb_sigma_times(parts, k, B) -- covariance times a matrix (SQ solve path)
##
## The diagnostic has TWO paths for C_V = (Q Sigma Q)_{VV}:
##
##   THREE PATHS for Sigma (chosen automatically per node k):
##
##   1. DENSE SOLVE (n <= LGMdiag.dense_threshold, default 5000):
##        solve(Qpost[[k]]) -> full n x n Sigma, store as CsparseMatrix.
##        One O(n^3) factorisation per k; for n=200 this is ~0.01s vs
##        ~0.14s per inla.qinv call, so it dominates for small models.
##
##   2. SELECTED INVERSE (n > threshold, INLA available):
##        sb_selinv(Qpost, Fsets, MF) -> inla.qinv on the augmented pattern.
##        Only computes Sigma on the F(V) pairs needed. Wins for large n.
##
##   3. SQ SOLVE (fallback when INLA unavailable and n > threshold):
##        sb_sigma_times(parts, k, Q[,V]) per block -> one Cholesky solve each.
##
##   Once Sigma (or selected entries) are obtained, the identity path runs:
##     Triplet lookup: convert Q, D, Si to full symmetric triplets once per k,
##       then process blocks in chunks (default 50k, option LGMdiag.chunk):
##       .gather_blocks() extracts Q[V,V], D[V,V], D[F,V], Si[F,F] for the
##       chunk, the inner loop does only dense algebra, then the chunk's
##       submatrices are freed.  DSAt = D %*% kr$SAt precomputed once per k.
##     gk = Q(mu-mu0) precomputed once per node
##     sb_block_core(..., Psi=Psi, QVV=QVV, need_W=FALSE, gk=gk)
##
## All three give the same (a, d); strain_test picks automatically.
##
## The downstream arithmetic is the same either way:
##   inference.R: sb_M_node(a, d), sb_rho2(a), sb_pcert (spline-interpolated
##     per distinct d, exact only for flagged blocks), sb_pspec, sb_logbf_node
##   diagnose.R:  strain_test() loops over nodes/blocks, integrates over theta
## =========================================================================

## Quick demo: run one block through the pivot (this is what pivot.R does)
cr <- LGMdiag:::sb_block_core(parts, V, k = 1)
cat("\nBlock", paste(V, collapse = ":"), "\n")
cat("  pivot dimension m =", cr$m, "\n")
cat("  posterior mean b =", round(cr$b, 3), "\n")
cat("  spectrum a =", round(cr$a, 3), "(eigenvalues of I - C)\n")
cat("  rho2 =", round(LGMdiag:::sb_rho2(cr$a), 6), "\n")
cat("  M =", round(LGMdiag:::sb_M_node(cr$a, cr$d), 6), "\n")
