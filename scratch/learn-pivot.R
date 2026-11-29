## learn-pivot.R -- Walk through pivot.R step by step using a live INLA fit.
##
## Run each section one at a time in RStudio (Ctrl+Enter line by line).
## After each section there's a cat() that tells you what to look at.
##
## Sections A-E: what the DIAGNOSTIC needs (Steps 2-7: M, kappa_hat, rho2, BF)
## Section  F:   what the EXTENSION needs (Steps 11-13: tilted posteriors)
## Section  G:   compare manual vs sb_block_core()

library(INLA)
library(Matrix)

## =========================================================================
##
##  PART 1: WHAT THE DIAGNOSTIC NEEDS
##  Everything downstream (M, kappa_hat, rho2, p_cert, BF) uses only (a, d).
##
## =========================================================================

## =========================================================================
## A. Fit a simple model: Gaussian likelihood, RW1 latent field, n = 8.
## =========================================================================

set.seed(42)
n <- 8
x_true <- cumsum(rnorm(n, sd = 0.5))
y <- x_true + rnorm(n, sd = 1)

fit <- inla(y ~ -1 + f(idx, model = "rw1", constr = FALSE),
            data = data.frame(y = y, idx = 1:n),
            control.compute = list(config = TRUE))

## Extract the ingredients that sb_fit_parts would store.
cfg   <- fit$misc$configs$config[[1]]   # first (and here only) node
Qpr   <- as.matrix(forceSymmetric(cfg$Qprior))   # prior precision Q  (n x n)
Qpo   <- as.matrix(forceSymmetric(cfg$Q))         # posterior precision Q + D  (n x n)
mu    <- cfg$mean                                  # posterior mean

cat("=== A. The fit ===\n")
cat("n =", n, "\n")
cat("Prior precision Q (8x8, tridiagonal RW1):\n"); print(round(Qpr, 2))
cat("Posterior precision Qpost (Q + D, D = noise precision * I):\n"); print(round(Qpo, 2))
cat("Posterior mean mu:\n"); cat(round(mu, 4), "\n\n")

## =========================================================================
## B. Pick a block V = {3,4,5} (three consecutive nodes).
## =========================================================================

V <- 3:5
m <- length(V)

cat("=== B. Block V ===\n")
cat("V =", V, " (m =", m, ")\n")
cat("Q_VV (the m x m sub-block of Q):\n")
QVV <- Qpr[V, V]
print(round(QVV, 2))
cat("\n")

## =========================================================================
## C. The whitening map T  (marginal pivot, no constraints).
##    T = Q_VV^{-1/2}      (m x m)
##
## This is what sb_pivot_map() returns. It whitens the block so that
## under the prior, X = T (Q(x - mu0))_V ~ N(0, I_m).
## =========================================================================

## Eigen-decompose Q_VV
ev_QVV <- eigen(QVV, symmetric = TRUE)
cat("=== C. Building T = Q_VV^{-1/2} ===\n")
cat("Eigenvalues of Q_VV:", round(ev_QVV$values, 4), "\n")
cat("All positive? ->", all(ev_QVV$values > 0), " (block is admissible)\n")

## Q_VV^{-1/2} = U diag(1/sqrt(lambda)) U'
Tmap <- ev_QVV$vectors %*% (t(ev_QVV$vectors) / sqrt(ev_QVV$values))

cat("T (the whitening map, 3x3):\n"); print(round(Tmap, 4))

## Verify: T Q_VV T = I  (whitening property)
check <- Tmap %*% QVV %*% Tmap
cat("T Q_VV T (should be I):\n"); print(round(check, 10))
cat("\n")

## =========================================================================
## D. Posterior of the pivot: b and C.
##    F = Q_{.V} T'          (n x m)  -- maps x into pivot space
##    b = F'(mu - mu0)       posterior mean of X     (m-vector)
##    C = F' Sigma F         posterior covariance     (m x m)
##    A = I - C              "attenuation matrix"     (m x m)
##
## Note: Q_{.V} means all rows, columns V. The code stores columns
## because sparse column extraction is fast. When we need Q_{V.}
## (rows V, all columns), we transpose: t(Q_{.V}) = Q_{V.} since Q
## is symmetric.
##
## Sigma (the posterior covariance) is never formed as a dense matrix
## in the package. sb_sigma_times() solves with the Cholesky factor.
## Here we form Sigma explicitly (small n) so you can see it.
## =========================================================================

mu0 <- rep(0, n)   # prior mean (zero for RW1)

QcV <- Qpr[, V]         # Q_{.V}: all rows, columns V of Q  (n x m)
Fmat <- QcV %*% t(Tmap)  # F = Q_{.V} T'                      (n x m)

Sigma <- solve(Qpo)      # posterior covariance (DENSE -- only for learning!)

## b = F'(mu - mu0):  same as T Q_{V.} (mu - mu0)
b <- as.numeric(t(Fmat) %*% (mu - mu0))

## C = F' Sigma F:  posterior covariance of the pivot
C <- t(Fmat) %*% Sigma %*% Fmat
C <- (C + t(C)) / 2      # force exact symmetry

cat("=== D. Posterior of the pivot ===\n")
cat("b = F'(mu - mu0):  posterior mean of X\n")
cat("  b =", round(b, 4), "\n")
cat("C = F' Sigma F:  posterior covariance of X\n")
print(round(C, 4))

A <- diag(m) - C
cat("A = I - C:  attenuation matrix\n")
print(round(A, 4))
cat("\n")

## =========================================================================
## E. Eigen-decompose -> (a, d): the two vectors the diagnostic needs.
##    a = eigenvalues of A     (how informative each direction is)
##    d = U'b                  (posterior mean in the eigenbasis)
##
## EVERYTHING in Steps 2-7 is a closed-form function of (a, d):
##   M         = sum of f(a_j, d_j)       the statistic
##   kappa_hat = g(a, d)                  attenuated excess kurtosis
##   rho2      = h(a)                     informativeness
##   p_cert    = from M and m             conservative certificate
##   BF        = from (a, d) and gamma    Bayes factor
## =========================================================================

ev <- eigen(C, symmetric = TRUE)
a <- 1 - ev$values    # eigenvalues of A
U <- ev$vectors
d_vec <- as.numeric(crossprod(U, b))  # U'b: b in the eigenbasis

cat("=== E. The two vectors the diagnostic needs ===\n")
cat("a =", round(a, 4), "\n")
cat("  a near 1 = data very informative for that direction\n")
cat("  a near 0 = data uninformative (posterior ~ prior)\n")
cat("d = U'b:", round(d_vec, 4), "  (posterior mean in eigenbasis)\n")
cat("\nThis is where the diagnostic stops. Everything else is arithmetic on (a, d).\n\n")


## =========================================================================
##
##  PART 2: WHAT THE EXTENSION NEEDS (Steps 11-13)
##  W and F -- only used in extension.R for the conjugate tilt.
##
## =========================================================================

## =========================================================================
## F. W = Sigma F  and  F = Q_{.V} T'.
##
##    W (n x m) = posterior Cov(x, X).
##    Row i of W tells you how much node i co-moves with the pivot.
##
##    When the extension tilts the block scale by s, the tilted posterior is:
##      mu_tilted    = mu    - W Xi_s b
##      Sigma_tilted = Sigma - W Xi_s W'
##    where Xi_s = U diag((1-s)/(1+(s-1)*a_j)) U'
##
##    So W is how the scale change propagates from the block to every node.
##    It's computed for free during sb_block_core() and stored for later.
## =========================================================================

W <- Sigma %*% Fmat     # W = Sigma F = Cov(x, X)            (n x m)

cat("=== F. Extension quantities: W and F ===\n")
cat("W = Sigma F  (posterior Cov(x, X), n x m = 8 x 3):\n")
print(round(W, 4))
cat("Largest values in/near block V={3,4,5}, decays away from it.\n\n")

## Quick demo: tilt the block scale by s = 2 (double the variance).
s <- 2
Xi_s <- U %*% diag((1 - s) / (1 + (s - 1) * a)) %*% t(U)
mu_tilted <- mu - W %*% Xi_s %*% b
cat("Tilted posterior mean (s=2, block variance doubled):\n")
cat("  original:", round(mu, 4), "\n")
cat("  tilted:  ", round(mu_tilted, 4), "\n")
cat("  diff:    ", round(mu_tilted - mu, 4), "\n")
cat("Change is concentrated near block V={3,4,5}.\n\n")


## =========================================================================
##
##  PART 3: VERIFY AGAINST THE PACKAGE
##
## =========================================================================

## =========================================================================
## G. What sb_block_core() returns -- compare with our manual computation.
## =========================================================================

library(LGMdiag)

parts <- sb_fit_parts(
  Qprior  = list(as(Qpr, "CsparseMatrix")),
  Qpost   = list(as(Qpo, "CsparseMatrix")),
  mu      = list(mu),
  weights = 1
)

core <- sb_block_core(parts, V, k = 1L, pivot = "marginal")

cat("=== G. Compare manual vs sb_block_core() ===\n")
cat("b matches?", max(abs(core$b - b)) < 1e-10, "\n")
cat("a matches?", max(abs(core$a - a)) < 1e-10, "\n")
cat("d matches?", max(abs(core$d - d_vec)) < 1e-10, "\n")
cat("C matches?", max(abs(core$C - C)) < 1e-10, "\n")
cat("W matches?", max(abs(core$W - W)) < 1e-10, "\n")

cat("\nSummary:\n")
cat("  Diagnostic (Steps 2-7) needs: (a, d) only\n")
cat("  Extension  (Steps 11-13) also needs: W, F\n")
cat("  sb_block_core() computes all of them in one pass.\n")
