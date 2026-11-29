## learn-lift.R -- tutorial: the lift-matrix decomposition and generic3 refits.
##
## Prerequisites: you understand the conditional pivot (learn-pivot.R)
## and strain_test output (learn-inference.R).

## ============================================================================
## PART 1: What problem does the lift solve?
## ============================================================================
##
## strain_test() told you *where* the Gaussian assumption breaks.
## Now you want to fix it -- let scale vary in the flagged region.
##
## Original prior:  Q = tau * R         (one global precision tau)
## Lifted prior:    Q(tau, s) = tau * [ C1 + (1/s) * C2 ]
##
## - s = 1 recovers the original: C1 + C2 = R (nothing changed)
## - s > 1 means the flagged region has *more* variance (looser)
## - s < 1 means less variance (tighter)
##
## sb_lift() gives you C1 and C2.  You feed them to INLA's generic3 model,
## which lets INLA estimate s from the data.

library(Matrix)
library(LGMdiag)

## ============================================================================
## PART 2: Build the lift by hand on a small RW1
## ============================================================================

## A 15-node RW1 with sum-to-zero constraint.
n <- 15
R <- LGMdiag:::rw1(n, 1)   # structure matrix (rank n-1)
A <- matrix(1, 1, n)        # sum-to-zero constraint
cat("R is", n, "x", n, "with", length(R@x), "nonzeros\n")

## Suppose nodes 5:10 are the flagged cluster.
V <- 5:10
cat("Block V =", paste(V, collapse = ","), "\n\n")

## Step 1: get the conditional pivot map T.
## T whitens R[V,V] *conditional* on the exterior (reduces rank by
## constraint dimension).  See learn-pivot.R for details.
piv <- LGMdiag:::sb_pivot_map(R[V, V], V, A, "conditional")
T_map <- piv$T
cat("T is", nrow(T_map), "x", ncol(T_map),
    "-- dimension reduced by", length(V) - nrow(T_map), "(constraint rank)\n")

## Step 2: build G = R[,V] * (T'T)^{-1} * R[V,].
## G captures the part of R that "lives on V" through the pivot.
RcV <- R[, V, drop = FALSE]
G <- forceSymmetric(as(RcV %*% crossprod(T_map) %*% t(RcV), "CsparseMatrix"))
G <- drop0(G, tol = 1e-12)

## Step 3: split R.
C1 <- drop0(R - G, tol = 1e-12)   # the part that doesn't scale
C2 <- G                             # the part that scales with 1/s

## Verify: C1 + C2 = R
cat("\nmax|C1 + C2 - R| =", max(abs(C1 + C2 - R)), "\n")

## Verify: both preserve the null space (ones vector for RW1).
ones <- rep(1, n)
cat("C1 * 1 =", max(abs(as.numeric(C1 %*% ones))), "\n")
cat("C2 * 1 =", max(abs(as.numeric(C2 %*% ones))), "\n")

## This is exactly what .sb_lift_matrices() does internally:
lm <- LGMdiag:::.sb_lift_matrices(R, V, constr = A)
cat("\nAgrees with .sb_lift_matrices?",
    max(abs(lm$C1 - C1)) < 1e-12 && max(abs(lm$C2 - C2)) < 1e-12, "\n")

## ============================================================================
## PART 3: The log-det identity -- why the lift is useful
## ============================================================================
##
## For model comparison you need log|Q(tau,s)| - log|Q(tau,1)|.
## The lift gives this analytically:
##
##   log|Q(tau,s)|* - log|Q(tau,1)|* = -d * log(s)
##
## where d = dim(V) - constraint_rank, and |.|* is the generalised
## determinant (product of nonzero eigenvalues).
##
## This means: the normalising constant of the lifted prior is known
## in closed form.  No numerical log-det needed.

d <- length(V) - 1L   # RW1 has 1 constraint (sum-to-zero)
cat("\nd =", d, "(effective dimension of the lifted block)\n")

gld <- function(M) {
  ev <- eigen(as.matrix(M), symmetric = TRUE, only.values = TRUE)$values
  sum(log(ev[ev > 1e-12]))
}
ld_R <- gld(R)

cat("\nlog-det identity check:\n")
for (s in c(0.3, 1, 2, 5)) {
  Qs <- C1 + C2 / s
  ld_Qs <- gld(Qs)
  predicted <- -d * log(s)
  actual    <- ld_Qs - ld_R
  cat(sprintf("  s = %.1f: predicted = %+.4f, actual = %+.4f, diff = %.2e\n",
              s, predicted, actual, abs(predicted - actual)))
}

## ============================================================================
## PART 4: What is INLA's generic3?
## ============================================================================
##
## generic3 is INLA's way of specifying a Gaussian prior from a list of
## structure matrices (Cmatrix) and per-matrix precisions (hyper).
##
##   Q = prec.common * sum_k  exp(theta_k) * Cmatrix[[k]]
##
## For us:
##   Cmatrix = list(C1, C2)
##   prec.common = tau              (overall precision, like the original)
##   exp(theta_1) = prec1 = 1       (fixed; C1 is not scaled)
##   exp(theta_2) = prec2 = 1/s     (free; this IS the scale parameter)
##
## So:  Q = tau * (1*C1 + (1/s)*C2) = tau * (C1 + C2/s)
##
## That's exactly the lifted prior.
##
## In the INLA formula this looks like:
##
##   f(idx, model = "generic3",
##     Cmatrix = list(C1, C2),
##     hyper = list(
##       prec1 = list(initial = 0, fixed = TRUE),   # exp(0)=1, locked
##       prec2 = list(prior = "gaussian", param = c(0, 1)),  # free: log(1/s) ~ N(0,1)
##       prec.common = list(prior = "loggamma", param = c(1, 0.00005))  # tau
##     ))
##
## The key mapping:
##   theta_2 = log(prec2) = log(1/s) = -log(s)
##   So if INLA's posterior mode for theta_2 is -1.5, then s = exp(1.5) ≈ 4.5
##
## To read s from the output:
##   prec2_median <- fit$summary.hyperpar["precision for Cmatrix[[2]]", "0.5quant"]
##   s_median <- 1 / prec2_median

## ============================================================================
## PART 5: Baseline vs free model
## ============================================================================
##
## To decide whether the extra scale parameter is needed, compare:
##
##   Baseline:  s = 1 (prec2 fixed at exp(0) = 1)
##   Free:      s estimated (prec2 has a prior)
##
## Both use generic3 with the same C1, C2.  The only difference is
## whether prec2 is fixed or free.
##
## Compare them via marginal likelihood:
##   delta_mlik = fit_free$mlik[1,1] - fit_base$mlik[1,1]
##
## If delta_mlik >> 0: the data support a different scale on V.
## If delta_mlik ≈ 0: no evidence for scale departure.
##
## The Bayes factor for scale departure is exp(delta_mlik).

## ============================================================================
## PART 6: Constraints in the refit
## ============================================================================
##
## If the original model had a sum-to-zero constraint, the lifted model
## needs it too.  sb_lift() returns the constraint matrix in L$constr.
##
## In the INLA formula, pass it via extraconstr:
##
##   f(idx, model = "generic3",
##     Cmatrix = list(L$C1, L$C2),
##     hyper = ...,
##     constr = FALSE,     # turn off INLA's default
##     extraconstr = list(A = L$constr, e = rep(0, nrow(L$constr))))
##
## constr = FALSE prevents INLA from adding its own sum-to-zero;
## extraconstr imposes the exact constraint rows from the original model.

## ============================================================================
## PART 7: What sb_lift() does for you
## ============================================================================
##
## In a real workflow you don't build C1, C2 by hand.  sb_lift() does it:
##
##   res <- strain_test(fit)
##   L   <- sb_lift(fit, res)          # picks highest-BF cluster by default
##   L   <- sb_lift(fit, res, cluster = 2)  # or pick a specific cluster
##
## L contains:
##   $component   -- name of the INLA component (e.g. "idx")
##   $nodes       -- the cluster's node indices in the full latent field
##   $nodes_local -- the same indices within the component (what C1,C2 use)
##   $C1          -- R - G  (n_comp x n_comp sparse matrix)
##   $C2          -- G      (n_comp x n_comp sparse matrix)
##   $constr      -- constraint rows for this component, or NULL
##
## Internally it:
##   1. Extracts R from two INLA configurations (divides Q_prior by tau)
##   2. Verifies the component is scale-only (R doesn't change with theta)
##   3. Finds V from the cluster's blocks
##   4. Calls .sb_lift_matrices(R, V, constr)
##   5. Extracts the constraint rows that touch this component

## ============================================================================
## PART 8: Why the refit is NOT in the package
## ============================================================================
##
## The refit involves model-building choices that the package can't make
## for you:
##   - What prior to put on s (Gaussian on log(1/s)? half-Cauchy? PC prior?)
##   - Whether to refit one cluster or several
##   - Whether the lifted model is the right model at all (maybe the problem
##     is the likelihood, not the prior)
##
## sb_lift() gives you the matrices.  The refit is your call.
## See scratch/example-refit.R for a complete worked example.

cat("\n--- Tutorial complete. ---\n")
cat("Next: read scratch/example-refit.R for a full INLA refit walkthrough.\n")
