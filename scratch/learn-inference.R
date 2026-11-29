## learn-inference.R -- Walk through inference.R (v17 Steps 2-7).
##
## Starts from (a, d) produced by pivot.R and shows how each diagnostic
## number is computed. Run section by section in RStudio.
##
## PART 1 (A-C): Score -- M, kappa_hat, rho2          (Steps 2-3)
## PART 2 (D-E): Calibration -- p_cert, p_spec        (Steps 4-5)
## PART 3 (F-G): Bayes factor -- B(s), BF_recip       (Step 7)

library(LGMdiag)

## =========================================================================
##
##  SETUP: get (a, d) from a real block.
##  (Copy-paste from learn-pivot.R, or just use sb_block_core directly.)
##
## =========================================================================

library(INLA)
library(Matrix)

set.seed(42)
n <- 8
x_true <- cumsum(rnorm(n, sd = 0.5))
y <- x_true + rnorm(n, sd = 1)

fit <- inla(y ~ -1 + f(idx, model = "rw1", constr = FALSE),
            data = data.frame(y = y, idx = 1:n),
            control.compute = list(config = TRUE))

cfg <- fit$misc$configs$config[[1]]
parts <- sb_fit_parts(
  Qprior  = list(forceSymmetric(cfg$Qprior)),
  Qpost   = list(forceSymmetric(cfg$Q)),
  mu      = list(cfg$mean),
  weights = 1
)

V <- 3:5
core <- sb_block_core(parts, V, k = 1L, pivot = "marginal")

a <- core$a       # eigenvalues of A = I - C   (m-vector)
d <- core$d       # U'b: posterior mean in eigenbasis  (m-vector)
m <- core$m       # pivot dimension (= |V| for marginal pivot)

cat("=== Setup: (a, d) from block V = {3,4,5} ===\n")
cat("a =", round(a, 6), "\n")
cat("d =", round(d, 6), "\n")
cat("m =", m, "\n\n")


## =========================================================================
##
##  PART 1: THE SCORE (v17 Steps 2-3)
##  All three quantities are closed-form functions of (a, d).
##
## =========================================================================

## =========================================================================
## A. M -- the posterior mean of the radial score S_m(Q).
##
##    The radial score is S_m(q) = (q^2 - 2(m+2)q + m(m+2)) / 4.
##    Under the null, Q ~ chi^2_m, so E[S_m(Q)] = 0.
##    After observing data, M = E[S_m(Q) | Y] measures how much the
##    posterior radius departs from what chi^2_m expects.
##
##    In the eigenbasis: M = (sum(d^2) - sum(a))^2/4
##                           + sum(a^2)/2
##                           - sum(a * d^2)
## =========================================================================

delta <- sum(d^2) - sum(a)
M <- delta^2 / 4 + sum(a^2) / 2 - sum(a * d^2)

cat("=== A. The statistic M ===\n")
cat("delta = sum(d^2) - sum(a) =", round(delta, 6), "\n")
cat("M =", round(M, 6), "\n")
cat("  M > 0 means the posterior radius is larger than chi^2_m expects.\n")
cat("  M = 0 would be no strain at all.\n")

## Verify against the package
cat("Package sb_M_node:", round(sb_M_node(a, d), 6), "\n")
cat("Match?", abs(M - sb_M_node(a, d)) < 1e-12, "\n\n")


## =========================================================================
## B. kappa_hat -- attenuated excess kurtosis.
##
##    kappa_hat = 12 M / (m(m+2))
##
##    Translates M onto the kurtosis scale. It is ATTENUATED by rho2:
##    if the data are uninformative (a near 0), kappa_hat is pulled
##    toward zero even if the truth is non-Gaussian.
## =========================================================================

khat <- 12 * M / (m * (m + 2))

cat("=== B. Attenuated severity kappa_hat ===\n")
cat("kappa_hat =", round(khat, 6), "\n")
cat("  Interpretation: looks like excess kurtosis of ~", round(khat, 2), "\n")
cat("  But attenuated -- true kurtosis could be larger.\n")

## Verify
cat("Package sb_kappa:", round(sb_kappa(M, m), 6), "\n")
cat("Match?", abs(khat - sb_kappa(M, m)) < 1e-12, "\n\n")


## =========================================================================
## C. rho2 -- informativeness.
##
##    rho2 = (2 sum(a^4) + (sum(a^2))^2) / (m(m+2))
##
##    Measures how much fourth-order information the data carry about
##    the block. Depends on a ONLY, not on d (not on the data!).
##      rho2 near 1 = well-informed block (posterior << prior)
##      rho2 near 0 = weakly informed (posterior ~ prior), M is
##                    pulled to zero regardless of truth
## =========================================================================

rho2 <- (2 * sum(a^4) + sum(a^2)^2) / (m * (m + 2))

cat("=== C. Informativeness rho2 ===\n")
cat("rho2 =", round(rho2, 6), "\n")
cat("  rho2 depends only on a (the spectrum), not on d (the data).\n")
cat("  It tells you whether to TRUST M or whether M is just attenuated.\n")

## Verify
cat("Package sb_rho2:", round(sb_rho2(a), 6), "\n")
cat("Match?", abs(rho2 - sb_rho2(a)) < 1e-12, "\n\n")


## =========================================================================
##
##  PART 2: CALIBRATION (v17 Steps 4-5)
##  Given M, how surprising is it under the null?
##
## =========================================================================

## =========================================================================
## D. p_cert -- universal conservative certificate (Step 4).
##
##    Valid for EVERY likelihood, not just Gaussian. Works because
##    M <=_cx S_m(Q), Q ~ chi^2_m (convex ordering). Uses the
##    stop-loss / Markov bound:
##      P(M >= c) <= inf_t  E[(S - t)_+] / (c - t)
##
##    Conservative: it will never falsely reject more than claimed,
##    but it has less power than p_spec.
## =========================================================================

pc <- LGMdiag:::sb_pcert(M, m)

cat("=== D. Conservative certificate p_cert ===\n")
cat("p_cert =", round(pc, 6), "\n")
cat("  This is a valid p-value for ANY likelihood.\n")
cat("  Small p_cert = the strain is surprising even by this conservative bound.\n")
cat("  Large p_cert = either no strain, or the bound is too loose (use BF instead).\n\n")


## =========================================================================
## E. p_spec -- spectral p-value (Step 5).  GAUSSIAN LIKELIHOOD ONLY.
##
##    Under a Gaussian likelihood at fixed theta, b ~ N(0, A), so the
##    null law of M is known exactly. p_spec asks: how often would
##    M be this large under that null?
##
##    For isotropic spectra (all a_j equal): closed form.
##    Otherwise: Monte Carlo over chi^2_1 draws.
##
##    NOT valid for non-Gaussian likelihoods.
## =========================================================================

ps <- LGMdiag:::sb_pspec(M, a)

cat("=== E. Spectral p-value p_spec (Gaussian likelihood only) ===\n")
cat("p_spec =", round(ps, 6), "\n")
cat("  More powerful than p_cert, but only valid for Gaussian likelihood.\n")
cat("  Uses the exact null distribution of M, not a bound.\n\n")

## Illustrate: simulate the null distribution of M under Gaussian likelihood
set.seed(1)
R <- 50000
M_null <- replicate(R, {
  g <- rchisq(m, 1)             # g_j ~ chi^2_1: null draws of d_j^2
  a_sim <- a                    # spectrum stays the same
  sb_M_node(a_sim, sqrt(g) * sign(rnorm(m)))
})
cat("Monte Carlo null: fraction M_null >= M:", round(mean(M_null >= M), 4), "\n")
cat("p_spec from package:                   ", round(ps, 4), "\n")
cat("They should roughly agree.\n\n")


## =========================================================================
##
##  PART 3: BAYES FACTOR (v17 Step 7)
##  Evidence for the reciprocal scale mixture vs the null.
##
## =========================================================================

## =========================================================================
## F. B(s) -- the moment generating function component.
##
##    log B(s) = -1/2 sum log(1 + a_j(s-1))
##               +1/2 (s-1) sum d_j^2 / (1 + a_j(s-1))
##
##    First term: determinant factor (from the covariance change).
##    Second term: displacement factor (from the mean shift).
##
##    B(1) = 1 always (no change = no evidence).
##    B(s) > 1 means scale s is more probable than s = 1.
## =========================================================================

## gamma for default design severity kappa = 3
gamma <- sb_gamma(kappa = 3)
cat("=== F. The Bayes factor components ===\n")
cat("Design severity kappa = 3 -> gamma =", round(gamma, 4), "\n")
cat("  (gamma = phi^2 = golden ratio squared = 2.618)\n\n")

logB_down <- sb_logB(1 / gamma, a, d)    # deflated scale
logB_up   <- sb_logB(gamma, a, d)        # inflated scale

cat("log B(1/gamma) =", round(logB_down, 4), "  (deflated block)\n")
cat("log B(gamma)   =", round(logB_up, 4),   "  (inflated block)\n")
cat("B(1/gamma) =", round(exp(logB_down), 4), "\n")
cat("B(gamma)   =", round(exp(logB_up), 4), "\n\n")


## =========================================================================
## G. BF_recip -- the reciprocal mixture Bayes factor.
##
##    The alternative is a 2-point mixture:
##      S = 1/gamma  with prob gamma/(gamma+1)    (deflated)
##      S = gamma    with prob 1/(gamma+1)         (inflated)
##    Designed so E[S] = 1 and excess kurtosis = kappa.
##
##    BF = w- * B(1/gamma) + w+ * B(gamma)
##    where w- = gamma/(gamma+1), w+ = 1/(gamma+1).
##
##    BF > 1  = evidence for non-Gaussian block
##    BF < 1  = evidence for Gaussian (relative to this alternative)
##    BF ~ 1  = inconclusive
## =========================================================================

w_minus <- gamma / (gamma + 1)
w_plus  <- 1 / (gamma + 1)
logBF <- logsumexp(c(log(w_minus) + logB_down, log(w_plus) + logB_up))
BF <- exp(logBF)

cat("=== G. Reciprocal mixture Bayes factor ===\n")
cat("w- =", round(w_minus, 4), "  w+ =", round(w_plus, 4), "\n")
cat("log BF =", round(logBF, 4), "\n")
cat("BF     =", round(BF, 4), "\n")
if (BF > 1) cat("  -> Evidence for non-Gaussian (", round(BF, 1), ": 1)\n")
if (BF < 1) cat("  -> Evidence for Gaussian relative to this alternative\n")
if (abs(BF - 1) < 0.1) cat("  -> Inconclusive\n")

## Verify against the package
pkg <- sb_logbf_node(a, d, gamma)
cat("\nPackage sb_logbf_node:\n")
cat("  log B(1/gamma) =", round(pkg[1], 4), "\n")
cat("  log B(gamma)   =", round(pkg[2], 4), "\n")
cat("  log BF         =", round(pkg[3], 4), "\n")
cat("Match?", max(abs(c(logB_down, logB_up, logBF) - pkg)) < 1e-10, "\n\n")


## =========================================================================
## H. Summary: the complete per-block output for one node.
## =========================================================================

cat("=== H. Complete per-block diagnostic (one node) ===\n")
cat("  M        =", round(M, 6),    "  (strain)\n")
cat("  khat     =", round(khat, 4), "  (attenuated kurtosis)\n")
cat("  rho2     =", round(rho2, 4), "  (informativeness)\n")
cat("  p_cert   =", round(pc, 4),   "  (universal certificate, any likelihood)\n")
cat("  p_spec   =", round(ps, 4),   "  (spectral, Gaussian likelihood only)\n")
cat("  BF       =", round(BF, 4),   "  (reciprocal mixture Bayes factor)\n")
cat("\nThis is one row of what strain_test() returns (for one node).\n")
cat("With multiple nodes, strain_test() averages M over nodes with weights w_k.\n")
