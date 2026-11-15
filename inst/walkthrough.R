## walkthrough.R -- learn the package by recomputing it by hand.
## Run line by line: source(system.file("walkthrough.R", package = "LGMdiag"))
## or open the file and step through it. Each step re-derives one function's
## output densely and compares. Internal functions are reached with ht$...

library(Matrix); library(LGMdiag)
ht <- asNamespace("LGMdiag")
set.seed(1)

## ---------------------------------------------------------------------------
## STEP 0. A model where everything is exact: AR(1) prior, Gaussian likelihood
## y = x + e, fixed theta. The posterior is N(mu, (Q + tau_e I)^{-1}) exactly.
n <- 100; phi <- 0.8; tau <- 2; tau_e <- 4
Q <- Matrix(0, n, n); diag(Q) <- c(1, rep(1 + phi^2, n - 2), 1)
for (i in 1:(n - 1)) Q[i, i + 1] <- Q[i + 1, i] <- -phi
Q <- forceSymmetric(as(tau * Q, "CsparseMatrix"))
x <- as.numeric(backsolve(chol(as.matrix(Q)), rnorm(n)))
x[49:52] <- x[49:52] + c(3, -3, 3, -3)                    # planted shock = window 13
y <- x + rnorm(n) / sqrt(tau_e)
P <- Q + Diagonal(n, tau_e); mu <- as.numeric(solve(P, tau_e * y))
parts <- sb_fit_parts(list(Q), list(P), list(mu), weights = 1, likelihood = "gaussian")
## -> parts.R. Everything below only reads parts$Qprior, $Qpost (via its
##    Cholesky factor), $mu, $w.

## ---------------------------------------------------------------------------
## STEP 1 (v17 Step 1, eq:whiten, eq:bC). The pivot of block V and its posterior.
V <- 49:52; m <- length(V)                # a predeclared window (Sec. Predeclaration)
Qd <- as.matrix(Q); Sig <- solve(as.matrix(P))
T <- ht$sym_isqrt(Qd[V, V])          # Q_VV^{-1/2}
F <- Qd[, V] %*% t(T)                # X = F'(x - mu0)
b_hand <- as.numeric(t(F) %*% mu)    # posterior mean of X
C_hand <- t(F) %*% Sig %*% F         # posterior covariance of X
cr <- ht$sb_block_core(parts, V)     # -> pivot.R
c(b = max(abs(cr$b - b_hand)), C = max(abs(cr$C - C_hand)))   # both ~1e-15
## Exercise: show on paper that Cov_prior(X) = F' Q^{-1} F = I.
max(abs(t(F) %*% solve(Qd) %*% F - diag(m)))

## ---------------------------------------------------------------------------
## STEP 2 (v17 Step 3, eq:Mk). M = E[S_m(||X||^2) | y] in closed form vs simulation.
M <- ht$sb_M_node(cr$a, cr$d)        # -> score.R
Xs <- b_hand + t(chol(C_hand)) %*% matrix(rnorm(m * 2e5), m)
c(closed_form = M, monte_carlo = mean(ht$sb_score(colSums(Xs^2), m)))
## Exercise: derive eq:Mk from E Q = tr C + ||b||^2, Var Q = 2 tr C^2 + 4 b'Cb.

## ---------------------------------------------------------------------------
## STEP 3 (eq:rho). Information retention from the spectrum a = eig(I - C).
round(cr$a, 3); ht$sb_rho2(cr$a)
## Exercise: why is rho2 a FOURTH power of a in the isotropic case?

## ---------------------------------------------------------------------------
## STEP 4 (v17 Step 7, eq:Bs). Bayes factor against the reciprocal mixture.
g <- ht$sb_gamma(3)                  # phi^2: scales 1/g, g; weights g/(g+1), 1/(g+1)
lb <- ht$sb_logbf_node(cr$a, cr$d, g)   # -> bayesfactor.R: (log B(1/g), log B(g), log BF)
q <- colSums(Xs^2); hs <- function(s) s^(-m / 2) * exp(0.5 * (1 - 1 / s) * q)
c(closed_form = lb[3], monte_carlo = log(mean(g / (g + 1) * hs(1 / g) + 1 / (g + 1) * hs(g))))
## The Monte Carlo is noisy: h_gamma(q) grows like exp(0.31 q), so a few large
## draws dominate. This is why the closed form (an MGF) is used, not sampling.

## ---------------------------------------------------------------------------
## STEP 5 (v17 Steps 4-5). Two calibrations of the same M.
sb_pcert(M, m)                       # any likelihood, conservative   -> calibration.R
sb_pspec(M, cr$a)                    # Gaussian likelihood, fixed theta, exact

## ---------------------------------------------------------------------------
## STEP 6. The whole table: Steps 1-5 for every block, averaged over nodes.
blocks <- sb_blocks_windows(1:n, 4)  # -> blocks.R
res <- strain_test(parts, blocks)      # -> diagnose.R
print(res)
sb_classify(res, B = 1)[c("certified", "flagged")]

## ---------------------------------------------------------------------------
## STEP 7 (v17 Steps 11-13). The extension. First the lift by hand:
s <- g
Qs <- Qd + (1 / s - 1) * F %*% t(F)                       # eq:Qs
round(max(abs((solve(Qs) - solve(Qd))[-V, ])), 12)        # prior changes only on V x V
## then the conjugate tilt (prop:tilt) against a dense refit at scale s:
st <- ht$sb_stack(parts, list(V), 1); tl <- ht$sb_tilt(st, s)
mu_s <- mu - as.numeric(st$W %*% (tl$Xi %*% st$b))
max(abs(mu_s - solve(Qs + tau_e * diag(n), tau_e * y)))   # ~1e-15
## and the full handoff:
ex <- sb_extend(parts, list(V), subblocks = sb_subblocks(V, 2), report_idx = V)
print(ex)                                                 # -> extension.R
## Delta_s (eq:Delta): refit at ex$refit_config, then
## sb_delta_s(logml_refit, logml_null, ex$logB[ex$refit_config])

## ---------------------------------------------------------------------------
## STEP 8 (v17 Step 12). Region-level scale check: does a Gaussian scale on a
## larger region explain the strain?
sc <- sb_scale_check(parts, region = 37:64, blocks = list(V))
sc$region_scale; sc$blocks
