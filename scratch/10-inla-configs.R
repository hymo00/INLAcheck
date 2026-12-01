## 10-inla-configs.R -- what INLA stores in fit$misc$configs.
## A small model you can print in full: 12 obs, RW1 on 6 time points,
## IID on 3 groups, one covariate z, intercept.
library(INLA); library(LGMdiag)
set.seed(1)

## ---- 1. Simulate and fit (compact mode, the default) ----
nt <- 6; ng <- 3; n <- 12
time <- rep(1:nt, each = 2); group <- rep(1:ng, 4); z <- rnorm(n)
x_t <- cumsum(rnorm(nt, sd = 0.3)); x_t <- x_t - mean(x_t)
x_g <- rnorm(ng, sd = 0.5)
y <- 1 + 0.5 * z + x_t[time] + x_g[group] + rnorm(n, sd = 0.2)
dat <- data.frame(y = y, z = z, time = time, group = group)
fit <- inla(y ~ 1 + z + f(time, model = "rw1", constr = TRUE)
              + f(group, model = "iid"),
            data = dat, family = "gaussian",
            control.compute = list(config = TRUE),
            control.inla = list(int.strategy = "eb"))

## ---- 2. Top-level structure and contents ----
cfg <- fit$misc$configs
cat("names(configs):", paste(names(cfg), collapse = ", "), "\n\n")
## contents maps tag names to column ranges in Q; Predictor is listed but
## excluded from Q in compact mode (classic mode would include it)
ct <- cfg$contents
ann <- c("(predictor, NOT in Q)", "(RW1)", "(IID)", "(fixed)", "(fixed)")
cat("Contents (tag -> start, length):\n")
for (j in seq_along(ct$tag))
  cat(sprintf("  %-15s start=%2d len=%d  %s\n",
              ct$tag[j], ct$start[j], ct$length[j], ann[j]))

## ---- 3. Config k = 1: fields, theta, weight ----
cf1 <- cfg$config[[1]]
cat("\nConfig fields:", paste(names(cf1), collapse = ", "), "\n")
cat("Q dims:", nrow(cf1$Q), "x", ncol(cf1$Q), "\n")
## theta: log-precisions mapping to hyperparameters
th <- cf1$theta
for (i in seq_along(th))
  cat(sprintf("  theta[%d] = %6.3f -> exp = %8.1f  %s\n",
              i, th[i], exp(th[i]), rownames(fit$summary.hyperpar)[i]))
cat("log.posterior:", cf1$log.posterior, " (EB: 1 config, weight = 1)\n")

## ---- 4. Qprior: INLA stores one triangle -- symmetrise ----
cat("\nQprior symmetric as stored?", isSymmetric(as.matrix(cf1$Qprior)), "\n")
Qp <- as.matrix(LGMdiag:::sb_inla_sym(cf1$Qprior))
labs <- c(paste0("t", 1:nt), paste0("g", 1:ng), "int", "z")
dimnames(Qp) <- list(labs, labs)
cat("\nQprior (block-diagonal: RW1 tridiag | IID diag | flat priors):\n")
print(round(Qp, 1))
## int: precision 0 (flat).  z: precision 0.001 (INLA default for covariates)

## ---- 5. Sparsity of Qprior, Q, D = Q - Qprior ----
Qq <- as.matrix(LGMdiag:::sb_inla_sym(cf1$Q))
D  <- Qq - Qp
dimnames(D) <- dimnames(Qq) <- dimnames(Qp)
sp <- function(M, lab) {
  cat(lab, ":\n"); print(noquote(ifelse(abs(M) > 1e-10, "1", ".")))
}
cat("\nSparsity:\n"); sp(Qp, "Qprior"); sp(D, "D = Q - Qprior")
## Qprior is block-diagonal; D fills in every pair that shares an observation
png("scratch/sparsity.png", width = 900, height = 300)
par(mfrow = c(1, 3), mar = c(2, 2, 2, 1))
image(Matrix::Matrix(Qp != 0), main = "Qprior")
image(Matrix::Matrix(Qq != 0), main = "Q (posterior)")
image(Matrix::Matrix(D != 0),  main = "D = Q - Qprior")
dev.off()
cat("Sparsity plot saved to scratch/sparsity.png\n")

## ---- 6. Compact-mode identity: D = A' W A ----
## Compact mode absorbs the predictor: Q = Qprior + A'(tau_obs I)A
A <- as.matrix(cfg$A)                   # 12 x 11 design matrix
tau_obs <- exp(th[1])
AtWA <- crossprod(A, tau_obs * A)
cat(sprintf("\nD = A'(tau_obs I)A?  max|diff| = %.2e\n", max(abs(D - AtWA))))

## ---- 7. Classic mode: predictor inside the latent field ----
## inla.mode = "classic" crashes in INLA 26.x on Windows, so build by hand.
## Classic adds p predictor nodes eta linked to x by precision kappa:
##   Qprior_classic = [kappa I,  -kappa A;  -kappa A',  Qprior + kappa A'A]
## Data curvature only hits eta: D_classic = diag(tau_obs, ..., 0, ..., 0)
kappa <- exp(15)
p <- nrow(A); d <- ncol(A)
Qcl <- matrix(0, p + d, p + d)
Qcl[1:p, 1:p] <- kappa * diag(p)
Qcl[1:p, p + 1:d] <- -kappa * A; Qcl[p + 1:d, 1:p] <- -kappa * t(A)
Qcl[p + 1:d, p + 1:d] <- Qp + kappa * crossprod(A)
cat(sprintf("\nClassic Qprior: %dx%d, kappa = %.0f\n", p+d, p+d, kappa))
## Schur complement eliminating eta recovers compact-mode Q (up to O(1/kappa))
Qpost_cl <- Qcl + diag(c(rep(tau_obs, p), rep(0, d)))
S11 <- Qpost_cl[1:p, 1:p]; S12 <- Qpost_cl[1:p, p + 1:d]
Schur <- Qpost_cl[p + 1:d, p + 1:d] - crossprod(S12, solve(S11, S12))
cat(sprintf("Schur complement vs compact Q: max|diff| = %.2e  (O(tau^2/kappa))\n",
            max(abs(Schur - Qq))))

## ---- 8. Constraints ----
## sum-to-zero for time, stored in configs$constr
cat(sprintf("\nConstraint: nc=%d, A=[%s], e=%g\n",
            cfg$constr$nc, paste(cfg$constr$A, collapse = " "), cfg$constr$e))
cat("-> ones on the", nt, "time nodes, zero elsewhere: sum(time) = 0\n")

## ---- 9. What sb_from_inla keeps ----
parts <- sb_from_inla(fit)
cat("\nsb_from_inla -> sb_parts:\n")
cat("  fields:", paste(names(parts), collapse = ", "), "\n")
cat("  components kept:", paste(parts$contents$tag, collapse = ", "), "\n")
cat("  skipped:", paste(setdiff(ct$tag, parts$contents$tag), collapse = ", "), "\n")
cat("  re-indexed starts:", paste(parts$contents$start, collapse = ","),
    " (Predictor removed, starts shifted to 1)\n")
cat("  constr:", nrow(parts$constr), "x", ncol(parts$constr),
    " (matches Q dimension)\n")

## ---- Try ----
## Change int.strategy to "ccd": now K > 1, check length(cfg$config)
## Add constr = TRUE on the group term: second constraint row in constr$A
## Print cf1$mean and cf1$improved.mean: how much do they differ?
## Run sb_from_inla on a Poisson fit: parts$likelihood changes, D is non-diagonal
