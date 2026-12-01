## 10-inla-configs.R -- what Q contains and how its indices map to components.
## A small model you can print in full: 12 obs, RW1 on 6 time points,
## IID on 3 groups, one covariate z, intercept.
library(INLA); library(LGMdiag)
set.seed(1)

## ---- 1. Simulate and fit ----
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

## ---- 2. Contents: which columns of Q belong to which component ----
cfg <- fit$misc$configs
ct <- cfg$contents
cat("Contents (tag -> start, length):\n")
for (j in seq_along(ct$tag))
  cat(sprintf("  %-15s start=%2d len=%d\n",
              ct$tag[j], ct$start[j], ct$length[j]))
## Predictor is listed but NOT in Q (compact mode excludes it).
## So the actual Q indices are: time 1:6, group 7:9, intercept 10, z 11.

## ---- 3. Config fields: Q, theta, mean ----
cf1 <- cfg$config[[1]]
cat("\nConfig fields:", paste(names(cf1), collapse = ", "), "\n")
cat("Q dims:", nrow(cf1$Q), "x", ncol(cf1$Q), "\n")
## theta: log-precisions for the hyperparameters
th <- cf1$theta
for (i in seq_along(th))
  cat(sprintf("  theta[%d] = %6.3f -> exp = %8.1f  %s\n",
              i, th[i], exp(th[i]), rownames(fit$summary.hyperpar)[i]))

## ---- 4. Qprior: prior precision, one triangle stored ----
## INLA stores only one triangle; symmetrise it to see the full matrix.
cat("\nQprior symmetric as stored?", isSymmetric(as.matrix(cf1$Qprior)), "\n")
Qp <- as.matrix(LGMdiag:::sb_inla_sym(cf1$Qprior))
labs <- c(paste0("t", 1:nt), paste0("g", 1:ng), "int", "z")
dimnames(Qp) <- list(labs, labs)
cat("\nQprior (labelled so you can see which block is which):\n")
print(round(Qp, 1))
## Rows 1-6 (t1-t6): RW1 tridiagonal block
## Rows 7-9 (g1-g3): IID diagonal block
## Row 10 (int): precision 0 (flat prior)
## Row 11 (z):  precision 0.001 (INLA default for covariates)

## ---- 5. Q (posterior precision) vs Qprior ----
Qq <- as.matrix(LGMdiag:::sb_inla_sym(cf1$Q))
D  <- Qq - Qp
dimnames(D) <- dimnames(Qq) <- dimnames(Qp)
cat("\nQprior:\n"); print(round(Qp, 2))
cat("\nQ (posterior):\n"); print(round(Qq, 2))
cat("\nD = Q - Qprior (data contribution):\n"); print(round(D, 2))

## Sparsity: Qprior is block-diagonal; D fills in pairs that share an obs
sp <- function(M, lab) {
  cat(lab, ":\n"); print(noquote(ifelse(abs(M) > 1e-10, "1", ".")))
}
cat("\nSparsity patterns:\n"); sp(Qp, "Qprior"); sp(Qq, "Q"); sp(D, "D")

## ---- 6. Constraints ----
## sum-to-zero on the time component, stored in configs$constr
cat(sprintf("\nConstraint: nc=%d, A=[%s], e=%g\n",
            cfg$constr$nc, paste(cfg$constr$A, collapse = " "), cfg$constr$e))
cat("-> ones on the", nt, "time nodes, zero elsewhere: sum(time) = 0\n")

## ---- 7. What sb_from_inla keeps ----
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
## Print cf1$mean: posterior mean at this theta
## Add constr = TRUE on the group term: second constraint row appears
## Increase nt to 20: Q gets bigger but the block structure is the same
