## 09-under-the-hood.R -- what sb_from_inla returns, and one block by hand.
## LGMdiag::: is used here to access internal functions.
library(INLA); library(LGMdiag)
set.seed(7)

## ---- 1. Fit a simple RW1 ----
n <- 500
e <- rnorm(n - 1, sd = 0.3)
e[40:55] <- rnorm(16, sd = 1.5)
x <- cumsum(c(0, e)); x <- x - mean(x)
y <- 2 + x + rnorm(n, sd = 0.2)
dat <- data.frame(y = y, idx = 1:n)
fit <- inla(y ~ 1 + f(idx, model = "rw1", constr = TRUE),
            data = dat, family = "gaussian",
            control.compute = list(config = TRUE),
            control.inla = list(int.strategy = "eb"))

## ---- 2. Inspect the parts object ----
parts <- sb_from_inla(fit)
cat("Class:", class(parts), "\n")
cat("K (theta nodes):", parts$K, "\n")
cat("n (latent dim, ex predictor):", parts$n, "\n")
cat("Weights:", round(parts$w, 4), "\n")
cat("Likelihood:", parts$likelihood, "\n")
cat("Contents:\n"); print(parts$contents)
cat("Constraint:", if (is.null(parts$constr)) "none" else
    sprintf("%d x %d", nrow(parts$constr), ncol(parts$constr)), "\n")
cat("Qprior: ", nrow(parts$Qprior[[1]]), "x", ncol(parts$Qprior[[1]]),
    ", nnz =", Matrix::nnzero(parts$Qprior[[1]]), "\n")
cat("Qpost:  ", nrow(parts$Qpost[[1]]),  "x", ncol(parts$Qpost[[1]]),
    ", nnz =", Matrix::nnzero(parts$Qpost[[1]]), "\n")

## D = Qpost - Qprior: the data curvature
D <- parts$Qpost[[1]] - parts$Qprior[[1]]
cat("D: nnz =", Matrix::nnzero(D), ", diag range =",
    round(range(Matrix::diag(D)), 1), "\n")

## ---- 3. Pick a block and compute everything by dense linear algebra ----
res <- strain_test(fit)
V <- res$blocks[[5]]
cat("\nBlock 5: nodes", paste(V, collapse = ","), "\n")
k <- which.max(parts$w)
Q <- parts$Qprior[[k]]
Qp <- parts$Qpost[[k]]

## full posterior covariance with constraint correction
Sig <- solve(as.matrix(Qp))
A <- parts$constr; SA <- Sig %*% t(A)
Sig_c <- Sig - SA %*% solve(A %*% SA, t(SA))

## Psi = (Q Sigma_c Q)_VV: how close the posterior is to the prior
Psi <- as.matrix(Q[V, ]) %*% Sig_c %*% as.matrix(Q[, V])
Psi <- (Psi + t(Psi)) / 2

## conditional pivot: project out the constraint, then whiten
QVV <- as.matrix(Q[V, V]); QVV <- (QVV + t(QVV)) / 2
CV <- as.matrix(A[, V, drop = FALSE])
qrD <- qr(t(CV)); rc <- qrD$rank
B <- qr.Q(qrD, complete = TRUE)[, (rc + 1):length(V), drop = FALSE]
J <- t(B) %*% QVV %*% B; J <- (J + t(J)) / 2
Tv <- LGMdiag:::sym_isqrt(J) %*% t(B)

## C = T Psi T': eigenvalues give the a_j
C <- Tv %*% Psi %*% t(Tv); C <- (C + t(C)) / 2
ev <- eigen(C, symmetric = TRUE)
a <- 1 - ev$values
d <- length(a)

## shift: d_j = u_j' T (mu_post - mu_prior)
g <- as.numeric(Q %*% (parts$mu[[k]] - parts$mu0[[k]]))
b_vec <- as.numeric(Tv %*% g[V])
dj <- as.numeric(crossprod(ev$vectors, b_vec))

## M, kappa_hat, rho2
delta <- sum(dj^2) - sum(a)
M <- delta^2 / 4 + sum(a^2) / 2 - sum(a * dj^2)
kappa <- delta / sum(a)
rho2 <- (2 * sum(a^4) + sum(a^2)^2) / (d * (d + 2))

cat(sprintf("  a = [%s]\n", paste(round(a, 6), collapse = ", ")))
cat(sprintf("  d = [%s]\n", paste(round(dj, 4), collapse = ", ")))
cat(sprintf("  M = %.6f, kappa_hat = %.4f, rho2 = %.6f\n", M, kappa, rho2))

## ---- 4. Check against strain_test's row for block 5 ----
df <- as.data.frame(res, full = TRUE)
row5 <- df[df$block == 5, ]
cat(sprintf("\nstrain_test: M = %.6f, rho2 = %.6f\n", row5$M, row5$rho2))
cat(sprintf("Match: M %s, rho2 %s\n",
            abs(M - row5$M) < 1e-5, abs(rho2 - row5$rho2) < 1e-5))

## ---- Try ----
## Change V to res$blocks[[1]]: first block, compare a values
## Use the marginal pivot (B = I, skip constraint projection)
## Print Sig_c[V,V] and compare with diag: how correlated are adjacent nodes?
## Compute the BF by hand with sb_logB(1/3, a, dj) and sb_logB(3, a, dj)
