## 05-likelihoods.R -- Poisson Besag model on a grid graph.
## Non-Gaussian likelihood: p_spec is NA, only p_cert is reported.
library(INLA); library(LGMdiag)
set.seed(42)

## ---- 1. Build a small grid graph (20x20) ----
nr <- 20; nc <- 20; N <- nr * nc
adj <- matrix(0L, N, N)
for (i in 1:N) {
  r <- (i - 1) %/% nc + 1; c <- (i - 1) %% nc + 1
  if (r > 1)  adj[i, i - nc] <- 1L
  if (r < nr) adj[i, i + nc] <- 1L
  if (c > 1)  adj[i, i - 1]  <- 1L
  if (c < nc) adj[i, i + 1]  <- 1L
}
g <- inla.read.graph(adj)

## ---- 2. Simulate Besag field with planted heavy-tailed patch ----
## Besag precision is the graph Laplacian (rank-deficient); regularise for sampling
Q <- -inla.graph2matrix(g)
diag(Q) <- -Matrix::rowSums(Q)
Q <- Q + Matrix::Diagonal(N, 0.01)
x <- as.numeric(inla.qsample(1, Q))

## plant heavy tails in a 5x5 patch (rows 8-12, cols 8-12)
patch <- as.vector(outer(8:12, 8:12, function(r, c) (r-1)*nc + c))
x[patch] <- rt(length(patch), df = 2) * 2

## Poisson observations with log link
lambda <- exp(1 + x)
y <- rpois(N, lambda)

## ---- 3. Fit Besag model ----
dat <- data.frame(y = y, idx = 1:N)
fit <- inla(y ~ 1 + f(idx, model = "besag", graph = g, constr = TRUE),
            data = dat, family = "poisson",
            control.compute = list(config = TRUE),
            control.inla = list(int.strategy = "eb"))

## ---- 4. Diagnose -- p_spec should be NA (non-Gaussian likelihood) ----
res <- strain_test(fit)
print(res)

df <- as.data.frame(res)
cat("\np_spec values:", unique(df$p_spec), "(all NA for Poisson)\n")
cat("p_cert available:", sum(!is.na(df$p_cert)), "/", nrow(df), "blocks\n")

## ---- 5. Check the flagged blocks ----
flagged <- as.data.frame(res, flagged = TRUE)
if (nrow(flagged)) {
  cat("\nFlagged blocks:\n")
  print(flagged[, c("block", "nodes", "BF", "rho2", "p_cert")])
} else {
  cat("\nNo flags (try heavier tails or a larger patch)\n")
}

## ---- Try ----
## Change df=2 to df=5: lighter tails, fewer flags
## Change the patch size to 3x3: smaller signal region
## Use family = "gaussian" and compare: p_spec appears for flagged blocks
## Replace Besag with "besagproper" and compare: same method, different prior
