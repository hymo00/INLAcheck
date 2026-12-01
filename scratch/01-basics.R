## 01-basics.R -- detect planted heavy increments in an RW1.
library(INLA); library(LGMdiag)
set.seed(7)

## ---- 1. Simulate RW1 with heavy increments on nodes 40-55 ----
n <- 1000
e <- rnorm(n - 1, sd = 0.3)
e[40:55] <- rnorm(16, sd = 1.5)
x <- cumsum(c(0, e)); x <- x - mean(x)
y <- 2 + x + rnorm(n, sd = 0.2)

## ---- 2. Fit with EB (fastest; one hyperparameter configuration) ----
dat <- data.frame(y = y, idx = 1:n)
fit <- inla(y ~ 1 + f(idx, model = "rw1", constr = TRUE),
            data = dat, family = "gaussian",
            control.compute = list(config = TRUE),
            control.inla = list(int.strategy = "eb"))

## ---- 3. Run strain_test -- expect one cluster around nodes 40-55 ----
res <- strain_test(fit)

## print: summary with flagged clusters
print(res)

## summary: detail per block in flagged clusters
summary(res)

## ---- 4. Data frames ----
## default: one row per block, key columns
head(as.data.frame(res))

## full = TRUE adds technical columns (m, M, logBF, min_a, ...)
head(as.data.frame(res, full = TRUE))

## ---- 5. Node-level table: each node's worst block and cluster ----
nd <- sb_nodes(res)
head(nd[!is.na(nd$cluster), ])

## ---- 6. Filter flagged blocks ----
flagged_df <- as.data.frame(res, flagged = TRUE)
cat(nrow(flagged_df), "flagged blocks\n")
print(flagged_df[, c("block", "nodes", "BF", "rho2", "p_cert")])

## ---- 7. Plot BF along the index, shade the planted stretch ----
df <- as.data.frame(res)
plot(df$block, log10(df$BF), type = "h", lwd = 2,
     xlab = "block", ylab = "log10(BF)",
     main = "BF by block (planted stretch shaded)")
abline(h = log10(10), lty = 2, col = "red")
## shade the planted region
usr <- par("usr")
rect(which(sapply(res$blocks, function(v) any(v >= 40 & v <= 55)))[1] - 0.5,
     usr[3],
     tail(which(sapply(res$blocks, function(v) any(v >= 40 & v <= 55))), 1) + 0.5,
     usr[4], col = rgb(1, 0, 0, 0.1), border = NA)

## ---- Try ----
## Change sd = 1.5 to 0.8: weaker shock, fewer flags
## Change n to 200: higher rho2 everywhere (tau_obs overestimated)
## Change int.strategy to "ccd": more hyperparameter nodes, slower but better BF
## Change e[40:55] to e[40:42]: narrower shock, one block at most
