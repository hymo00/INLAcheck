## 03-informativeness.R -- how rho2 depends on noise sd and n.
## rho2 measures how much the data inform a block's pivot.
## When all eigenvalues a_j are equal, rho2 = a^4 (fourth power!),
## so a small drop in a causes a large drop in rho2.
library(INLA); library(LGMdiag)
set.seed(7)

## ---- 1. Helper: fit RW1 and return median rho2 and weakly-informed count ----
rw1_rho2 <- function(n, noise_sd, seed = 7) {
  set.seed(seed)
  e <- rnorm(n - 1, sd = 0.3)
  x <- cumsum(c(0, e)); x <- x - mean(x)
  y <- 2 + x + rnorm(n, sd = noise_sd)
  dat <- data.frame(y = y, idx = 1:n)
  fit <- inla(y ~ 1 + f(idx, model = "rw1", constr = TRUE),
              data = dat, family = "gaussian",
              control.compute = list(config = TRUE),
              control.inla = list(int.strategy = "eb"))
  res <- strain_test(fit)
  df <- as.data.frame(res)
  list(median_rho2 = median(df$rho2),
       n_weak = sum(df$reading == "weakly informed, not assessed"),
       n_blocks = nrow(df),
       tau_obs = exp(fit$mode$theta[1]))
}

## ---- 2. Vary noise sd at n = 1000 ----
## Lower noise = higher observation precision = higher rho2
cat("n = 1000:\n")
for (sd in c(0.05, 0.2, 0.5)) {
  r <- rw1_rho2(1000, sd)
  cat(sprintf("  noise_sd=%.2f: median rho2=%.4f, weak=%d/%d\n",
              sd, r$median_rho2, r$n_weak, r$n_blocks))
}

## ---- 3. Vary n at noise sd = 0.2 ----
## Larger n: INLA estimates tau_obs more accurately (lower),
## so the ratio tau_obs/tau_rw shrinks and rho2 drops.
cat("\nnoise_sd = 0.2:\n")
for (nn in c(100, 1000)) {
  r <- rw1_rho2(nn, 0.2)
  cat(sprintf("  n=%5d: median rho2=%.4f, weak=%d/%d, tau_obs=%.1f\n",
              nn, r$median_rho2, r$n_weak, r$n_blocks, r$tau_obs))
}

## ---- 4. The n=100 anomaly ----
## At n=100, INLA overestimates tau_obs (~20000 vs true 25).
## The fitted ratio tau_obs / tau_rw drives rho2: larger ratio = higher rho2.
r100 <- rw1_rho2(100, 0.2)
r1k  <- rw1_rho2(1000, 0.2)
cat(sprintf("\nn=100:  tau_obs = %.1f (true = 25), rho2 = %.4f\n", r100$tau_obs, r100$median_rho2))
cat(sprintf("n=1000: tau_obs = %.1f (true = 25), rho2 = %.4f\n", r1k$tau_obs, r1k$median_rho2))

## ---- Try ----
## Add n = 5000 to the sweep: rho2 drops further
## Change sd = 0.3 to 0.01: rho2 near 1 at all n
## Use int.strategy = "ccd" in the helper: same rho2, more theta nodes
## Try a Poisson likelihood: rho2 depends on the fitted mean (data curvature)
