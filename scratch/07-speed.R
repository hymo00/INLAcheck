## 07-speed.R -- timing at n = 5000 and 50000; EB vs CCD.
library(INLA); library(LGMdiag)
set.seed(7)

## ---- 1. Helper: simulate, fit, time blocks and strain_test ----
run_rw1 <- function(n, strategy) {
  e <- rnorm(n - 1, sd = 0.3)
  e[40:55] <- rnorm(16, sd = 1.5)
  x <- cumsum(c(0, e)); x <- x - mean(x)
  y <- 2 + x + rnorm(n, sd = 0.2)
  dat <- data.frame(y = y, idx = 1:n)
  t_fit <- system.time(
    fit <- inla(y ~ 1 + f(idx, model = "rw1", constr = TRUE),
                data = dat, family = "gaussian",
                control.compute = list(config = TRUE),
                control.inla = list(int.strategy = strategy))
  )
  parts <- sb_from_inla(fit)
  t_blocks <- system.time(b <- sb_blocks_auto(parts))
  t_strain <- system.time(res <- strain_test(fit, blocks = b))
  K <- parts$K
  n_flag <- sum(res$table$flagged)
  cat(sprintf("  n=%5d %3s: fit=%.1fs blocks=%.1fs strain=%.1fs (%d theta nodes, %d flags)\n",
              n, strategy, t_fit[3], t_blocks[3], t_strain[3], K, n_flag))
}

## ---- 2. n = 5000: EB is fast, CCD adds theta nodes ----
cat("n = 5000:\n")
run_rw1(5000, "eb")
run_rw1(5000, "ccd")

## ---- 3. n = 20000: EB scales linearly, CCD multiplies by K ----
## blocks and strain are the main cost; fit itself is fast for EB
cat("\nn = 20000:\n")
run_rw1(20000, "eb")
## CCD at n=20000 is slower -- strain_test cost is K * cost_per_node
run_rw1(20000, "ccd")

## ---- Try ----
## Add n = 50000: blocks still fast, strain_test is the bottleneck
## Time just the selinv: system.time(LGMdiag:::sb_selinv(parts$Qpost[[1]], Fsets))
## Compare d_target = 3 vs 5: fewer blocks at d=5, faster strain_test
## Try control = sb_control(chunk = 1000): smaller batch size, same result
