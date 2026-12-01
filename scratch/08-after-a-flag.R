## 08-after-a-flag.R -- full sb_lift workflow: flag, lift, generic3 refit.
library(INLA); library(LGMdiag)
set.seed(7)

## ---- 1. Simulate RW1 with heavy increments on 40-55 ----
n <- 1000
e <- rnorm(n - 1, sd = 0.3)
e[40:55] <- rnorm(16, sd = 1.5)
x <- cumsum(c(0, e)); x <- x - mean(x)
y <- 2 + x + rnorm(n, sd = 0.2)
dat <- data.frame(y = y, idx = 1:n)
## sb_lift needs >= 2 configurations to verify scale-only; use ccd, not eb
fit <- inla(y ~ 1 + f(idx, model = "rw1", constr = TRUE),
            data = dat, family = "gaussian",
            control.compute = list(config = TRUE),
            control.inla = list(int.strategy = "ccd"))

## ---- 2. Diagnose -- expect flags around nodes 40-55 ----
res <- strain_test(fit)
print(res)

## ---- 3. Extract lift matrices for the worst cluster ----
## sb_lift picks the highest-BF cluster by default
L <- sb_lift(fit, res)
cat(sprintf("\nLift: component=%s, nodes %d-%d (d=%d)\n",
            L$component, min(L$nodes), max(L$nodes), length(L$nodes_local)))

## ---- 4. Refit with generic3 (free scale) ----
## Q(tau, s) = tau * (C1 + C2/s). At s=1 this is the original model.
hyp_free <- list(
  prec1 = list(initial = 0, fixed = TRUE),
  prec2 = list(prior = "gaussian", param = c(0, 1)),
  prec.common = list(prior = "loggamma", param = c(1, 0.00005)))

f_free <- y ~ 1 + f(idx, model = "generic3",
                     Cmatrix = list(L$C1, L$C2),
                     hyper = hyp_free, constr = FALSE,
                     extraconstr = list(A = L$constr, e = rep(0, nrow(L$constr))))
fit_free <- inla(f_free, data = dat, family = "gaussian",
                 control.compute = list(config = TRUE))

## ---- 5. Baseline: s = 1 (no extra scale) ----
hyp_base <- hyp_free
hyp_base$prec2 <- list(initial = 0, fixed = TRUE)
f_base <- y ~ 1 + f(idx, model = "generic3",
                     Cmatrix = list(L$C1, L$C2),
                     hyper = hyp_base, constr = FALSE,
                     extraconstr = list(A = L$constr, e = rep(0, nrow(L$constr))))
fit_base <- inla(f_base, data = dat, family = "gaussian",
                 control.compute = list(config = TRUE))

## ---- 6. Posterior of s and marginal likelihood comparison ----
## s = 1/prec2; expect s > 1 on the flagged region
rn <- rownames(fit_free$summary.hyperpar)
prec_row <- grep("Cmatrix\\[\\[2\\]\\]", rn)
prec <- fit_free$summary.hyperpar[prec_row, ]
s_med  <- 1 / prec$`0.5quant`
s_q025 <- 1 / prec$`0.975quant`
s_q975 <- 1 / prec$`0.025quant`
mlik_diff <- fit_free$mlik[1, 1] - fit_base$mlik[1, 1]
cat(sprintf("\ns: median=%.2f [%.2f, %.2f]\n", s_med, s_q025, s_q975))
cat(sprintf("mlik(free) - mlik(baseline) = %.2f\n", mlik_diff))

## ---- 7. Re-diagnose the refit with the original blocks ----
## Automatic blocks would skip generic3; pass the original blocks.
res2 <- strain_test(fit_free, blocks = res$blocks)
cat(sprintf("\nFlags before: %d, after: %d\n",
            sum(res$table$flagged), sum(res2$table$flagged)))

## ---- Try ----
## Change sd = 1.5 to 3.0: bigger shock, s estimate further from 1
## Use cluster = 2 in sb_lift: refit the second cluster instead
## Try int.strategy = "ccd" for the original fit: better BF, same workflow
## Remove the refit and re-diagnose with blocks covering only 40-55
