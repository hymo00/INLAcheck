## example-refit.R -- worked by-hand refit using sb_lift() and generic3.
##
## Demonstrates the full workflow:
##   1. Fit a model and diagnose with strain_test().
##   2. Extract lift matrices with sb_lift().
##   3. Refit in INLA using generic3 (free scale and baseline).
##   4. Report the posterior of s and mlik difference.
##   5. Re-diagnose the refitted model.
devtools::load_all()
library(INLA)
library(LGMdiag)

## ---- 1. Simulate RW1 with regional scale ------------------------------------
set.seed(7)
n <- 50000
e <- rnorm(n - 1, sd = 0.3)
e[40:55] <- rnorm(16, sd = 1.5)
x <- cumsum(c(0, e)); x <- x - mean(x)
y <- 2 + x + rnorm(n, sd = 0.2)

dat <- data.frame(y = y, idx = 1:n)
fit <- inla(y ~ 1 + f(idx, model = "rw1", constr = TRUE),
            data = dat, family = "gaussian",
            control.compute = list(config = TRUE),
            control.inla = list(int.strategy = "eb"))
system.time(strain_test(fit))
parts <- sb_from_inla(fit)
system.time(b <- sb_blocks_auto(parts))
system.time(strain_test(fit, blocks = b))

## ---- 2. Diagnose -------------------------------------------------------------
res <- strain_test(fit)
print(res)

## ---- 3. Extract lift matrices ------------------------------------------------
L <- sb_lift(fit, res)
cat("\nLift: component =", L$component,
    ", nodes =", paste(range(L$nodes), collapse = "-"),
    ", d =", length(L$nodes_local), "\n")

## ---- 4. Refit by hand via generic3 ------------------------------------------
## prec.common plays the role of tau (use the original model's prior; here
## INLA's default loggamma). The two Cmatrices are C1 = R - G and C2 = G.
## The scale is s = 1/prec2. The baseline model fixes s = 1 (prec2 = 1).

## Free model: log(1/s) ~ N(0, 1) prior
hyp_free <- list(
  prec1 = list(initial = 0, fixed = TRUE),
  prec2 = list(prior = "gaussian", param = c(0, 1)),
  prec.common = list(prior = "loggamma", param = c(1, 0.00005)))

f_free <- y ~ 1 + f(idx, model = "generic3",
                     Cmatrix = list(L$C1, L$C2),
                     hyper = hyp_free, constr = FALSE,
                     extraconstr = list(A = L$constr,
                                        e = rep(0, nrow(L$constr))))
fit_free <- inla(f_free, data = dat, family = "gaussian",
                 control.compute = list(config = TRUE))

## Baseline: s = 1 (prec2 fixed at exp(0) = 1)
hyp_base <- hyp_free
hyp_base$prec2 <- list(initial = 0, fixed = TRUE)

f_base <- y ~ 1 + f(idx, model = "generic3",
                     Cmatrix = list(L$C1, L$C2),
                     hyper = hyp_base, constr = FALSE,
                     extraconstr = list(A = L$constr,
                                        e = rep(0, nrow(L$constr))))
fit_base <- inla(f_base, data = dat, family = "gaussian",
                 control.compute = list(config = TRUE))

## ---- 5. Posterior of s and marginal likelihood difference --------------------
## s = 1/prec2; quantiles flip
rn <- rownames(fit_free$summary.hyperpar)
prec_row <- grep("Cmatrix\\[\\[2\\]\\]", rn)
prec <- fit_free$summary.hyperpar[prec_row, ]
s_med  <- 1 / prec$`0.5quant`
s_q025 <- 1 / prec$`0.975quant`
s_q975 <- 1 / prec$`0.025quant`
mlik_diff <- fit_free$mlik[1, 1] - fit_base$mlik[1, 1]
cat(sprintf("\ns: median = %.2f [%.2f, %.2f]\n", s_med, s_q025, s_q975))
cat(sprintf("mlik(free) - mlik(baseline) = %.2f\n", mlik_diff))

## ---- 6. Re-diagnose with the original blocks --------------------------------
## The refitted component's prior is no longer scale-only (it has two
## Cmatrices with separate precisions), so automatic blocks would skip it.
## Pass the original blocks explicitly.
res2 <- strain_test(fit_free, blocks = res$blocks)
cat("\nRe-diagnosis:\n")
print(res2)
cat(sprintf("Flags before: %d, after: %d\n",
            sum(res$table$flagged), sum(res2$table$flagged)))

## The expected output: s is clearly above 1 on the flagged region, and there
## may be residual flags because the refitted region (the cluster's nodes)
## may be narrower than the true shock (increments 40-55).

## ---- Output (pasted from one run) -------------------------------------------
#> -- Strain test ---------------------------------------------------------------
#>   gaussian likelihood * 7 hyperparameter nodes * conditional pivot
#>   34 blocks (automatic)
#>
#>   Component  Blocks  Assessed  Weakly informed  Flagged  Clusters
#>   idx            34        34                0        7         2
#>
#> -- Flagged clusters (BF >= 10) ------------------------------------------------
#>   #  Component  Nodes  Best block       BF  rho2  p_cert
#>   1  idx        37-57  40-42       2.0e3    0.71  <0.001
#>   2  idx        58-63  58-60        15.9    0.64   0.031
#>
#>   More: summary(res), as.data.frame(res), sb_nodes(res)
#>
#> Lift: component = idx , nodes = 37-57 , d = 21
#>
#> s: median = 4.44 [3.08, 6.44]
#> mlik(free) - mlik(baseline) = 10.55
#>
#> Re-diagnosis:
#> -- Strain test ---------------------------------------------------------------
#>   gaussian likelihood * 7 hyperparameter nodes * conditional pivot
#>   34 blocks (user-supplied)
#>
#>   Component  Blocks  Assessed  Weakly informed  Flagged  Clusters
#>   idx            34        34                0        2         1
#>
#> -- Flagged clusters (BF >= 10) ------------------------------------------------
#>   #  Component  Nodes  Best block    BF  rho2  p_cert
#>   1  idx        55-63  58-60       44.3  0.60   0.009
#>
#>   More: summary(res), as.data.frame(res), sb_nodes(res)
#> Flags before: 7, after: 2
