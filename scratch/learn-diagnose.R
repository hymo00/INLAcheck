## learn-diagnose.R -- Using strain_test() and reading the output.
##
## diagnose.R holds the user-facing layer:
##   strain_test()          -- run the diagnostic
##   print(res)             -- verdict: is anything wrong?
##   summary(res)           -- cluster details (where, how strong)
##   as.data.frame(res)     -- per-block table (full = TRUE for all columns)
##   sb_nodes(res)          -- per-node max BF (for spatial work)

devtools::load_all()
library(INLA)
library(Matrix)

rm(list = ls())

## =========================================================================
## 1. FIT A MODEL
## =========================================================================

set.seed(42)
n <- 200
x_true <- cumsum(rnorm(n, sd = 0.5))
y <- x_true + rnorm(n, sd = 1)

fit <- inla(y ~ -1 + f(idx, model = "rw1", constr = FALSE),
            data = data.frame(y = y, idx = 1:n),
            control.compute = list(config = TRUE))

parts <- sb_from_inla(fit)
blocks <- sb_blocks_windows(1:n, width = 4, step = 2)


## =========================================================================
## 2. RUN AND PRINT
##    print(res) answers: "Is anything wrong, and can the data tell?"
## =========================================================================

res <- strain_test(parts, blocks)
res                                    # same as print(res)


## =========================================================================
## 3. SUMMARY
##    summary(res) answers: "Where exactly, and how strong?"
##    Shows the cluster table: flagged blocks grouped by overlap.
## =========================================================================

summary(res)


## =========================================================================
## 4. AS.DATA.FRAME
##    as.data.frame(res) answers: "Give me everything."
##    Default: block, component, BF, rho2, kappa_hat, p_spec, reading.
##    full = TRUE adds: m, size, n_obs_nodes, rho2_mode, p_cert, cluster.
## =========================================================================

head(as.data.frame(res), 10)
head(as.data.frame(res, full = TRUE), 10)

## Filter to flagged blocks only:
as.data.frame(res, flagged = TRUE)


## =========================================================================
## 5. WHAT THE COLUMNS MEAN
##
##  BF        Bayes factor. BF >= 10 -> flagged as "strain".
##  rho2      informativeness. Near 0 = data can't see this block.
##  kappa_hat attenuated excess kurtosis (underestimates by factor ~rho2).
##  p_spec    spectral p-value (Gaussian likelihood only; NA if weakly informed).
##  reading   three-way verdict:
##              "strain"                        BF >= flag_bf
##              "no strain (informed)"          BF < flag_bf, good rho2
##              "weakly informed, not assessed" low rho2
##
##  Extra (full = TRUE):
##    m, size, n_obs_nodes, rho2_mode, p_cert, cluster
## =========================================================================


## =========================================================================
## SUMMARY
##
##  INLA fit -> sb_from_inla() -> parts
##  -> sb_blocks_windows() -> blocks
##  -> strain_test(parts, blocks) -> res
##  -> print(res)             is anything wrong?
##  -> summary(res)           cluster details
##  -> as.data.frame(res)     per-block table
##  -> sb_nodes(res)          per-node (for spatial work)
## =========================================================================
