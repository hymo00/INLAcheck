## test-constr-Q.R -- Does INLA bake the constraint into Qpost?
## Compare Qpost from the same model with and without constr = TRUE.

library(INLA)
library(Matrix)

set.seed(1)
n <- 6
y <- rnorm(n)
idx <- 1:n

## Model WITHOUT constraint
fit_no <- inla(y ~ -1 + f(idx, model = "rw1", constr = FALSE),
               data = data.frame(y = y, idx = idx),
               control.compute = list(config = TRUE))

## Model WITH constraint
fit_yes <- inla(y ~ -1 + f(idx, model = "rw1", constr = TRUE),
                data = data.frame(y = y, idx = idx),
                control.compute = list(config = TRUE))

## Extract Qpost from the first configuration
Q_no  <- fit_no$misc$configs$config[[1]]$Q
Q_yes <- fit_yes$misc$configs$config[[1]]$Q

cat("=== Qpost WITHOUT constraint ===\n")
print(as.matrix(Q_no))

cat("\n=== Qpost WITH constraint ===\n")
print(as.matrix(Q_yes))

cat("\n=== Difference (max abs) ===\n")
cat(max(abs(as.matrix(Q_yes) - as.matrix(Q_no))), "\n")

## Also check Qprior
Qp_no  <- fit_no$misc$configs$config[[1]]$Qprior
Qp_yes <- fit_yes$misc$configs$config[[1]]$Qprior

cat("\n=== Qprior WITHOUT constraint ===\n")
print(as.matrix(Qp_no))

cat("\n=== Qprior WITH constraint ===\n")
print(as.matrix(Qp_yes))

cat("\n=== Qprior difference (max abs) ===\n")
cat(max(abs(as.matrix(Qp_yes) - as.matrix(Qp_no))), "\n")

## Check the posterior means
mu_no  <- fit_no$misc$configs$config[[1]]$mean
mu_yes <- fit_yes$misc$configs$config[[1]]$mean

cat("\n=== Posterior mean WITHOUT constraint ===\n")
cat(round(mu_no, 4), "\n")
cat("sum:", sum(mu_no), "\n")

cat("\n=== Posterior mean WITH constraint ===\n")
cat(round(mu_yes, 4), "\n")
cat("sum:", sum(mu_yes), "\n")
