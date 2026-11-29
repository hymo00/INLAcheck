## learn-constr.R -- See what INLA stores for constraints.
## Two models, two different A matrices.

library(INLA)

set.seed(1)
n <- 6
y <- rnorm(n)
idx <- 1:n

## =========================================================================
## Model 1: RW1 with the default sum-to-zero constraint (constr = TRUE).
## A should be a row of 1s: sum(x) = 0.
## =========================================================================
fit1 <- inla(y ~ -1 + f(idx, model = "rw1", constr = TRUE),
             data = data.frame(y = y, idx = idx),
             control.compute = list(config = TRUE))

cc1 <- fit1$misc$configs$constr
cat("=== Model 1: RW1 with constr = TRUE ===\n")
cat("nc (number of constraints):", cc1$nc, "\n")
cat("Raw A vector:", cc1$A, "\n")
cat("A as matrix (nc x n):\n")
print(matrix(cc1$A, nrow = cc1$nc, ncol = n))
cat("e (right-hand side):", cc1$e, "\n\n")

## =========================================================================
## Model 2: RW2 with constr = TRUE.
## RW2 has rank deficiency 2 (null space = constant + linear), so INLA
## imposes TWO constraints (nc = 2). A should be 2 x n.
## =========================================================================
fit2 <- inla(y ~ -1 + f(idx, model = "rw2", constr = TRUE,
                         extraconstr = list(A = matrix(1:n, 1, n), e = 0)),
             data = data.frame(y = y, idx = idx),
             control.compute = list(config = TRUE))

cc2 <- fit2$misc$configs$constr
cat("=== Model 2: RW2 with constr = TRUE ===\n")
cat("nc (number of constraints):", cc2$nc, "\n")
cat("Raw A vector:", cc2$A, "\n")
cat("A as matrix (nc x n):\n")
print(matrix(cc2$A, nrow = cc2$nc, ncol = n))
cat("e (right-hand side):", cc2$e, "\n\n")

## =========================================================================
## KEY POINT: INLA stores A as a flat vector. Is it column-major or
## row-major? With nc = 1 (Model 1) you can't tell -- both give the
## same result. But Model 2 has nc = 2, so column-major vs row-major
## gives DIFFERENT 2x6 matrices. That's why sb_inla_constr() tries
## both layouts and verifies against the fit.
## =========================================================================
