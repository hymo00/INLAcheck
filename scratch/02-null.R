## 02-null.R -- same model as 01, but with no planted strain.
## Expect zero flags under the null.
library(INLA); library(LGMdiag)
set.seed(7)

## ---- 1. Simulate a clean RW1 (no heavy increments) ----
n <- 1000
e <- rnorm(n - 1, sd = 0.3)
x <- cumsum(c(0, e)); x <- x - mean(x)
y <- 2 + x + rnorm(n, sd = 0.2)

## ---- 2. Fit ----
dat <- data.frame(y = y, idx = 1:n)
fit <- inla(y ~ 1 + f(idx, model = "rw1", constr = TRUE),
            data = dat, family = "gaussian",
            control.compute = list(config = TRUE),
            control.inla = list(int.strategy = "eb"))

## ---- 3. Diagnose -- expect no flagged clusters ----
res <- strain_test(fit)
print(res)

## ---- 4. Compare with 01's output ----
df <- as.data.frame(res)
cat("Flagged blocks:", sum(df$BF >= 10), "\n")
cat("Max BF:", round(max(df$BF), 2), "\n")
cat("Median rho2:", round(median(df$rho2), 4), "\n")
cat("Readings:\n"); print(table(df$reading))

## all BF should be close to 1 under the null
plot(df$block, log10(df$BF), type = "h", lwd = 2,
     xlab = "block", ylab = "log10(BF)",
     main = "Null: all BF near 1")
abline(h = log10(10), lty = 2, col = "red")

## ---- 5. Repeat 20 times and count the false-flag rate ----
n_flags <- integer(20)
for (rep in 1:20) {
  set.seed(rep + 100)
  e2 <- rnorm(n - 1, sd = 0.3)
  x2 <- cumsum(c(0, e2)); x2 <- x2 - mean(x2)
  y2 <- 2 + x2 + rnorm(n, sd = 0.2)
  dat2 <- data.frame(y = y2, idx = 1:n)
  fit2 <- inla(y ~ 1 + f(idx, model = "rw1", constr = TRUE),
               data = dat2, family = "gaussian",
               control.compute = list(config = TRUE),
               control.inla = list(int.strategy = "eb"))
  res2 <- strain_test(fit2)
  n_flags[rep] <- sum(res2$table$flagged)
}
cat(sprintf("False-flag rate: %d/%d runs have >= 1 flag\n",
            sum(n_flags > 0), 20))

## ---- Try ----
## Change flag_bf to 3: more flags even under the null
## Change rho2_floor to 0.5: more blocks marked "weakly informed"
## Change n to 100: rho2 near 1, all blocks assessed, still no flags
