## 04-blocks.R -- four ways to supply blocks.
library(INLA); library(LGMdiag)
set.seed(7)

## ---- 1. Simulate planted RW1 ----
n <- 1000
e <- rnorm(n - 1, sd = 0.3)
e[40:55] <- rnorm(16, sd = 1.5)
x <- cumsum(c(0, e)); x <- x - mean(x)
y <- 2 + x + rnorm(n, sd = 0.2)
dat <- data.frame(y = y, idx = 1:n)
fit <- inla(y ~ 1 + f(idx, model = "rw1", constr = TRUE),
            data = dat, family = "gaussian",
            control.compute = list(config = TRUE),
            control.inla = list(int.strategy = "eb"))
parts <- sb_from_inla(fit)

## ---- 2. Default (prior-correlation blocks) ----
## Automatic blocks from the prior graph, d_target = 3 (pivot dimension)
res_auto <- strain_test(fit)
b_auto <- res_auto$blocks
cat("Auto: ", length(b_auto), "blocks, sizes",
    paste(range(lengths(b_auto)), collapse = "-"), "\n")

## ---- 3. User-supplied: contiguous regions of 10 nodes ----
idx <- sb_component_index(parts, "idx")
b_user <- split(idx, ceiling(seq_along(idx) / 10))
b_user <- lapply(b_user, as.integer)
res_user <- strain_test(fit, blocks = b_user)
cat("User (10-node):", length(b_user), "blocks\n")

## ---- 4. Pair blocks: every consecutive pair, d = 1 after constraint ----
## m = 2, constraint rank = 1 on most pairs, so d = 1 (univariate test).
b_pairs <- split(idx, ceiling(seq_along(idx) / 2))
b_pairs <- lapply(b_pairs, as.integer)
res_pairs <- strain_test(fit, blocks = b_pairs)
cat("Pairs:", length(b_pairs), "blocks\n")

## ---- 5. Smaller d_target ----
## d_target = 5: larger blocks, fewer of them
b5 <- sb_blocks_auto(parts, d_target = 5)
res5 <- strain_test(fit, blocks = b5)
cat("d=5:", length(b5), "blocks, sizes",
    paste(range(lengths(b5)), collapse = "-"), "\n")

## ---- 6. Compare flags across the four ----
compare <- data.frame(
  method = c("auto (d=3)", "user (10-node)", "pairs (d=1)", "auto (d=5)"),
  n_blocks = c(length(b_auto), length(b_user), length(b_pairs), length(b5)),
  flagged = c(sum(res_auto$table$flagged), sum(res_user$table$flagged),
              sum(res_pairs$table$flagged), sum(res5$table$flagged)),
  rho2_med = round(c(median(res_auto$table$rho2), median(res_user$table$rho2),
                     median(res_pairs$table$rho2), median(res5$table$rho2)), 4))
print(compare)

## ---- Try ----
## Change the user blocks to 5 nodes: smaller blocks, more of them
## Change d_target to 8: even larger blocks, test whether shock still detected
## Use split(idx[40:55], ceiling(seq_along(40:55)/2)): pairs on the planted stretch
## Try d_target = 3 vs 5 on a null fit: should both give zero flags
