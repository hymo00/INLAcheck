
library(INLA)
inla.setOption(smtp = "default")
set.seed(42)
n <- 50
y <- rnorm(n)
fit <- inla(y ~ -1 + f(idx, model = "iid"),
            data = data.frame(y = y, idx = 1:n),
            control.compute = list(config = TRUE))



cat("=== strategy = 'posterior' ===\n")
gcv_post <- inla.group.cv(fit, strategy = "posterior",
                           num.level.sets = 2, size.max = 4)
length(gcv_post$groups)
gcv_post$groups[[1]]$idx


gcv_prior <- inla.group.cv(fit, strategy = "prior",
                num.level.sets = 2, size.max = 4)


