## Live INLA: real fit through inla.check, and inla.check.lift + generic3 refit.

test_that("real INLA fit through inla.check", {
  skip_if_no_inla()
  set.seed(200)
  n <- 60
  x <- cumsum(rnorm(n - 1, sd = 0.3))
  y <- c(0, x) + rnorm(n, sd = 0.2)
  dat <- data.frame(y = y, idx = 1:n)
  fit <- INLA::inla(y ~ 1 + f(idx, model = "rw1", constr = TRUE),
                    data = dat, family = "gaussian",
                    control.compute = list(config = TRUE))
  res <- inla.check(fit)
  expect_s3_class(res, "inla.check")
  expect_gt(nrow(res$table), 0)
  expect_true(all(is.finite(res$table$M)))
  expect_true(all(res$table$rho2 >= 0 & res$table$rho2 <= 1))
})

test_that("inla.check.lift + generic3 refit: s > 1 on planted case", {
  skip_if_no_inla()
  set.seed(201)
  n <- 80
  e <- rnorm(n - 1, sd = 0.3)
  e[30:45] <- rnorm(16, sd = 6)
  x <- cumsum(c(0, e)); x <- x - mean(x)
  y <- 2 + x + rnorm(n, sd = 0.2)
  dat <- data.frame(y = y, idx = 1:n)
  fit <- INLA::inla(y ~ 1 + f(idx, model = "rw1", constr = TRUE),
                    data = dat, family = "gaussian",
                    control.compute = list(config = TRUE))
  res <- inla.check(fit)
  expect_true(any(res$table$flagged))
  L <- inla.check.lift(fit, res)
  expect_true(!is.null(L$C1) && !is.null(L$C2))
  ## Refit via generic3: free scale
  hyp_free <- list(
    prec1 = list(initial = 0, fixed = TRUE),
    prec2 = list(prior = "gaussian", param = c(0, 1)),
    prec.common = list(prior = "loggamma", param = c(1, 0.00005)))
  f_free <- y ~ 1 + f(idx, model = "generic3",
                       Cmatrix = list(L$C1, L$C2),
                       hyper = hyp_free, constr = FALSE,
                       extraconstr = list(A = L$constr,
                                          e = rep(0, nrow(L$constr))))
  fit_free <- INLA::inla(f_free, data = dat, family = "gaussian",
                         control.compute = list(config = TRUE))
  ## Baseline: s = 1
  hyp_base <- hyp_free
  hyp_base$prec2 <- list(initial = 0, fixed = TRUE)
  f_base <- y ~ 1 + f(idx, model = "generic3",
                       Cmatrix = list(L$C1, L$C2),
                       hyper = hyp_base, constr = FALSE,
                       extraconstr = list(A = L$constr,
                                          e = rep(0, nrow(L$constr))))
  fit_base <- INLA::inla(f_base, data = dat, family = "gaussian",
                         control.compute = list(config = TRUE))
  ## s should be > 1 for the planted region
  rn <- rownames(fit_free$summary.hyperpar)
  prec_row <- grep("Cmatrix\\[\\[2\\]\\]", rn)
  s_med <- 1 / fit_free$summary.hyperpar[prec_row, "0.5quant"]
  expect_gt(s_med, 1)
  ## Free model should have better marginal likelihood
  mlik_diff <- fit_free$mlik[1, 1] - fit_base$mlik[1, 1]
  expect_gt(mlik_diff, 0)
})
