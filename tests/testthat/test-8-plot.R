## Plotting: plot.strain_test overview and detail views.

test_that("plot overview and detail run without error and return data.frame", {
  set.seed(40)
  n <- 200; Q <- ar1(n, 0.8, 2)
  x <- backsolve(chol(as.matrix(Q)), rnorm(n))
  x[101:104] <- x[101:104] + c(3, -3, 3, -3)
  pr <- gauss_parts(Q, x + rnorm(n) * 0.5, 4)
  pr$contents <- list(tag = "idx", start = 1L, length = n)
  res <- strain_test(pr, test_windows(1:n, 4))
  ## Overview
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  df <- plot(res)
  expect_s3_class(df, "data.frame")
  expect_true(all(c("component", "type", "item", "lo", "hi", "log10BF",
                     "informed", "cluster") %in% names(df)))
  expect_true(all(df$type == "graph"))
  expect_true(nrow(df) > 0)
  ## Detail
  df2 <- plot(res, component = "idx")
  expect_s3_class(df2, "data.frame")
  expect_true(nrow(df2) > 0)
  ## With xlim
  df3 <- plot(res, component = "idx", xlim = c(90, 120))
  expect_s3_class(df3, "data.frame")
})

test_that("sb_parts input (no summaries) plots BF only without error", {
  set.seed(91)
  n <- 20; Q <- ar1(n, 0.7, 2)
  y <- backsolve(chol(as.matrix(Q)), rnorm(n)) + rnorm(n)
  pr <- gauss_parts(Q, y, 1)
  pr$contents <- list(tag = "x", start = 1L, length = n)
  res <- strain_test(pr, test_windows(1:n, 4))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  df <- plot(res)
  expect_s3_class(df, "data.frame")
  ## Detail should work (no posterior panel since no INLA summaries)
  df2 <- plot(res, component = "x")
  expect_s3_class(df2, "data.frame")
  ## model should be NA
  expect_true(is.na(res$component_info[["x"]]$model))
})
