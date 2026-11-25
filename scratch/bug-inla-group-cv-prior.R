## bug-inla-group-cv-prior.R
##
## inla.group.cv(strategy = "prior") crashes on Windows.
## inla.group.cv(strategy = "posterior") works fine.
##
## INLA version: 26.9.8.3
## Platform: Windows 11, R 4.x
## Date: 2026-11-25

library(INLA)

cat("INLA version:", as.character(packageVersion("INLA")), "\n")
cat("Platform:", .Platform$OS.type, R.version$platform, "\n")
cat("R version:", R.version.string, "\n\n")

## --- Minimal model -----------------------------------------------------------

set.seed(42)
n <- 50
y <- rnorm(n)
fit <- inla(y ~ -1 + f(idx, model = "iid"),
            data = data.frame(y = y, idx = 1:n),
            control.compute = list(config = TRUE))
cat("Fit succeeded.\n\n")

## --- Posterior strategy: works ------------------------------------------------

cat("=== strategy = 'posterior' ===\n")
gcv_post <- inla.group.cv(fit, strategy = "posterior",
                           num.level.sets = 2, size.max = 4)
cat("OK. Groups:", length(gcv_post$groups), "\n")
cat("First group idx:", gcv_post$groups[[1]]$idx, "\n\n")

## --- Prior strategy: crashes -------------------------------------------------

cat("=== strategy = 'prior' ===\n")
gcv_prior <- tryCatch(
  inla.group.cv(fit, strategy = "prior",
                num.level.sets = 2, size.max = 4),
  error = function(e) {
    cat("CRASHED:", conditionMessage(e), "\n")
    NULL
  }
)

if (!is.null(gcv_prior)) {
  cat("OK. Groups:", length(gcv_prior$groups), "\n")
} else {
  cat("\nThe prior strategy crashes even on the simplest model (iid, n=50).\n")
  cat("The posterior strategy works on the same fit object.\n")
  cat("The error comes from the INLA C binary, not from R.\n")
}
