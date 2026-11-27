#' LGMdiag: diagnostics for latent Gaussian models
#'
#' Provides a refit-free check of latent Gaussianity. Workflow:
#'
#' ```
#' res <- strain_test(fit)       # flags, BF, rho2, clusters
#' print(res); summary(res)      # inspect; sb_nodes(res) for per-node table
#' L <- sb_lift(fit, res)        # lift matrices for a generic3 refit
#' ```
#'
#' For a worked refit example using the lift matrices, see
#' `scratch/example-refit.R`.
#'
#' Reading order:
#' 1. `parts.R`       the fit object: prior/posterior precisions, means, weights, helpers
#' 2. `pivot.R`       block -> whitened pivot -> posterior (b, C) -> (a, d)
#' 3. `inference.R`   M, kappa_hat, rho2, p_cert, p_spec, log B(s), BF from (a, d)
#' 4. `diagnose.R`    loop over nodes and blocks; reporting
#' 5. `lift.R`        lift-matrix decomposition for scale refits
#' 6. `blocks.R`, `inla.R` block families and the INLA glue
#'
#' @import Matrix
#' @importFrom methods as new
#' @keywords internal
"_PACKAGE"
