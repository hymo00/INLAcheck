#' LGMdiag: refit-free Gaussianity check for latent Gaussian models
#'
#' Checks whether the latent field of a fitted model looks Gaussian,
#' using only the fitted model. No refits.
#'
#' ```
#' res <- strain_test(fit)       # flags, BF, \eqn{\rho^2}, clusters
#' print(res); summary(res)      # inspect; sb_nodes(res) for per-node table
#' L <- sb_lift(fit, res)        # lift matrices for a generic3 refit
#' ```
#'
#' Reading order:
#' 1. `parts.R`       the fit object
#' 2. `pivot.R`       block pivot and posterior (a, d)
#' 3. `inference.R`   calibration, Bayes factor, p-values
#' 4. `diagnose.R`    batch scoring and reporting
#' 5. `lift.R`        lift matrices for scale refits
#' 6. `blocks.R`      automatic blocks from prior correlation
#' 7. `inla.R`        INLA glue
#'
#' @import Matrix
#' @importFrom methods as new
#' @keywords internal
"_PACKAGE"
