#' LGMdiag: diagnostics for latent Gaussian models
#'
#' Provides a refit-free check of latent Gaussianity and a scale refit for
#' flagged clusters. Three-call workflow:
#'
#' ```
#' res  <- strain_test(fit)      # flags, BF, rho2, clusters
#' fit2 <- sb_refit(fit, res)    # INLA refit with per-cluster scale
#' strain_test(fit2)             # re-diagnose
#' ```
#'
#' Reading order:
#' 1. `parts.R`       the fit object: prior/posterior precisions, means, weights, helpers
#' 2. `pivot.R`       block -> whitened pivot -> posterior (b, C) -> (a, d)
#' 3. `inference.R`   M, kappa_hat, rho2, p_cert, p_spec, log B(s), BF from (a, d)
#' 4. `diagnose.R`    loop over nodes and blocks; reporting
#' 5. `extension.R`   lift-matrix builder for the scale refit
#' 6. `blocks.R`, `inla.R` block families and the INLA glue
#'
#' @import Matrix
#' @importFrom methods as new
#' @importFrom stats setNames
#' @keywords internal
"_PACKAGE"
