#' LGMdiag: diagnostics for latent Gaussian models
#'
#' Version 1 provides one diagnostic, the refit-free check of latent
#' Gaussianity in [strain_test()]. Reading order:
#' 1. `parts.R`       the fit object: prior/posterior precisions, means, weights, helpers
#' 2. `pivot.R`       block -> whitened pivot -> posterior (b, C) -> (a, d)
#' 3. `inference.R`   M, kappa_hat, rho2, p_cert, p_spec, log B(s), BF from (a, d)
#' 4. `diagnose.R`    loop over nodes and blocks; classification
#' 5. `extension.R`   lift, tilt, region scale check, handoff
#' 6. `blocks.R`, `inla.R` block families and the INLA glue
#'
#' Workflow: [sb_from_inla()] -> [strain_test()] -> [sb_classify()] ->
#' [sb_scale_check()] -> [sb_extend()] -> verification refit ([sb_generic3()],
#' [sb_delta_s()]).
#'
#' @import Matrix
#' @importFrom methods as
#' @keywords internal
"_PACKAGE"
