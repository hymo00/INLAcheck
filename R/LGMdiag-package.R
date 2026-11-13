#' LGMdiag: diagnostics for latent Gaussian models
#'
#' Version 1 provides one diagnostic, the refit-free check of latent
#' Gaussianity in [heavytail()]. It follows the v17 construction document. Reading order:
#' 1. `parts.R`       the fit object: prior/posterior precisions, means, weights
#' 2. `pivot.R`       Step 1: block -> whitened pivot -> posterior (b, C) -> (a, d)
#' 3. `score.R`       Steps 2-3: M, kappa_hat, rho2 from (a, d)
#' 4. `calibration.R` Steps 4-5: p_cert (any likelihood), p_spec (Gaussian only)
#' 5. `bayesfactor.R` Step 7: log B(s) and the reciprocal-mixture BF from (a, d)
#' 6. `diagnose.R`    Steps 8-10: loop over nodes and blocks; classification
#' 7. `extension.R`   Steps 11-13: lift, tilt, region scale check, handoff
#' 8. `blocks.R`, `inla.R` block families and the INLA glue
#'
#' Workflow: [hb_from_inla()] -> [heavytail()] -> [hb_classify()] ->
#' [hb_scale_check()] -> [hb_extend()] -> verification refit ([hb_generic3()],
#' [hb_delta_s()]).
#'
#' @import Matrix
#' @importFrom methods as
#' @keywords internal
"_PACKAGE"
