#' INLAcheck: Gaussianity diagnostics for latent Gaussian models
#'
#' Tests whether the latent field of a fitted latent Gaussian model is
#' Gaussian, block by block, using only the fitted Gaussian approximation.
#' No refits are needed.
#'
#' The main entry point is [inla.check()], which takes a fitted INLA
#' model and returns per-block Bayes factors, p-values, and cluster
#' assignments. The workflow is:
#'
#' ```
#' res <- inla.check(fit)
#' print(res); summary(res)
#' as.data.frame(res)
#' inla.check.nodes(res)
#' plot(res)
#' ```
#'
#' When a cluster is flagged, [inla.check.lift()] gives the matrices for a scale
#' refit with INLA's `model = "generic3"`.
#'
#' To build the input object from something other than INLA, use
#' [inla.check.parts.manual()].
#'
#' @seealso [inla.check()], [inla.check.nodes()], [inla.check.lift()], [inla.check.parts()],
#'   [inla.check.parts.manual()], [inla.check.blocks()], [inla.check.control()]
#' @import Matrix
#' @importFrom methods as new
#' @keywords internal
"_PACKAGE"
