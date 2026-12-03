#' LGMdiag: Gaussianity diagnostics for latent Gaussian models
#'
#' Tests whether the latent field of a fitted latent Gaussian model is
#' Gaussian, block by block, using only the fitted Gaussian approximation.
#' No refits are needed.
#'
#' The main entry point is [strain_test()], which takes a fitted INLA
#' model and returns per-block Bayes factors, p-values, and cluster
#' assignments. The workflow is:
#'
#' ```
#' res <- strain_test(fit)
#' print(res); summary(res)
#' as.data.frame(res)
#' sb_nodes(res)
#' plot(res)
#' ```
#'
#' When a cluster is flagged, [sb_lift()] gives the matrices for a scale
#' refit with INLA's `model = "generic3"`.
#'
#' To build the input object from something other than INLA, use
#' [sb_fit_parts()].
#'
#' @seealso [strain_test()], [sb_nodes()], [sb_lift()], [sb_from_inla()],
#'   [sb_fit_parts()], [sb_blocks_auto()], [sb_control()]
#' @import Matrix
#' @importFrom methods as new
#' @keywords internal
"_PACKAGE"
