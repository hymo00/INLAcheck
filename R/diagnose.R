## diagnose.R -- v17 Steps 3-10 for a family of predeclared blocks.
##
## For each node k and block V: hb_block_core() -> (a, d) -> M_k, rho2_k,
## log B_k(1/gamma), log B_k(gamma), and (Gaussian likelihood only) p_k.
## Hyperparameters are integrated with the weights omega_k:
##   Mbar      = sum_k omega_k M_k          (= E_0[S_m | Y], tower property)
##   BF        = sum_k omega_k BF_k          (prop:bf (iii))
##   pbar_spec = sum_k omega_k p_k           (eq:pspecbar; descriptive, Sec. spec-hyper)
## pbar_spec is computed only when the DECLARED family is Gaussian
## (Sec. "Checking that the likelihood is Gaussian"); v17 uses no approximate
## spectral law for other likelihoods (Sec. studyB).

#' Refit-free diagnostics for every predeclared block
#'
#' @param parts an `hb_parts` object.
#' @param blocks list of predeclared blocks (integer latent indices; overlap
#'   allowed).
#' @param kappa_design predeclared severity of the reciprocal alternative
#'   (default 3, so gamma = phi^2). Must not be tuned after seeing the data.
#' @param pivot `"auto"` (conditional when constraints exist, marginal
#'   otherwise), `"marginal"` or `"conditional"`.
#' @param R_spec Monte Carlo draws for non-isotropic spectra (Gaussian
#'   likelihood only).
#' @param seed seed for the spectral Monte Carlo (the caller's RNG state is
#'   restored). `NULL` uses the current stream.
#' @return an object of class `heavytail` whose `table` has one row per block:
#'   `m` (pivot dimension), `size` (|V|), `boundary` (|Markov blanket|), `M`,
#'   `kappa_hat`, `rho2`, `min_a`, `p_cert`, `logBF`, `bf_ok`, `logB_minus`,
#'   `logB_plus`, `D` (conflict statistic at the modal node) and, for a
#'   Gaussian likelihood, `pbar_spec`.
#' @export
heavytail <- function(parts, blocks, kappa_design = 3,
                      pivot = c("auto", "marginal", "conditional"),
                      R_spec = 1e5L, seed = 1L) {
  stopifnot(inherits(parts, "hb_parts"))
  pivot <- hb_resolve_pivot(parts, match.arg(pivot))
  spec <- identical(parts$likelihood, "gaussian")

  N <- length(blocks); K <- parts$K; w <- parts$w; kmode <- which.max(w)
  gamma <- hb_gamma(kappa_design)
  cols <- sort(unique(as.integer(unlist(blocks))))
  ## One multi-RHS solve per node shared by all blocks, unless it would be too
  ## large; then one solve per block. Speed/memory only, never results.
  share <- as.numeric(parts$n) * length(cols) <= getOption("LGMdiag.share_limit", 2e7)
  G <- if (spec) with_seed(seed, matrix(stats::rchisq(max(lengths(blocks)) * R_spec, 1),
                                        max(lengths(blocks))))
  Mk <- rho2k <- lBm <- lBp <- pk <- mina <- matrix(NA_real_, N, K)
  dims <- integer(N); D <- rep(NA_real_, N)

  for (k in seq_len(K)) {
    SQ <- if (share) hb_sigma_times(parts, k, parts$Qprior[[k]][, cols, drop = FALSE])
    for (i in seq_len(N)) {
      V <- blocks[[i]]
      cr <- hb_block_core(parts, V, k, pivot,
                          SQ = if (share) SQ[, match(V, cols), drop = FALSE])
      dims[i] <- cr$m
      Mk[i, k]    <- hb_M_node(cr$a, cr$d)
      rho2k[i, k] <- hb_rho2(cr$a)
      mina[i, k]  <- min(cr$a)
      bf <- hb_logbf_node(cr$a, cr$d, gamma)
      lBm[i, k] <- bf[1]; lBp[i, k] <- bf[2]
      if (spec) pk[i, k] <- hb_pspec(Mk[i, k], cr$a, G = G)
      if (k == kmode && all(cr$a > 1e-12)) D[i] <- sum(cr$d^2 / cr$a)
    }
  }

  ## integrate over hyperparameter nodes; BF unavailable if any node fails
  Mbar <- as.numeric(Mk %*% w)
  ok <- apply(is.finite(lBm), 1, all)
  agg <- function(L) ifelse(ok, apply(sweep(L, 2, log(w), `+`), 1, logsumexp), NA_real_)
  logB_minus <- agg(lBm); logB_plus <- agg(lBp)
  logBF <- ifelse(ok, mapply(function(x, y) logsumexp(c(log(gamma / (gamma + 1)) + x,
                                                        log(1 / (gamma + 1)) + y)),
                             logB_minus, logB_plus), NA_real_)
  adj <- hb_adjacency(parts$Qprior[[kmode]])
  tab <- data.frame(
    block = seq_len(N), m = dims, size = lengths(blocks),
    boundary = vapply(blocks, function(V) length(hb_boundary(adj, V)), 1L),
    M = Mbar, kappa_hat = hb_kappa(Mbar, dims), rho2 = as.numeric(rho2k %*% w),
    min_a = apply(mina, 1, min),
    p_cert = mapply(hb_pcert, Mbar, dims),
    logBF = logBF, bf_ok = ok, logB_minus = logB_minus, logB_plus = logB_plus, D = D)
  if (spec) tab$pbar_spec <- as.numeric(pk %*% w)
  structure(list(table = tab, blocks = blocks, pivot = pivot, M_node = Mk, w = w,
                 likelihood = parts$likelihood, kappa_design = kappa_design, gamma = gamma),
            class = "heavytail")
}

#' Classify blocks: certified / flagged / evidence-prioritised (v17 Step 10)
#'
#' Three categories that must not be merged in reports:
#' * **certified** (any likelihood): `p_cert <= rho_loc`; the expected number
#'   of false certifications under the null is at most `B`.
#' * **flagged** (Gaussian likelihood, exploratory): `pbar_spec <= rho_loc`.
#'   The raw average carries no general level guarantee; with
#'   `flag_rule = "double"` the rule is `min(1, 2 pbar_spec) <= rho_loc`, valid
#'   under the joint prior-predictive null with exact integration
#'   (prop:integrated-spec-scope).
#' * **evidence-prioritised** (any likelihood): blocks ordered by BF, optionally
#'   cut at a predeclared `bf_threshold`. A modelling priority, not error control.
#'
#' @param obj a `heavytail` object.
#' @param B target expected number of false certifications (`rho_loc = B / N`).
#' @param flag_rule `"raw"` or `"double"`.
#' @param bf_threshold optional predeclared threshold on the BF scale (not log).
#' @return a list with `rho_loc`, `certified`, `flagged`, `evidence_ranked`,
#'   `candidates` and the descriptive aggregate strain `T`.
#' @export
hb_classify <- function(obj, B = 1, flag_rule = c("raw", "double"), bf_threshold = NULL) {
  flag_rule <- match.arg(flag_rule)
  tab <- obj$table; rho_loc <- B / nrow(tab)
  certified <- which(tab$p_cert <= rho_loc)
  flagged <- integer(0)
  if (!is.null(tab$pbar_spec)) {
    p <- if (flag_rule == "double") pmin(1, 2 * tab$pbar_spec) else tab$pbar_spec
    flagged <- which(p <= rho_loc)
  }
  ranked <- order(-ifelse(is.na(tab$logBF), -Inf, tab$logBF))
  if (!is.null(bf_threshold)) ranked <- ranked[which(tab$logBF[ranked] >= log(bf_threshold))]
  list(rho_loc = rho_loc, certified = certified, flagged = flagged, flag_rule = flag_rule,
       evidence_ranked = ranked, T = sum(tab$M),
       candidates = sort(unique(c(certified, flagged,
                                  if (!is.null(bf_threshold)) ranked))))
}

#' @exportS3Method base::print
print.heavytail <- function(x, n = 10L, ...) {
  tab <- x$table
  cat(sprintf("heavytail: %d blocks, %d node(s), likelihood %s, pivot %s, kappa_design %g\n",
              nrow(tab), length(x$w), x$likelihood, x$pivot, x$kappa_design))
  key <- if (!is.null(tab$pbar_spec)) tab$pbar_spec else -tab$logBF
  cols <- intersect(c("block", "m", "M", "kappa_hat", "rho2", "p_cert", "pbar_spec",
                      "logBF"), names(tab))
  print(format(utils::head(tab[order(key), cols], n), digits = 3), row.names = FALSE)
  if (nrow(tab) > n) cat(sprintf("  ... %d more blocks\n", nrow(tab) - n))
  cat("  kappa_hat is attenuated by rho2: small rho2 + unremarkable M = weakly informed, not Gaussian.\n")
  if (!is.null(tab$pbar_spec))
    cat("  pbar_spec is a descriptive posterior average; min(1, 2 pbar_spec) is the calibrated version.\n")
  if (any(!tab$bf_ok)) cat(sprintf("  BF unavailable in %d block(s): integrity check failed.\n",
                                   sum(!tab$bf_ok)))
  invisible(x)
}
