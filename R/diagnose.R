## diagnose.R -- strain_test for a family of predeclared blocks.
##
## For each node k and block V: sb_block_core() -> (a, d) -> M_k, rho2_k,
## log B_k(1/gamma), log B_k(gamma), and (Gaussian likelihood only) p_k.
## Hyperparameters are integrated with the weights omega_k:
##   Mbar = sum_k omega_k M_k          (tower property)
##   BF   = sum_k omega_k BF_k
## p_spec is evaluated at the modal node only (Gaussian likelihood).

#' Refit-free diagnostics for every predeclared block
#'
#' @param parts an `sb_parts` object.
#' @param blocks list of predeclared blocks (integer latent indices; overlap
#'   allowed).
#' @param kappa_design predeclared severity of the reciprocal alternative
#'   (default 3, so gamma = phi^2). Must not be tuned after seeing the data.
#' @param pi1 predeclared prior probability of the non-Gaussian component
#'   (default 0.5).
#' @param pivot `"auto"` (conditional when constraints exist, marginal
#'   otherwise), `"marginal"` or `"conditional"`.
#' @param rho2_min minimum informativeness (rho2 at the modal node) for the
#'   spectral p-value. Blocks below this threshold get `p_spec = NA`.
#' @param R_spec Monte Carlo draws for non-isotropic spectra (Gaussian
#'   likelihood only).
#' @param seed seed for the spectral Monte Carlo (the caller's RNG state is
#'   restored). `NULL` uses the current stream.
#' @return an object of class `strain_test` whose `table` has one row per block:
#'   `m` (pivot dimension), `size` (|V|), `boundary` (|Markov blanket|), `M`,
#'   `kappa_hat`, `rho2`, `rho2_mode`, `min_a`, `p_cert`, `P_H1` (posterior
#'   probability of H1), `D` (conflict statistic at the modal node) and, for a
#'   Gaussian likelihood, `p_spec` (at the modal node, `NA` when
#'   `rho2_mode < rho2_min`). Internal columns `logBF`, `bf_ok`, `logB_minus`,
#'   `logB_plus` are retained for the extension.
#' @export
strain_test <- function(parts, blocks, kappa_design = 3, pi1 = 0.5,
                      pivot = c("auto", "marginal", "conditional"),
                      rho2_min = 0.1, R_spec = 1e5L, seed = 1L) {
  stopifnot(inherits(parts, "sb_parts"), pi1 > 0, pi1 < 1)
  pivot <- sb_resolve_pivot(parts, match.arg(pivot))
  spec <- identical(parts$likelihood, "gaussian")

  N <- length(blocks); K <- parts$K; w <- parts$w; kmode <- which.max(w)
  gamma <- sb_gamma(kappa_design)
  cols <- sort(unique(as.integer(unlist(blocks))))
  share <- as.numeric(parts$n) * length(cols) <= getOption("LGMdiag.share_limit", 2e7)
  G <- if (spec) with_seed(seed, matrix(stats::rchisq(max(lengths(blocks)) * R_spec, 1),
                                        max(lengths(blocks))))
  Mk <- rho2k <- lBm <- lBp <- mina <- matrix(NA_real_, N, K)
  p_spec_mode <- rep(NA_real_, N)
  dims <- integer(N); D <- rep(NA_real_, N)

  for (k in seq_len(K)) {
    SQ <- if (share) sb_sigma_times(parts, k, parts$Qprior[[k]][, cols, drop = FALSE])
    for (i in seq_len(N)) {
      V <- blocks[[i]]
      cr <- sb_block_core(parts, V, k, pivot,
                          SQ = if (share) SQ[, match(V, cols), drop = FALSE])
      dims[i] <- cr$m
      Mk[i, k]    <- sb_M_node(cr$a, cr$d)
      rho2k[i, k] <- sb_rho2(cr$a)
      mina[i, k]  <- min(cr$a)
      bf <- sb_logbf_node(cr$a, cr$d, gamma)
      lBm[i, k] <- bf[1]; lBp[i, k] <- bf[2]
      if (spec && k == kmode) p_spec_mode[i] <- sb_pspec(Mk[i, k], cr$a, G = G)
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
  BF <- exp(logBF)
  P_H1 <- ifelse(ok, pi1 * BF / ((1 - pi1) + pi1 * BF), NA_real_)
  adj <- sb_adjacency(parts$Qprior[[kmode]])
  rho2_mode <- rho2k[, kmode]
  tab <- data.frame(
    block = seq_len(N), m = dims, size = lengths(blocks),
    boundary = vapply(blocks, function(V) length(sb_boundary(adj, V)), 1L),
    M = Mbar, kappa_hat = sb_kappa(Mbar, dims), rho2 = as.numeric(rho2k %*% w),
    rho2_mode = rho2_mode, min_a = apply(mina, 1, min),
    p_cert = mapply(sb_pcert, Mbar, dims),
    P_H1 = P_H1,
    logBF = logBF, bf_ok = ok, logB_minus = logB_minus, logB_plus = logB_plus, D = D)
  if (spec) tab$p_spec <- p_spec_mode
  structure(list(table = tab, blocks = blocks, pivot = pivot, M_node = Mk, w = w,
                 likelihood = parts$likelihood, kappa_design = kappa_design,
                 gamma = gamma, pi1 = pi1, rho2_min = rho2_min),
            class = "strain_test")
}

#' Classify blocks: certified, flagged by evidence, flagged by spectrum
#'
#' Three categories:
#' * **certified** (any likelihood): `p_cert <= alpha`.
#' * **flagged_evidence** (any likelihood): `P_H1 >= evidence_threshold`.
#' * **flagged_spectral** (Gaussian likelihood only): `p_spec <= alpha`.
#'
#' @param obj a `strain_test` object.
#' @param alpha significance threshold for `p_cert` and `p_spec`.
#' @param evidence_threshold threshold on `P_H1` for evidence-based flagging.
#' @return a list with `alpha`, `evidence_threshold`, `certified`,
#'   `flagged_evidence`, `flagged_spectral`, `candidates` (the union) and the
#'   descriptive aggregate strain `T`.
#' @export
sb_classify <- function(obj, alpha = 0.05, evidence_threshold = 0.75) {
  tab <- obj$table
  certified <- which(tab$p_cert <= alpha)
  flagged_evidence <- which(!is.na(tab$P_H1) & tab$P_H1 >= evidence_threshold)
  flagged_spectral <- if (!is.null(tab$p_spec))
    which(tab$p_spec <= alpha & tab$rho2_mode >= obj$rho2_min) else integer(0)
  list(alpha = alpha, evidence_threshold = evidence_threshold,
       certified = certified, flagged_evidence = flagged_evidence,
       flagged_spectral = flagged_spectral, T = sum(tab$M),
       candidates = sort(unique(c(certified, flagged_evidence, flagged_spectral))))
}

#' @exportS3Method base::print
print.strain_test <- function(x, n = 10L, ...) {
  tab <- x$table
  cat(sprintf("strain_test: %d blocks, %d node(s), likelihood %s, pivot %s, kappa_design %g, pi1 %g\n",
              nrow(tab), length(x$w), x$likelihood, x$pivot, x$kappa_design, x$pi1))
  key <- if (!is.null(tab$p_spec)) tab$p_spec else -tab$P_H1
  cols <- intersect(c("block", "m", "M", "kappa_hat", "rho2", "p_cert", "P_H1",
                      "p_spec"), names(tab))
  sub <- utils::head(tab[order(key), cols], n)
  fmt <- format(sub, digits = 3)
  ## colour rho2 red when rho2_mode < rho2_min (block barely informed)
  low <- tab$rho2_mode[order(key)][seq_len(nrow(sub))] < x$rho2_min
  if (any(low))
    fmt$rho2[low] <- paste0("\033[31m", fmt$rho2[low], "\033[0m")
  print(fmt, row.names = FALSE)
  if (nrow(tab) > n) cat(sprintf("  ... %d more blocks\n", nrow(tab) - n))
  notes <- c("kappa_hat attenuated by rho2 (small rho2 + unremarkable M = weakly informed, not Gaussian)")
  if (any(low))
    notes <- c(notes, "\033[31mrho2 in red\033[0m: modal-node rho2 below threshold; p_spec suppressed")
  if (any(!tab$bf_ok))
    notes <- c(notes, sprintf("BF unavailable in %d block(s)", sum(!tab$bf_ok)))
  cat("Notes:\n"); cat(paste(" -", notes), sep = "\n")
  invisible(x)
}
