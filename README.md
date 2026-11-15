# LGMdiag 1.0.0

Diagnostics for latent Gaussian models (LGMs). Version 1 provides one
diagnostic: a refit-free, factorization-invariant check of latent Gaussianity,
`strain_test()`, following the **v17 construction document**. The input is one
Gaussian fit (INLA, or any Gaussian approximation passed to `sb_fit_parts()`). For each
predeclared block the package reports the statistic `M`, the attenuated
severity `kappa_hat`, the information retention `rho2`, the universal
certificate `p_cert`, the reciprocal-mixture Bayes factor, and (for a
Gaussian likelihood only) the descriptive `pbar_spec`. After that come
classification, the region-level Gaussian scale check, the reciprocal-mixture
handoff, and the verification refit.

## Installation

`LGMdiag_1.0.0.tar.gz` is both the installable package and the source folder
(unpack it with `tar xzf` to get `LGMdiag/`, ready for git).

```r
# from the file
install.packages("LGMdiag_1.0.0.tar.gz", repos = NULL, type = "source")
# from GitHub (a private repository needs a GITHUB_PAT)
remotes::install_github("<github-user>/LGMdiag")
```

INLA is optional; only `sb_from_inla()` needs it.

## Usage

```r
library(LGMdiag)
parts  <- sb_from_inla(fit)                      # fit with control.compute = list(config = TRUE)
sb_check_parts(parts)                            # always look at this for a new kind of model
blocks <- sb_blocks_windows(idx, width = 4)      # PREDECLARED
res    <- strain_test(parts, blocks); res          # Steps 1-9
cl     <- sb_classify(res, B = 1)                # Step 10
sc     <- sb_scale_check(parts, region, blocks[cl$candidates])   # Step 12
ex     <- sb_extend(parts, blocks[persisting], subblocks = ..., report_idx = ...)  # Step 13
sb_delta_s(logml_refit, logml_null, ex$logB[ex$refit_config])     # eq:Delta
```

## Code layout (read in this order)

| file | v17 | what it computes |
|---|---|---|
| `parts.R` | -- | the fit object; the one place the posterior covariance is touched (`sb_sigma_times`) |
| `pivot.R` | Step 1, eq:whiten, eq:conditional-pivot, eq:bC | block -> whitening map `T` -> posterior `(b, C)` -> spectrum `(a, d)` |
| `score.R` | Steps 2-3, eq:score, eq:Mk, eq:rho | `M`, `kappa_hat`, `rho2` from `(a, d)` |
| `calibration.R` | Steps 4-5 | `p_cert` (closed form), `p_spec` (spectral law) |
| `bayesfactor.R` | Step 7, eq:recip, eq:Bs | `log B(s)`, the reciprocal BF, the integrity check |
| `diagnose.R` | Steps 8-10 | loop over nodes x blocks, averaging over nodes, classification |
| `extension.R` | Steps 11-13 | lift, conjugate tilt, region scale check, handoff, generic3, `Delta_s` |
| `blocks.R` | Sec. Predeclaration | block families, validation, merging |
| `inla.R` | Sec. Implementation notes | INLA `configs` -> `sb_parts`, with verification |

For one block at one node, the whole diagnostic is `sb_block_core()` giving
`(a, d)`, followed by `sb_M_node(a, d)`, `sb_rho2(a)` and
`sb_logbf_node(a, d, gamma)`. `inst/walkthrough.R` recomputes each step by
hand.

See `NEWS.md` for the version history.

## Still open

- **A live-INLA regression test.** Fit a Gaussian-likelihood RW1 and an AR1 in
  R-INLA, run `sb_check_parts()` (the curvature should be the constant noise
  precision), and compare `(b, C)` with a dense computation from the same `Q`.
- **The component-level scale check (Step 12, item 1)**, which asks whether
  the hyperprior dominates. It is not automated.
- v17 checks A (MCMC), B (extension posterior), C (cost of invariance) and
  D (consequence).
