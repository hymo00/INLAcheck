# CLAUDE.md

I am learning this package (it implements my method, v17 working document).
- Explain before changing anything, and wait for my OK.
- Do not edit files in R/ unless I ask.
- Keep answers short, one point at a time.

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

Teach me git using this repo. One concept at a time:
explain it in two lines, give me the command to type myself
in the RStudio terminal or Git tab, then wait until I tell you
what happened. Start with: what is a commit, and how do I see
the history of this repo?
scratch/ is local only: ignored by git and the build.
Scoring uses eigen() per block on purpose. An eigen-free version gave only ~10% and was reverted for simplicity.

## What this is

INLAcheck is an R package providing diagnostics for latent Gaussian models (LGMs). Version 1 implements a single diagnostic: a refit-free, factorization-invariant check of latent Gaussianity (`inla.check()`), following the **v17 construction document**. The input is one Gaussian fit (from INLA or any Gaussian approximation); the output is per-block statistics: M, kappa_hat, rho2, p_univ, Bayes factor, and (Gaussian likelihood only) pbar_spec.

## Build and test commands

```bash
# Check the package (runs tests, examples, builds docs)
R CMD check .

# Build the package tarball
R CMD build .

# Install from source
R CMD INSTALL .

# Run all tests
Rscript -e "testthat::test_dir('tests/testthat')"

# Run a single test file
Rscript -e "testthat::test_file('tests/testthat/test-1-theory.R')"

# Regenerate NAMESPACE and man/ pages (roxygen2)
Rscript -e "roxygen2::roxygenise()"
```

Tests use `testthat` edition 3. INLA is optional (`Suggests`); only `inla.check.parts()` needs it. The INLA glue (`inla.R`) is **untested against a live INLA installation** -- tests use mock fit objects.

## Architecture

The package follows the v17 construction document step by step. Each R file maps to specific v17 steps and produces specific quantities. The data flows linearly:

1. **`parts.R`** -- The `sb_parts` object: the seam between INLA and the method. Holds per-node prior/posterior precisions, means, weights, and optional constraints. `sb_sigma_times()` is the **only** place the posterior covariance is touched (via stored Cholesky factors).

2. **`pivot.R`** -- v17 Step 1. Block V -> whitening map T -> posterior (b, C) -> eigen-decomposition (a, d). `sb_block_core()` is the core per-block-per-node computation that everything else consumes. Two pivot modes: marginal (default for unconstrained) and conditional (required for intrinsic/constrained models; reduces dimension by constraint rank).

3. **`inference.R`** -- v17 Steps 2-5, 7. M, kappa_hat, rho2 from the eigenvalues (a, d). p_univ (conservative certificate, any likelihood, closed-form via stop-loss/Markov), p_spec (spectral p-value, Gaussian likelihood only, Monte Carlo for non-isotropic spectra), and the reciprocal-mixture Bayes factor.

4. **`diagnose.R`** -- v17 Steps 8-10. `inla.check()` loops over nodes x blocks, integrates over hyperparameters with weights omega_k, returns the full table. `sb_classify()` partitions blocks into certified/flagged/evidence-prioritised.

5. **`blocks.R`** -- Block predeclaration: windows, graph-grown blocks, sub-blocks, validation, merging. Blocks must be fixed from model geometry before seeing data.

6. **`inla.R`** -- INLA glue. Reads `fit$misc$configs`, handles one-triangle storage, verifies constraint layout (column vs row major) against the fit itself. Self-verifying because it has never been tested against a live INLA installation.

7. **`lift.R`** -- Structure-matrix decomposition for the flagged cluster, returning C1 and C2 for `generic3` refit.

8. **`plot.R`** -- Overview (BF strips per component) and detail (posterior + BF) plots.

9. **`utils.R`** -- Small helpers: `logsumexp`, `sym_isqrt`, `sym_sqrt`, `sym_ginv`, `with_seed`.

## Key design invariants

- **Factorization invariance**: M is the same regardless of which square root of Q_VV is used as the whitening map (any T with T T' = Q_VV^{-1} gives the same result).
- **The posterior covariance is never formed explicitly.** All access goes through `sb_sigma_times(parts, k, B)` which solves with the stored Cholesky factor and applies kriging correction for constraints.
- **pbar_spec is only computed when `parts$likelihood == "gaussian"`** (v17 Sec. studyB). Non-Gaussian likelihoods get only p_univ and the BF.
- **The lift uses the conditional pivot exclusively**, even when the main diagnostic used the marginal one, because only the conditional pivot leaves the exterior law unchanged under the lift.
- **Adjacent or overlapping blocks are merged** before the lift's conjugate tilt (the product of tilts requires non-adjacency).
- **`with_seed()` isolates Monte Carlo** from the caller's RNG state.

## Test structure

Tests use independent oracles (in `helper-oracles.R`) that compute the same quantities by a different route -- dense linear algebra, moment formulas, Laguerre recursion, Monte Carlo -- so agreement is a real cross-check, not code compared with itself.

- `test-1-theory.R` -- pivot, M, factorization invariance, admissibility, constraints
- `test-2-computation.R` -- p_univ, p_spec, null sizes, Bayes factor
- `test-3-blocks.R` -- automatic blocks, windows, graph-grown blocks
- `test-4-inla-glue.R` -- mock INLA fit: triangle storage, constraint layout, contents alignment
- `test-5-interface.R` -- end-to-end: planted shock detection, hyperparameter integration
- `test-6-lift.R` -- C1+C2=R, generalised-determinant identity, null space under constraint
- `test-7-live-inla.R` -- real INLA fit through inla.check, and inla.check.lift + generic3 refit
- `test-8-plot.R` -- overview and detail plots

## Dependencies

- **Hard**: `Matrix`, `methods`, `stats`, `utils` (all base/recommended)
- **Soft**: `INLA` (only for `inla.check.parts()`), `testthat` (testing)
- Minimum R version: 4.0
