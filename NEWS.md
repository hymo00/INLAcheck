# LGMdiag 1.0.0

* First release under the name **LGMdiag** (previously developed as
  `heavytail`, versions 0.3.1 to 0.5.0). The name now covers diagnostics for
  latent Gaussian models in general; version 1 contains one diagnostic, the
  latent-Gaussianity check `strain_test()`.
* The computations are unchanged from heavytail 0.5.0.
* The speed option `heavytail.share_limit` is renamed `LGMdiag.share_limit`.

# heavytail 0.5.0

* Aligned with the v17 construction document: `pbar_spec` only for a declared
  Gaussian family and labelled descriptive; `sb_extend()` returns `logB` and
  `refit_config` for the verification discrepancy `Delta_s`; `sb_scale_check()`
  returns `exact`; the free atom grid moved to the internal `sb_mixture()`.
* Removed: Kish ratio, inter-block coupling, `P_any`, `hyper_post`,
  `plot.strain_test()`, `sb_inla()`.
* New tests: Haar identity, factorization invariance, no `pbar_spec` for a
  non-Gaussian family, `logB` per atom.

# heavytail 0.4.0

* Rewrite of 0.3.1: one code path, conditional pivot under constraints,
  self-verifying INLA glue, roxygen documentation, testthat suite.
