# LGMdiag 1.0.0

* Automatic blocks from prior correlations at the modal theta, with
  half-overlap stride. Linear time via one selected-inverse call.
  Works with both "eb" and "ccd" fits.
* p_spec computed for flagged blocks only (saves time on large models).
* sb_refit replaced by sb_lift, which returns lift matrices for a
  generic3 refit without running INLA again.
* New print, summary, as.data.frame and sb_nodes methods for
  strain_test results.
