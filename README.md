# LGMdiag

Checks whether the latent field of a latent Gaussian model fitted with INLA
looks Gaussian, using only the fitted model. No refits.

The latent field is split into small blocks of correlated nodes. For each
block, the test compares the fit against a heavier-tailed alternative (a
reciprocal scale mixture) and reports where the Gaussian assumption is under
strain. The statistic does not depend on how the block is factorized.

## Install

```r
remotes::install_github("hymo00/LGMdiag")
```

INLA is needed to fit models; the package itself imports only Matrix.

## Use

```r
library(INLA)
library(LGMdiag)

fit <- inla(y ~ 1 + f(idx, model = "rw1", constr = TRUE),
            data = dat, family = "gaussian",
            control.compute = list(config = TRUE))

res <- strain_test(fit)
res                    # components and flagged clusters
summary(res)           # flagged blocks, cluster by cluster
as.data.frame(res)     # one row per block
sb_nodes(res)          # one row per latent node
```

`control.compute = list(config = TRUE)` is required.

For each block the output gives:

| column   | meaning |
|----------|---------|
| `BF`     | Bayes factor for the heavy-tailed alternative; blocks with BF ≥ 10 are flagged |
| `rho2`   | how much the data inform the block; below 0.1 the block is reported as weakly informed |
| `p_cert` | conservative p-value, valid for any likelihood |
| `p_spec` | exact p-value for Gaussian likelihoods, at the modal θ; computed for flagged blocks only |

Adjacent flagged blocks are grouped into clusters.

## Blocks

By default blocks are built automatically for each latent component: each
block is a node plus its most correlated neighbours under the prior (at the
modal θ), and consecutive blocks share at most half their nodes. Fixed effects
are not tested. You can pass your own blocks instead:

```r
strain_test(fit, blocks = list(1:4, 5:8, 9:12))
```

Choose them without looking at the data.

## Speed

The cost is linear in the number of θ integration points. For large models,
fit with

```r
control.inla = list(int.strategy = "ccd")   # or "eb"
```

An RW1 with n = 50,000 and `"eb"` runs in under half a minute.

## After a flag

For a component with prior precision τR, `sb_lift(fit, res)` returns the
matrices for refitting with an extra scale parameter on the flagged cluster
(INLA's `generic3` model). `scratch/08-after-a-flag.R` shows the full refit.

## Files

| file          | contents |
|---------------|----------|
| `diagnose.R`  | `strain_test()`, printing and summaries |
| `blocks.R`    | automatic blocks |
| `pivot.R`     | block pivot and its posterior moments |
| `inference.R` | Bayes factor, `p_cert`, `p_spec` |
| `parts.R`     | the internal fit object |
| `inla.R`      | reading an INLA fit |
| `lift.R`      | `sb_lift()` |
