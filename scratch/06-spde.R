## 06-spde.R -- SPDE with marginal sd 1, clustered observations.
## Power needs several observations per mesh vertex: compare coarse vs fine mesh.
library(INLA); library(LGMdiag)
set.seed(99)
inla.setOption(fmesher.evolution.warn = FALSE)

## ---- 1. Observations: dense corner [0,0.3]^2, sparse elsewhere ----
loc <- rbind(cbind(runif(600, 0, 0.3), runif(600, 0, 0.3)),
             cbind(runif(150, 0, 1),   runif(150, 0, 1)))

## ---- 2. Two meshes: coarse (many obs per vertex) vs fine (few) ----
mesh_c <- inla.mesh.2d(loc.domain = cbind(c(0,1,1,0), c(0,0,1,1)),
                       max.edge = c(0.06, 0.2), cutoff = 0.025)
mesh_f <- inla.mesh.2d(loc.domain = cbind(c(0,1,1,0), c(0,0,1,1)),
                       max.edge = c(0.03, 0.15), cutoff = 0.015)
cat(sprintf("Coarse: %d verts, Fine: %d verts\n", mesh_c$n, mesh_f$n))

## ---- 3. Simulate field with marginal sd = 1, range ~ 0.3 ----
## For Matern alpha=2: marginal var = 1/(4 pi kappa^2 tau^2)
kappa0 <- sqrt(8) / 0.3
tau0   <- 1 / sqrt(4 * pi * kappa0^2)
theta_true <- c(log(tau0), log(kappa0))

fit_one <- function(mesh, label) {
  spde <- inla.spde2.matern(mesh, alpha = 2)
  A <- inla.spde.make.A(mesh, loc)
  set.seed(100)
  Q <- inla.spde2.precision(spde, theta = theta_true)
  x <- as.numeric(inla.qsample(1, Q))
  ## plant t(3) heavy tails in the dense corner
  dv <- which(mesh$loc[,1] < 0.15 & mesh$loc[,2] < 0.15)
  set.seed(103); x[dv] <- rt(length(dv), df = 3)
  set.seed(104)
  y <- as.numeric(A %*% x) + rnorm(nrow(loc), sd = 0.3)
  stk <- inla.stack(data = list(y = y), A = list(A, 1),
                    effects = list(s = 1:mesh$n, intercept = rep(1, nrow(loc))))
  fit <- inla(y ~ 0 + intercept + f(s, model = spde),
              data = inla.stack.data(stk),
              control.predictor = list(A = inla.stack.A(stk)),
              control.compute = list(config = TRUE),
              control.inla = list(int.strategy = "eb"))
  res <- strain_test(fit)
  df <- as.data.frame(res)
  ## classify blocks by centroid location
  parts <- sb_from_inla(fit)
  ct <- parts$contents
  cj <- which(!ct$tag %in% c("Predictor","APredictor") & ct$length > 1)[1]
  cs <- ct$start[cj]
  region <- sapply(res$blocks, function(V) {
    li <- V - cs + 1L
    cx <- mean(mesh$loc[li, 1]); cy <- mean(mesh$loc[li, 2])
    if (cx < 0.3 && cy < 0.3) "dense" else "other"
  })
  cat(sprintf("\n%s (%d verts, %d dense-corner verts):\n", label, mesh$n, length(dv)))
  cat(sprintf("  Flagged: %d\n", sum(df$BF >= 10)))
  for (r in c("dense", "other")) {
    sel <- region == r
    cat(sprintf("  %6s (%3d blocks): rho2 median=%.4f q90=%.4f\n",
                r, sum(sel), median(df$rho2[sel]), quantile(df$rho2[sel], 0.9)))
  }
}

## ---- 4. Coarse mesh: obs/vertex ratio is high in the dense corner ----
fit_one(mesh_c, "Coarse")

## ---- 5. Fine mesh: prior precision scales as 1/h^2, overwhelms data ----
fit_one(mesh_f, "Fine")

## ---- Try ----
## Remove the planted heavy tails (set dv <- integer(0)): all BF near 1
## Double the observations in the dense corner (1200 instead of 600)
## Change noise_sd from 0.3 to 0.1: higher observation precision, higher rho2
## Try d_target = 5: larger blocks may help on fine mesh
