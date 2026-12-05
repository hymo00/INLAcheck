## Test helpers: model builders and INDEPENDENT oracles. Oracles compute the
## same quantities as the package by a different route, so agreement is a
## real check (not code compared with itself).
library(Matrix)

rel <- function(a, b) abs(a - b) / max(1, abs(b))

## Skip a test unless INLA is installed and its binary works.
.inla_ok <- new.env(parent = emptyenv())
skip_if_no_inla <- function() {
  if (is.null(.inla_ok$val)) {
    .inla_ok$val <- tryCatch({
      requireNamespace("INLA", quietly = TRUE) &&
        is.finite(INLA::inla(y ~ 1,
                              data = data.frame(y = c(0.1, -0.2, 0.3)),
                              control.compute = list(config = TRUE))$mlik[1])
    }, error = function(e) FALSE)
  }
  if (!.inla_ok$val) testthat::skip("INLA not available or binary not working")
}

## The radial score S_m(q) -- moved from inference.R to test-only.
sb_score <- function(q, m) 0.25 * (q^2 - 2 * (m + 2) * q + m * (m + 2))

rw1 <- function(n, tau = 1) { D <- diff(Diagonal(n)); tau * crossprod(D) }
ar1 <- function(n, phi = 0.7, tau = 1) {
  Q <- Matrix(0, n, n); diag(Q) <- c(1, rep(1 + phi^2, n - 2), 1)
  for (i in 1:(n - 1)) Q[i, i + 1] <- Q[i + 1, i] <- -phi
  forceSymmetric(as(tau * Q, "CsparseMatrix"))
}

## Gaussian likelihood y = x + noise, fixed theta: exact posterior.
gauss_parts <- function(Q, y, tau_e, constr = NULL) {
  n <- nrow(Q); Qp <- Q + Diagonal(n, tau_e)
  mu <- as.numeric(solve(Qp, tau_e * y))
  if (!is.null(constr)) {
    S <- solve(as.matrix(Qp)); A <- constr
    mu <- as.numeric(mu - S %*% t(A) %*% solve(A %*% S %*% t(A), A %*% mu))
  }
  inla.check.parts.manual(list(Q), list(Qp), list(mu), 1, constr = constr, likelihood = "gaussian")
}

## A parts object only used for its prior (block validation).
prior_parts <- function(Q, constr = NULL) {
  n <- nrow(Q); mu <- numeric(n)
  inla.check.parts.manual(list(Q), list(Q + Diagonal(n, 1)), list(mu), 1, constr = constr)
}

## M from (b, A) by raw Gaussian moments of Q = ||X||^2 (loses digits for large m).
M_moments <- function(b, A) {
  m <- length(b); C <- diag(m) - A
  EQ <- sum(diag(C)) + sum(b^2)
  VQ <- 2 * sum(C * C) + 4 * as.numeric(crossprod(b, C %*% b))
  (VQ + EQ^2) / 4 - (m + 2) / 2 * EQ + m * (m + 2) / 4
}

## Laguerre coordinates of the posterior law of Q by the cumulant recursion
## (an independent route to eq:Mk); M = 2 * c[3].
M_laguerre <- function(b, A, n_max = 2L) {
  m <- length(b); E <- -(A + t(A)) / 2
  g <- numeric(n_max); Ej <- diag(m)
  for (nn in seq_len(n_max)) {
    En <- Ej %*% E
    g[nn] <- (-1)^nn * (sum(diag(En)) / (2 * nn) + 0.5 * as.numeric(crossprod(b, Ej %*% b)))
    Ej <- En
  }
  cc <- numeric(n_max + 1L); cc[1] <- 1
  for (nn in seq_len(n_max)) cc[nn + 1L] <- sum(seq_len(nn) * g[seq_len(nn)] * cc[nn:1]) / nn
  2 * cc[3]
}

## The package's M, called from (b, A).
M_bA <- function(b, A) {
  ev <- eigen((A + t(A)) / 2, symmetric = TRUE)
  sb_M_node(ev$values, as.numeric(crossprod(ev$vectors, b)))
}

## Upper quantile and expected-shortfall critical value of S_m(Q).
quantile_upper <- function(m, alpha)
  uniroot(function(t) sb_score_tail(t, m) - alpha, c(-(m + 2) / 2, 1e4), tol = 1e-12)$root
crit_upper <- function(m, alpha) { q <- quantile_upper(m, alpha); q + sb_stoploss(q, m) / alpha }

## Draws of Qx ~ N(0, Q) for a (possibly intrinsic) Q.
draw_Qx <- function(Q, R) {
  n <- nrow(Q)
  ch <- Cholesky(forceSymmetric(Q + Diagonal(n, 1e-9 * mean(diag(Q)))),
                 super = FALSE)
  L <- as(ch, "sparseMatrix"); P <- as(ch, "pMatrix")
  as.matrix(crossprod(P, L %*% matrix(rnorm(n * R), n, R)))
}

## F(V): block + every node coupled through D (oracle for deleted sb_Fset).
oracle_Fset <- function(D, V) {
  sort(unique(c(V, which(Matrix::colSums(abs(D[V, , drop = FALSE])) > 0))))
}

## Psi_V = (Q Sigma_c Q)_{VV} via Q-D+DSD identity (oracle for deleted sb_block_psi).
oracle_block_psi <- function(parts, V, k, Si) {
  Q <- parts$Qprior[[k]]; Dk <- parts$D[[k]]
  Fv <- oracle_Fset(Dk, V)
  Psi <- as.matrix(Q[V, V, drop = FALSE] - Dk[V, V, drop = FALSE]) +
    as.matrix(Dk[V, Fv, drop = FALSE]) %*%
    as.matrix(Si[Fv, Fv, drop = FALSE]) %*%
    as.matrix(Dk[Fv, V, drop = FALSE])
  if (!is.null(parts$constr)) {
    Sig <- as.matrix(Si)
    SAt <- Sig %*% t(parts$constr)
    ASAt_inv <- solve(parts$constr %*% SAt)
    Ups <- as.matrix(t(parts$constr)[V, , drop = FALSE]) -
      as.matrix(Dk[V, , drop = FALSE] %*% SAt)
    Psi <- Psi - Ups %*% ASAt_inv %*% t(Ups)
  }
  (Psi + t(Psi)) / 2
}

## Contiguous windows: test-only replacement for the deleted sb_blocks_windows.
test_windows <- function(idx, width, step = width) {
  starts <- seq(1L, length(idx) - width + 1L, by = step)
  blocks <- lapply(starts, function(s) as.integer(idx[s:(s + width - 1L)]))
  if (length(blocks) && max(unlist(blocks)) < max(idx)) {
    tail_idx <- idx[seq(max(unlist(blocks)) - min(idx) + 2L, length(idx))]
    blocks[[length(blocks)]] <- as.integer(sort(unique(c(blocks[[length(blocks)]], tail_idx))))
  }
  blocks
}

## Constrained RW1 fixture for the conditional pivot test.
setup_rw1c <- function() {
  set.seed(161026)
  n <- 8L; Q <- 2 * crossprod(diff(Diagonal(n))); Acon <- matrix(1, 1, n)
  E <- qr.Q(qr(t(Acon)), complete = TRUE)[, 2:n, drop = FALSE]
  te <- 4; y <- sin(seq_len(n) / 2) + rnorm(n) / 4
  P <- as.matrix(Q + Diagonal(n, te))
  Sp <- E %*% solve(crossprod(E, P %*% E)) %*% t(E)
  mu <- as.numeric(Sp %*% (te * y))
  list(n = n, Q = Q, Qd = as.matrix(Q), Acon = Acon, E = E, te = te, y = y, Sp = Sp, mu = mu,
       Sd = E %*% solve(crossprod(E, as.matrix(Q) %*% E)) %*% t(E),
       pr = inla.check.parts.manual(list(Q), list(Q + Diagonal(n, te)), list(mu), 1,
                         constr = Acon, likelihood = "gaussian"))
}

## Dense log marginal likelihood of y = x + e, x ~ N(0, Qm^{-1}), e ~ N(0, I/tau_e).
lml_dense <- function(Qm, y, tau_e) {
  S <- solve(Qm) + diag(length(y)) / tau_e
  as.numeric(-0.5 * determinant(S)$modulus - 0.5 * y %*% solve(S, y))
}

## ---- per-node functions moved from R/ (now test-only oracles) ---------------

sb_M_node <- function(a, d) {
  (sum(d^2) - sum(a))^2 / 4 + sum(a^2) / 2 - sum(a * d^2)
}

sb_rho2 <- function(a) {
  m <- length(a)
  (2 * sum(a^4) + sum(a^2)^2) / (m * (m + 2))
}

sb_logB <- function(s, a, d) {
  g <- 1 + a * (s - 1)
  if (any(g <= 0)) return(NA_real_)
  -0.5 * sum(log(g)) + 0.5 * (s - 1) * sum(d^2 / g)
}

sb_logbf_node <- function(a, d, gamma) {
  if (!all(a > -1 / (gamma - 1))) return(c(NA_real_, NA_real_, NA_real_))
  lm <- sb_logB(1 / gamma, a, d); lp <- sb_logB(gamma, a, d)
  c(lm, lp, logsumexp(c(log(gamma / (gamma + 1)) + lm, log(1 / (gamma + 1)) + lp)))
}

sb_block_core <- function(parts, V, k = 1L, pivot = "marginal",
                          SQ = NULL, Psi = NULL, need_W = TRUE, gk = NULL,
                          QVV = NULL) {
  Q <- parts$Qprior[[k]]
  if (is.null(QVV)) QVV <- Q[V, V, drop = FALSE]
  map <- sb_pivot_map(QVV, V, parts$constr, pivot)
  Tv <- map$T
  if (!is.null(gk)) {
    b <- as.numeric(Tv %*% gk[V])
  } else {
    QcV <- Q[, V, drop = FALSE]
    b <- as.numeric(Tv %*% as.numeric(Matrix::crossprod(QcV, parts$mu[[k]] - parts$mu0[[k]])))
  }
  if (!is.null(Psi) && !need_W) {
    C <- Tv %*% Psi %*% t(Tv); C <- (C + t(C)) / 2
    ev <- eigen(C, symmetric = TRUE)
    return(list(b = b, C = C, a = 1 - ev$values, U = ev$vectors,
                d = as.numeric(base::crossprod(ev$vectors, b)),
                W = NULL, F = NULL, T = Tv,
                m = map$d, size = length(V)))
  }
  if (!exists("QcV", inherits = FALSE)) QcV <- Q[, V, drop = FALSE]
  if (is.null(SQ)) SQ <- sb_sigma_times(parts, k, QcV)
  Psi_sq <- as.matrix(Matrix::crossprod(QcV, SQ))
  C <- Tv %*% ((Psi_sq + t(Psi_sq)) / 2) %*% t(Tv); C <- (C + t(C)) / 2
  ev <- eigen(C, symmetric = TRUE)
  list(b = b, C = C, a = 1 - ev$values, U = ev$vectors,
       d = as.numeric(base::crossprod(ev$vectors, b)),
       W = SQ %*% t(Tv), F = as.matrix(QcV %*% t(Tv)), T = Tv,
       m = map$d, size = length(V))
}
