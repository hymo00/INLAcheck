## bench-blocks.R -- verify the optimized helpers and selection loop.
## INLA is not available, so we test everything except sb_selinv.

library(Matrix)
devtools::load_all(".")

## ---- model builders --------------------------------------------------------

make_rw1 <- function(n, tau = 1) {
  D <- diff(Diagonal(n))
  tau * crossprod(D)
}

make_rw2 <- function(n, tau = 1) {
  D1 <- diff(Diagonal(n))
  D2 <- diff(D1)
  tau * crossprod(D2)
}

make_besag_disconnected <- function(ridge = 0.01) {
  n1 <- 20; n2 <- 4
  Q1 <- make_rw1(n1) + Diagonal(n1, ridge)
  Q2 <- make_rw1(n2) + Diagonal(n2, ridge)
  forceSymmetric(as(bdiag(Q1, Q2), "CsparseMatrix"))
}

make_irregular_mesh <- function(n) {
  set.seed(42)
  ii <- jj <- integer(0)
  for (i in seq_len(n)) {
    k <- min(6L, n - 1L)
    nbrs <- sample(setdiff(seq_len(n), i), k)
    ii <- c(ii, rep(i, k)); jj <- c(jj, nbrs)
  }
  Q <- sparseMatrix(i = c(ii, seq_len(n)), j = c(jj, seq_len(n)),
                    x = c(rep(-1, length(ii)), rep(0, n)), dims = c(n, n))
  Q <- (Q + t(Q)) / 2; diag(Q) <- 0
  diag(Q) <- -rowSums(Q) + 0.01
  forceSymmetric(as(Q, "CsparseMatrix"))
}

## ---- 1. .extract_QVV correctness -------------------------------------------
cat("== .extract_QVV correctness ==\n")
for (label in c("RW1", "RW2", "mesh")) {
  Qtest <- switch(label,
    RW1 = make_rw1(200) + Diagonal(200, 0.001),
    RW2 = make_rw2(200) + Diagonal(200, 0.001),
    mesh = make_irregular_mesh(200))
  Qcsc <- as(as(Qtest, "generalMatrix"), "CsparseMatrix")
  set.seed(1)
  for (trial in 1:50) {
    V <- sort(sample(nrow(Qtest), sample(3:8, 1)))
    ref <- as.matrix(Qtest[V, V, drop = FALSE]); ref <- (ref + t(ref)) / 2
    fast <- LGMdiag:::.extract_QVV(Qcsc, V)
    if (!isTRUE(all.equal(ref, fast, tolerance = 1e-14)))
      stop(sprintf(".extract_QVV mismatch for %s, V = {%s}",
                   label, paste(V, collapse = ",")))
  }
  cat(sprintf("  %s: 50 random submatrices match\n", label))
}

## ---- 2. .graph_components correctness --------------------------------------
cat("\n== .graph_components correctness ==\n")

## Two disconnected pieces: 20 + 4
Qdc <- make_besag_disconnected()
gc <- LGMdiag:::.graph_components(Qdc)
stopifnot(gc$n_comp == 2L)
stopifnot(all(gc$id[1:20] == gc$id[1]))
stopifnot(all(gc$id[21:24] == gc$id[21]))
stopifnot(gc$id[1] != gc$id[21])
cat("  disconnected (20+4): 2 components, correct membership\n")

## Connected graph
Qc <- make_rw1(50) + Diagonal(50, 0.001)
gc_c <- LGMdiag:::.graph_components(Qc)
stopifnot(gc_c$n_comp == 1L)
cat("  connected (50): 1 component\n")

## Three disconnected pieces: 10 + 3 + 7
Q3 <- bdiag(make_rw1(10) + Diagonal(10, 0.01),
             make_rw1(3) + Diagonal(3, 0.01),
             make_rw1(7) + Diagonal(7, 0.01))
Q3 <- forceSymmetric(as(Q3, "CsparseMatrix"))
gc3 <- LGMdiag:::.graph_components(Q3)
stopifnot(gc3$n_comp == 3L)
stopifnot(setequal(gc3$sizes, c(10, 3, 7)))
cat("  disconnected (10+3+7): 3 components, correct sizes\n")

## ---- 3. .extract_QVV speed vs Q[V,V] ---------------------------------------
cat("\n== .extract_QVV speed (n=50000, m=4, 1000 extractions) ==\n")
n_big <- 50000L
Q_big <- make_rw1(n_big) + Diagonal(n_big, 0.001)
Q_csc <- as(as(Q_big, "generalMatrix"), "CsparseMatrix")
set.seed(1)
Vs <- lapply(1:1000, function(i) sort(sample(n_big, 4)))

t0 <- proc.time()
for (V in Vs) as.matrix(Q_big[V, V, drop = FALSE])
t_old <- (proc.time() - t0)["elapsed"]

t0 <- proc.time()
for (V in Vs) LGMdiag:::.extract_QVV(Q_csc, V)
t_new <- (proc.time() - t0)["elapsed"]

cat(sprintf("  Q[V,V]:       %.3f s\n", t_old))
cat(sprintf("  .extract_QVV: %.3f s\n", t_new))
cat(sprintf("  speedup:      %.1fx\n", t_old / t_new))

## ---- 4. Selection loop: old vs new on synthetic neighbour lists ------------
cat("\n== Selection loop: old vs new produce identical results ==\n")

old_step4 <- function(Q_comp, nbr_lists, m_target, d_target, constr_dense, n_comp) {
  assigned <- logical(n_comp)
  raw <- vector("list", n_comp)
  raw_info <- vector("list", n_comp)
  n_raw <- 0L
  for (i in seq_len(n_comp)) {
    if (assigned[i]) next
    nbrs <- nbr_lists[[i]]
    if (is.null(nbrs)) next
    avail <- nbrs[!assigned[nbrs]]
    if (length(avail) < m_target - 1L) next
    V <- sort(c(i, avail[seq_len(m_target - 1L)]))
    m <- length(V)
    QVV <- as.matrix(Q_comp[V, V, drop = FALSE])
    QVV <- (QVV + t(QVV)) / 2
    rc <- 0L
    if (!is.null(constr_dense)) {
      CV <- constr_dense[, V, drop = FALSE]
      if (any(CV != 0)) {
        qrD <- qr(t(CV), tol = 1e-10)
        rc <- qrD$rank
        d <- m - rc
        if (d < d_target) next
        B <- qr.Q(qrD, complete = TRUE)[, seq.int(rc + 1L, m), drop = FALSE]
        J <- crossprod(B, QVV %*% B); J <- (J + t(J)) / 2
        ev <- eigen(J, symmetric = TRUE)$values
        if (min(ev) <= 1e-10 * max(ev)) next
        n_raw <- n_raw + 1L
        raw[[n_raw]] <- V
        raw_info[[n_raw]] <- list(m = m, rank_C = rc, d = d)
        fresh <- V[!assigned[V]]
        n_mark <- ceiling(m / 2)
        assigned[fresh[seq_len(min(n_mark, length(fresh)))]] <- TRUE
        next
      }
    }
    d <- m
    if (d < d_target) next
    ev <- eigen(QVV, symmetric = TRUE)$values
    if (min(ev) <= 1e-10 * max(ev)) next
    n_raw <- n_raw + 1L
    raw[[n_raw]] <- V
    raw_info[[n_raw]] <- list(m = m, rank_C = 0L, d = d)
    fresh <- V[!assigned[V]]
    n_mark <- ceiling(m / 2)
    assigned[fresh[seq_len(min(n_mark, length(fresh)))]] <- TRUE
  }
  list(raw = raw[seq_len(n_raw)], info = raw_info[seq_len(n_raw)])
}

new_step4 <- function(Q_comp, nbr_lists, m_target, d_target, constr_dense,
                      n_comp) {
  gc <- LGMdiag:::.graph_components(Q_comp)
  small_pieces <- which(gc$sizes <= m_target)
  if (!length(small_pieces)) {
    need_eigen <- FALSE
    in_small <- NULL
  } else {
    need_eigen <- TRUE
    in_small <- gc$id %in% small_pieces
  }
  n_constr_rows <- if (!is.null(constr_dense)) nrow(constr_dense) else 0L
  constr_vec <- if (n_constr_rows == 1L) as.numeric(constr_dense) else NULL
  constr_tol <- if (n_constr_rows == 1L) 1e-10 * max(abs(constr_vec)) else 0
  Q_csc <- as(as(Q_comp, "generalMatrix"), "CsparseMatrix")

  assigned <- logical(n_comp)
  raw <- vector("list", n_comp)
  raw_info <- vector("list", n_comp)
  n_raw <- 0L
  for (i in seq_len(n_comp)) {
    if (assigned[i]) next
    nbrs <- nbr_lists[[i]]
    if (is.null(nbrs)) next
    avail <- nbrs[!assigned[nbrs]]
    if (length(avail) < m_target - 1L) next
    V <- sort(c(i, avail[seq_len(m_target - 1L)]))
    m <- length(V)
    rc <- 0L
    if (n_constr_rows > 0L) {
      if (n_constr_rows == 1L) {
        rc <- as.integer(any(abs(constr_vec[V]) > constr_tol))
      } else {
        CV <- constr_dense[, V, drop = FALSE]
        if (any(CV != 0)) {
          qrD <- qr(t(CV), tol = 1e-10)
          rc <- qrD$rank
        }
      }
      if (rc > 0L) {
        d <- m - rc
        if (d < d_target) next
        if (need_eigen && any(in_small[V])) {
          QVV <- LGMdiag:::.extract_QVV(Q_csc, V)
          if (n_constr_rows == 1L) {
            cv <- constr_vec[V]
            B <- qr.Q(qr(cv, tol = 1e-10), complete = TRUE)[, 2:m, drop = FALSE]
          } else {
            B <- qr.Q(qrD, complete = TRUE)[, seq.int(rc + 1L, m), drop = FALSE]
          }
          J <- crossprod(B, QVV %*% B); J <- (J + t(J)) / 2
          ev <- eigen(J, symmetric = TRUE)$values
          if (min(ev) <= 1e-10 * max(ev)) next
        }
        n_raw <- n_raw + 1L
        raw[[n_raw]] <- V
        raw_info[[n_raw]] <- list(m = m, rank_C = rc, d = d)
        fresh <- V[!assigned[V]]
        n_mark <- ceiling(m / 2)
        assigned[fresh[seq_len(min(n_mark, length(fresh)))]] <- TRUE
        next
      }
    }
    d <- m
    if (d < d_target) next
    if (need_eigen && any(in_small[V])) {
      QVV <- LGMdiag:::.extract_QVV(Q_csc, V)
      ev <- eigen(QVV, symmetric = TRUE)$values
      if (min(ev) <= 1e-10 * max(ev)) next
    }
    n_raw <- n_raw + 1L
    raw[[n_raw]] <- V
    raw_info[[n_raw]] <- list(m = m, rank_C = 0L, d = d)
    fresh <- V[!assigned[V]]
    n_mark <- ceiling(m / 2)
    assigned[fresh[seq_len(min(n_mark, length(fresh)))]] <- TRUE
  }
  list(raw = raw[seq_len(n_raw)], info = raw_info[seq_len(n_raw)])
}

make_nbr_lists <- function(Q) {
  n <- nrow(Q)
  adj <- LGMdiag:::sb_adjacency(Q)
  lapply(seq_len(n), function(i) {
    nbrs <- adj[[i]]
    nbrs[nbrs != i]
  })
}

## --- 4a. RW1 n=5000, nonsingular, no constraints ---
cat("  RW1 n=5000, no constraints:\n")
n <- 5000L; Q <- make_rw1(n) + Diagonal(n, 0.001)
nbl <- make_nbr_lists(Q)
old <- old_step4(Q, nbl, 3L, 3L, NULL, n)
new <- new_step4(Q, nbl, 3L, 3L, NULL, n)
stopifnot(identical(old$raw, new$raw))
stopifnot(identical(old$info, new$info))
cat("    identical: TRUE\n")

## --- 4b. RW2 n=2000, nonsingular, no constraints ---
cat("  RW2 n=2000, no constraints:\n")
n2 <- 2000L; Q2 <- make_rw2(n2) + Diagonal(n2, 0.001)
nbl2 <- make_nbr_lists(Q2)
old2 <- old_step4(Q2, nbl2, 3L, 3L, NULL, n2)
new2 <- new_step4(Q2, nbl2, 3L, 3L, NULL, n2)
stopifnot(identical(old2$raw, new2$raw))
stopifnot(identical(old2$info, new2$info))
cat("    identical: TRUE\n")

## --- 4c. Besag disconnected (20+4), intrinsic, with sum-to-zero constraint ---
cat("  Besag disconnected intrinsic, 1 constraint:\n")
Qb_intr <- make_besag_disconnected(ridge = 0)
n_b <- nrow(Qb_intr)
Acon <- matrix(0, 1, n_b); Acon[1, 1:20] <- 1
Qb_reg <- Qb_intr + Diagonal(n_b, 1e-8 * mean(diag(Qb_intr)))
nbl_b <- make_nbr_lists(Qb_reg)
old_b <- old_step4(Qb_reg, nbl_b, 4L, 3L, as.matrix(Acon), n_b)
new_b <- new_step4(Qb_reg, nbl_b, 4L, 3L, as.matrix(Acon), n_b)
stopifnot(identical(old_b$raw, new_b$raw))
stopifnot(identical(old_b$info, new_b$info))
cat("    identical: TRUE\n")

## --- 4d. Irregular mesh n=500, nonsingular ---
cat("  Irregular mesh n=500:\n")
Qm <- make_irregular_mesh(500)
nbl_m <- make_nbr_lists(Qm)
old_m <- old_step4(Qm, nbl_m, 3L, 3L, NULL, 500L)
new_m <- new_step4(Qm, nbl_m, 3L, 3L, NULL, 500L)
stopifnot(identical(old_m$raw, new_m$raw))
stopifnot(identical(old_m$info, new_m$info))
cat("    identical: TRUE\n")

## --- 4e. Jittered Besag with 3-node island (simulates INLA's tau*R + c*I) ---
## INLA jitters intrinsic priors so Cholesky succeeds.  The optimized code must
## still run the eigen check on blocks covering entire small connected pieces.
cat("  Jittered Besag, 3-node island:\n")
n_main <- 30; n_isle <- 3
Q_main <- make_rw1(n_main); Q_isle <- make_rw1(n_isle)

## (a) Tiny jitter (1e-12): min/max eigenvalue ~3e-13 < 1e-10 -> rejected
jitter_tiny <- 1e-12
Qj1 <- bdiag(Q_main + Diagonal(n_main, jitter_tiny),
              Q_isle + Diagonal(n_isle, jitter_tiny))
Qj1 <- forceSymmetric(as(Qj1, "CsparseMatrix"))
n_j <- n_main + n_isle
nbl_j1 <- make_nbr_lists(Qj1)
old_j1 <- old_step4(Qj1, nbl_j1, 3L, 3L, NULL, n_j)
new_j1 <- new_step4(Qj1, nbl_j1, 3L, 3L, NULL, n_j)
stopifnot(identical(old_j1$raw, new_j1$raw))
isle_idx <- (n_main + 1):n_j
isle_own_1 <- any(vapply(new_j1$raw, function(V) setequal(V, isle_idx), TRUE))
cat(sprintf("    jitter=1e-12: identical=TRUE, island rejected: %s\n",
            if (!isle_own_1) "YES" else "NO"))
stopifnot(!isle_own_1)

## (b) Moderate jitter (1e-8): min/max ~3e-9 > 1e-10 -> accepted (old too)
jitter_mod <- 1e-8
Qj2 <- bdiag(Q_main + Diagonal(n_main, jitter_mod),
              Q_isle + Diagonal(n_isle, jitter_mod))
Qj2 <- forceSymmetric(as(Qj2, "CsparseMatrix"))
nbl_j2 <- make_nbr_lists(Qj2)
old_j2 <- old_step4(Qj2, nbl_j2, 3L, 3L, NULL, n_j)
new_j2 <- new_step4(Qj2, nbl_j2, 3L, 3L, NULL, n_j)
stopifnot(identical(old_j2$raw, new_j2$raw))
cat("    jitter=1e-8: identical=TRUE (both accept; jitter large enough)\n")

## ---- 5. Benchmark Step 4: old vs new at n = 50000 --------------------------
cat("\n== Benchmark: Step 4 at n=50000 ==\n")
n_big <- 50000L
Q_big <- make_rw1(n_big) + Diagonal(n_big, 0.001)
cat("  building neighbour lists...")
t0 <- proc.time()
nbl_big <- make_nbr_lists(Q_big)
cat(sprintf(" %.1f s\n", (proc.time() - t0)["elapsed"]))

cat("  old step4...")
t0 <- proc.time()
res_old <- old_step4(Q_big, nbl_big, 3L, 3L, NULL, n_big)
t_old <- (proc.time() - t0)["elapsed"]
cat(sprintf(" %.2f s (%d blocks)\n", t_old, length(res_old$raw)))

cat("  new step4...")
t0 <- proc.time()
res_new <- new_step4(Q_big, nbl_big, 3L, 3L, NULL, n_big)
t_new <- (proc.time() - t0)["elapsed"]
cat(sprintf(" %.2f s (%d blocks)\n", t_new, length(res_new$raw)))

stopifnot(identical(res_old$raw, res_new$raw))
cat(sprintf("  identical: TRUE, speedup: %.1fx\n", t_old / t_new))

## ---- 6. Benchmark .extract_QVV at scale ------------------------------------
cat("\n== .extract_QVV at n=50000 (5000 extractions, m=4) ==\n")
Q_csc <- as(as(Q_big, "generalMatrix"), "CsparseMatrix")
set.seed(1)
Vs <- lapply(1:5000, function(i) sort(sample(n_big, 4)))

t0 <- proc.time()
for (V in Vs) as.matrix(Q_big[V, V, drop = FALSE])
t_s4 <- (proc.time() - t0)["elapsed"]

t0 <- proc.time()
for (V in Vs) LGMdiag:::.extract_QVV(Q_csc, V)
t_csc <- (proc.time() - t0)["elapsed"]

cat(sprintf("  Q[V,V] (S4):  %.3f s\n", t_s4))
cat(sprintf("  .extract_QVV: %.3f s\n", t_csc))
cat(sprintf("  speedup:      %.1fx\n", t_s4 / t_csc))

cat("\nAll checks passed.\n")
