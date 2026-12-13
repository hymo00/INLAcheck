// Per-block small dense algebra for inla.check, all blocks at one theta node.
// Mirrors R/.pivot_and_eigen exactly (same symmetrisation, same singularity rule,
// eigenvalues returned in decreasing order like base::eigen).
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <algorithm>
using namespace Rcpp;

static arma::mat gather(const NumericVector& x, const IntegerVector& pos,
                        int nr, int nc, bool zero_ok) {
  arma::mat M(nr, nc);
  double* m = M.memptr();
  for (int k = 0; k < nr * nc; ++k) {
    int p = pos[k];
    if (p > 0) m[k] = x[p - 1];
    else if (zero_ok) m[k] = 0.0;
    else stop("selected-inverse missing entries required by block layout");
  }
  return M;
}

// Returns list(a = list of vectors, d = list of vectors).
// Psi is either gathered (QNV' SiNN QNV) or supplied directly (Psi_list non-NULL).
// [[Rcpp::export]]
List sb_block_kernel(NumericVector Qx, IntegerVector which,
                     List qvv_pos, IntegerVector nV,
                     List B_list, NumericVector gk, List blocks,
                     Nullable<NumericVector> Six_ = R_NilValue,
                     Nullable<List> qnv_pos_ = R_NilValue,
                     Nullable<List> snn_pos_ = R_NilValue,
                     Nullable<IntegerVector> nN_ = R_NilValue,
                     Nullable<List> Psi_list_ = R_NilValue) {
  const int N = which.size();
  List a_out(N), d_out(N);
  const bool have_psi = Psi_list_.isNotNull();
  NumericVector Six; List qnv_pos, snn_pos, Psi_list; IntegerVector nN;
  if (have_psi) Psi_list = List(Psi_list_);
  else { Six = NumericVector(Six_); qnv_pos = List(qnv_pos_); snn_pos = List(snn_pos_);
         nN = IntegerVector(nN_); }
  for (int jj = 0; jj < N; ++jj) {
    const int i = which[jj] - 1;            // block index (0-based) into layout lists
    const int m = nV[i];
    arma::mat QVV = gather(Qx, qvv_pos[i], m, m, true);
    QVV = 0.5 * (QVV + QVV.t());
    arma::mat B = as<arma::mat>(B_list[i]);
    arma::mat J = B.t() * QVV * B; J = 0.5 * (J + J.t());
    arma::vec lam; arma::mat U;
    arma::eig_sym(lam, U, J);
    if (lam.min() <= 1e-12 * lam.max())
      stop("restricted prior precision is singular: the block is not admissible. "
           "For an intrinsic model use pivot = 'conditional'.");
    arma::mat Tv = U * arma::diagmat(1.0 / arma::sqrt(lam)) * U.t() * B.t();
    IntegerVector V = blocks[i];
    arma::vec gV(m);
    for (int r = 0; r < m; ++r) gV[r] = gk[V[r] - 1];
    arma::vec b = Tv * gV;
    arma::mat Psi;
    if (have_psi) Psi = as<arma::mat>(Psi_list[jj]);
    else {
      const int f = nN[i];
      arma::mat QNV = gather(Qx, qnv_pos[i], f, m, true);
      arma::mat SNN = gather(Six, snn_pos[i], f, f, false);
      Psi = QNV.t() * SNN * QNV;
    }
    Psi = 0.5 * (Psi + Psi.t());
    arma::mat C = Tv * Psi * Tv.t(); C = 0.5 * (C + C.t());
    arma::vec ev; arma::mat W;
    arma::eig_sym(ev, W, C);
    ev = arma::flipud(ev); W = arma::fliplr(W);     // decreasing, like base::eigen
    arma::vec a = 1.0 - ev;
    arma::vec d = W.t() * b;
    a_out[jj] = NumericVector(a.begin(), a.end());
    d_out[jj] = NumericVector(d.begin(), d.end());
  }
  return List::create(_["a"] = a_out, _["d"] = d_out);
}

// Constraint null-space basis per block: orthonormal complement of constr[, V]'.
// Same as qr.Q(qr(t(constr[,V]), tol=1e-10), complete=TRUE)[, (rank+1):m] up to rotation,
// which leaves every output unchanged (radial statistic).
// [[Rcpp::export]]
List sb_block_basis(NumericMatrix constr, List blocks) {
  const int N = blocks.size(); const int r = constr.nrow();
  arma::mat G(constr.begin(), r, constr.ncol(), false);
  List B_out(N); IntegerVector dims(N);
  for (int i = 0; i < N; ++i) {
    IntegerVector V = blocks[i]; const int m = V.size();
    arma::mat GV(m, r);
    for (int a = 0; a < m; ++a) for (int c = 0; c < r; ++c) GV(a, c) = G(c, V[a] - 1);
    arma::mat Uq, Vq; arma::vec s;
    arma::svd(Uq, s, Vq, GV);                       // full U: m x m
    double smax = s.n_elem ? s.max() : 0.0;
    int rank = 0;
    for (arma::uword k = 0; k < s.n_elem; ++k) if (s[k] > 1e-10 * std::max(1.0, smax)) ++rank;
    B_out[i] = Uq.cols(rank, m - 1);
    dims[i] = m - rank;
  }
  return List::create(_["B"] = B_out, _["dims"] = dims);
}

// Same kernel, but entries are read directly from CSC storage (binary search
// in each column), so no R-side position precomputation is needed.
static inline double csc_get(const int* p, const int* ii, const double* x,
                             int r, int c, bool& found) {   // 0-based r, c
  const int* b = ii + p[c]; const int* e = ii + p[c + 1];
  const int* it = std::lower_bound(b, e, r);
  if (it != e && *it == r) { found = true; return x[it - ii]; }
  found = false; return 0.0;
}

// [[Rcpp::export]]
List sb_block_kernel_csc(IntegerVector Qp, IntegerVector Qi, NumericVector Qx,
                         IntegerVector Sp, IntegerVector Si, NumericVector Sx,
                         IntegerVector which, List blocks, List Nsets,
                         List B_list, NumericVector gk,
                         Nullable<IntegerVector> route_ = R_NilValue,
                         Nullable<IntegerVector> Dp_ = R_NilValue,
                         Nullable<IntegerVector> Di_ = R_NilValue,
                         Nullable<NumericVector> Dx_ = R_NilValue) {
  // route[i]: 1 = prior route  Psi = Q_NV' S_NN Q_NV          (Nsets[i] = N(V))
  //           2 = curvature    Psi = Q_VV - D_VV + D_VF S_FF D_FV (Nsets[i] = V+)
  //           0 = unobserved   Psi = Q_VV                     (D_{V.} = 0)
  // Routes 0/2 are exact for (Q S^c Q)_VV only up to terms killed by the
  // conditional pivot (or absent without constraints); the caller ensures that.
  IntegerVector route; IntegerVector Dp, Di; NumericVector Dx;
  const bool adapt = route_.isNotNull();
  if (adapt) { route = IntegerVector(route_); Dp = IntegerVector(Dp_); Di = IntegerVector(Di_);
               Dx = NumericVector(Dx_); }
  const int N = which.size();
  List a_out(N), d_out(N);
  const int *qp = Qp.begin(), *qi = Qi.begin(), *sp = Sp.begin(), *si = Si.begin();
  const double *qx = Qx.begin(), *sx = Sx.begin();
  bool f;
  for (int jj = 0; jj < N; ++jj) {
    const int i = which[jj] - 1;
    IntegerVector V = blocks[i]; IntegerVector Ns = Nsets[i];
    const int m = V.size(), nn = Ns.size();
    const int rt = adapt ? route[i] : 1;
    arma::mat QVV(m, m), SNN(nn, nn), Psi;
    for (int c = 0; c < m; ++c)
      for (int r = 0; r < m; ++r) QVV(r, c) = csc_get(qp, qi, qx, V[r] - 1, V[c] - 1, f);
    for (int c = 0; c < nn; ++c) for (int r = 0; r < nn; ++r) {
      SNN(r, c) = csc_get(sp, si, sx, Ns[r] - 1, Ns[c] - 1, f);
      if (!f) stop("selected-inverse missing entries required by block layout");
    }
    if (rt == 1) {
      arma::mat QNV(nn, m);
      for (int c = 0; c < m; ++c)
        for (int r = 0; r < nn; ++r) QNV(r, c) = csc_get(qp, qi, qx, Ns[r] - 1, V[c] - 1, f);
      Psi = QNV.t() * SNN * QNV;
    } else {
      const int *dp = Dp.begin(), *di = Di.begin(); const double* dx = Dx.begin();
      arma::mat DVV(m, m);
      for (int c = 0; c < m; ++c)
        for (int r = 0; r < m; ++r) DVV(r, c) = csc_get(dp, di, dx, V[r] - 1, V[c] - 1, f);
      Psi = QVV - DVV;
      if (rt == 2) {
        arma::mat DFV(nn, m);
        for (int c = 0; c < m; ++c)
          for (int r = 0; r < nn; ++r) DFV(r, c) = csc_get(dp, di, dx, Ns[r] - 1, V[c] - 1, f);
        Psi += DFV.t() * SNN * DFV;
      }
    }
    QVV = 0.5 * (QVV + QVV.t());
    arma::mat B = as<arma::mat>(B_list[i]);
    arma::mat J = B.t() * QVV * B; J = 0.5 * (J + J.t());
    arma::vec lam; arma::mat U; arma::eig_sym(lam, U, J);
    if (lam.min() <= 1e-12 * lam.max())
      stop("restricted prior precision is singular: the block is not admissible. "
           "For an intrinsic model use pivot = 'conditional'.");
    arma::mat Tv = U * arma::diagmat(1.0 / arma::sqrt(lam)) * U.t() * B.t();
    arma::vec gV(m); for (int r = 0; r < m; ++r) gV[r] = gk[V[r] - 1];
    arma::vec b = Tv * gV;
    Psi = 0.5 * (Psi + Psi.t());
    arma::mat C = Tv * Psi * Tv.t(); C = 0.5 * (C + C.t());
    arma::vec ev; arma::mat W; arma::eig_sym(ev, W, C);
    ev = arma::flipud(ev); W = arma::fliplr(W);
    arma::vec a = 1.0 - ev, d = W.t() * b;
    a_out[jj] = NumericVector(a.begin(), a.end());
    d_out[jj] = NumericVector(d.begin(), d.end());
  }
  return List::create(_["a"] = a_out, _["d"] = d_out);
}
