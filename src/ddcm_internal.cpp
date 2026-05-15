// ddcm_internal.cpp — shared C++ primitive implementations.
//
// Compiled as a separate translation unit so definitions are available to
// bellman.cpp, bellman_accel.cpp, emax.cpp, mpec.cpp, and hmm_filter.cpp.
//
// All function declarations are in ddcm_internal.h.
// [[Rcpp::depends(RcppArmadillo)]]
#include "ddcm_internal.h"
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace arma;
using namespace Rcpp;


// ── dgCMatrix_to_sp_mat ───────────────────────────────────────────────────────
//
// Convert a dgCMatrix (CSC) to arma::sp_mat using std::memcpy bulk transfer.

arma::sp_mat dgCMatrix_to_sp_mat(SEXP x_) {
  S4            m(x_);
  IntegerVector Dim = m.slot("Dim");
  IntegerVector ri  = m.slot("i");
  IntegerVector cp  = m.slot("p");
  NumericVector xv  = m.slot("x");

  const uword nr  = (uword) Dim[0];
  const uword nc  = (uword) Dim[1];
  const uword nnz = (uword) xv.size();

  if (nnz == 0L) return sp_mat(nr, nc);

  uvec row_indices(nnz);
  uvec col_ptrs(nc + 1);
  vec  values(nnz);

  // IntegerVector stores int (32-bit); uword is typically 64-bit, so we
  // cannot memcpy directly.  Use a typed loop but with no branch inside.
  const int* ri_ptr = ri.begin();
  const int* cp_ptr = cp.begin();
  for (uword k = 0; k < nnz;  ++k) row_indices[k] = (uword) ri_ptr[k];
  for (uword c = 0; c <= nc;  ++c) col_ptrs[c]    = (uword) cp_ptr[c];
  std::memcpy(values.memptr(), xv.begin(), nnz * sizeof(double));

  return sp_mat(row_indices, col_ptrs, values, nr, nc);
}

std::vector<arma::sp_mat> transition_list_to_sp_mats(Rcpp::List P_list,
                                                     int K) {
  std::vector<sp_mat> P(K);
  for (int k = 0; k < K; ++k) P[k] = dgCMatrix_to_sp_mat(P_list[k]);
  return P;
}

const std::vector<arma::sp_mat>& transition_cache_from_xptr(SEXP cache) {
  Rcpp::XPtr<SpMatCache> xptr(cache);
  return xptr->P;
}


// ── dgCMatrix_to_dense ────────────────────────────────────────────────────────
//
// Convert a dgCMatrix (CSC) to arma::mat (dense) via column-pointer scatter.
// Used once per estimation to convert sparse transition matrices to dense
// for fast BLAS matrix-vector multiplies (e.g. HMM inner loop).

arma::mat dgCMatrix_to_dense(SEXP x_) {
  S4 m(x_);
  IntegerVector Dim = m.slot("Dim");
  const int nr = Dim[0], nc = Dim[1];
  mat out(nr, nc, fill::zeros);
  IntegerVector ri = m.slot("i");
  IntegerVector cp = m.slot("p");
  NumericVector xv = m.slot("x");
  for (int j = 0; j < nc; ++j)
    for (int idx = cp[j]; idx < cp[j + 1]; ++idx)
      out(ri[idx], j) = xv[idx];
  return out;
}


// ── emax_ev1_inplace ─────────────────────────────────────────────────────────
//
// Row-wise log-sum-exp + EULER_MASCHERONI.  v: S×K → out: length-S.
// Uses a scalar inner loop (no temporaries) for cache efficiency.

void emax_ev1_inplace(const arma::mat& v, arma::vec& out) {
  const uword S = v.n_rows;
  const uword K = v.n_cols;
  out.set_size(S);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (uword s = 0; s < S; ++s) {
    double rm = v(s, 0);
    for (uword k = 1; k < K; ++k)
      if (v(s, k) > rm) rm = v(s, k);
    double acc = 0.0;
    for (uword k = 0; k < K; ++k) acc += std::exp(v(s, k) - rm);
    out[s] = std::log(acc) + rm + EULER_MASCHERONI;
  }
}


// ── softmax_rows_inplace ──────────────────────────────────────────────────────
//
// Row-wise numerically-stable softmax.  v: S×K → out: S×K.
// Pre-allocates out; uses max-shift trick to avoid overflow.

void softmax_rows_inplace(const arma::mat& v, arma::mat& out) {
  const uword S = v.n_rows;
  const uword K = v.n_cols;
  out.set_size(S, K);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (uword s = 0; s < S; ++s) {
    double rm = v(s, 0);
    for (uword k = 1; k < K; ++k)
      if (v(s, k) > rm) rm = v(s, k);
    double denom = 0.0;
    for (uword k = 0; k < K; ++k) {
      out(s, k) = std::exp(v(s, k) - rm);
      denom += out(s, k);
    }
    const double inv_denom = 1.0 / denom;
    for (uword k = 0; k < K; ++k) out(s, k) *= inv_denom;
  }
}


// ── compute_ev_cols ───────────────────────────────────────────────────────────

void compute_ev_cols(const std::vector<arma::sp_mat>& P,
                     const arma::vec& V,
                     arma::mat& EV) {
  const int K = static_cast<int>(P.size());
  for (int k = 0; k < K; ++k) EV.col(k) = P[k] * V;
}


// ── combine_util_ev ───────────────────────────────────────────────────────────

void combine_util_ev(const arma::mat& U,
                     const arma::mat& EV,
                     double beta,
                     arma::mat& v_mat) {
  v_mat = U + beta * EV;
}


// ── policy_utility ────────────────────────────────────────────────────────────
//
// Logit-entropy weighted per-state utility:
//   u_pi(s) = γ + sum_a ccp(s,a) * [U(s,a) – log ccp(s,a)]

void policy_utility(const arma::mat& U,
                    const arma::mat& ccp,
                    arma::vec& u_pi) {
  const uword S = U.n_rows;
  const uword K = U.n_cols;
  u_pi.set_size(S);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (uword s = 0; s < S; ++s) {
    double acc = EULER_MASCHERONI;
    for (uword k = 0; k < K; ++k) {
      const double p = std::max(ccp(s, k), 1e-300);
      acc += ccp(s, k) * (U(s, k) - std::log(p));
    }
    u_pi[s] = acc;
  }
}


// ── policy_eval_step ─────────────────────────────────────────────────────────
//
// One policy-evaluation step:
//   V_new(s) = u_pi(s) + beta * sum_a ccp(s,a) * EV(s,a)

void policy_eval_step(const std::vector<arma::sp_mat>& P,
                      const arma::mat& ccp,
                      const arma::vec& V,
                      double beta,
                      const arma::vec& u_pi,
                      arma::mat& EV,
                      arma::vec& V_new) {
  compute_ev_cols(P, V, EV);
  const uword S = ccp.n_rows;
  const uword K = ccp.n_cols;
  V_new.set_size(S);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (uword s = 0; s < S; ++s) {
    double cont = 0.0;
    for (uword k = 0; k < K; ++k) cont += ccp(s, k) * EV(s, k);
    V_new[s] = u_pi[s] + beta * cont;
  }
}


// ── make_bellman_result ───────────────────────────────────────────────────────
//
// Recompute final EV and CCP at the converged V, then pack into an R List.
// Called by the 10 accelerator methods in bellman_accel.cpp.

Rcpp::List make_bellman_result(const std::vector<arma::sp_mat>& P,
                               const arma::mat& U,
                               double beta,
                               const arma::vec& V,
                               int iter,
                               double delta,
                               bool converged) {
  const int S = U.n_rows;
  const int K = U.n_cols;
  mat EV(S, K), v_mat(S, K), ccp_out(S, K);
  compute_ev_cols(P, V, EV);
  combine_util_ev(U, EV, beta, v_mat);
  softmax_rows_inplace(v_mat, ccp_out);
  return List::create(
    Named("V")            = NumericVector(V.begin(), V.end()),
    Named("EV")           = wrap(EV),
    Named("ccp")          = wrap(ccp_out),
    Named("iter")         = iter,
    Named("tol_achieved") = delta,
    Named("converged")    = converged
  );
}
