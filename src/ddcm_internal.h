// ddcm_internal.h — shared C++ primitives for the ddcm package.
//
// Included by bellman.cpp, bellman_accel.cpp, emax.cpp, mpec.cpp,
// loglik.cpp, and hmm_filter.cpp.
//
// Provides:
//   EULER_MASCHERONI       — Euler–Mascheroni constant γ ≈ 0.5772
//   SpMatCache             — XPtr payload for pre-built transition matrices
//   dgCMatrix_to_sp_mat()  — S4 dgCMatrix → arma::sp_mat (sparse)
//   dgCMatrix_to_dense()   — S4 dgCMatrix → arma::mat  (dense)
//   emax_ev1_inplace()     — row-wise log-sum-exp + γ (writes into out)
//   softmax_rows_inplace() — row-wise softmax (writes into out)
//   compute_ev_cols()      — EV[:,k] = P[k] * V
//   combine_util_ev()      — v_mat = U + beta * EV
//   policy_utility()       — logit-entropy u_pi(s)
//   policy_eval_step()     — one policy-evaluation step
//   make_bellman_result()  — pack V/EV/ccp/iter/… into an R List
//   bellman_step()         — one Bellman contraction T(V) [inline]

#pragma once

#include <RcppArmadillo.h>
#include <vector>
#include <cstring> // std::memcpy
#include <cmath>
#include <memory>
#include <limits>

// ── Euler–Mascheroni constant ─────────────────────────────────────────────────

constexpr double EULER_MASCHERONI = 0.5772156649015329;

// ── XPtr payload: pre-built arma::sp_mat cache ───────────────────────────────
//
// pack_transitions_cpp() converts a dgCMatrix list once and stores the
// resulting arma::sp_mat objects in a heap-allocated SpMatCache held by
// an R external pointer (XPtr).  R's GC keeps the cache alive for the
// lifetime of the NFXP optimisation.

struct SpMatCache {
  std::vector<arma::sp_mat> P;
  explicit SpMatCache(int K) : P(K) {}
};

// ── Declarations of shared helpers ───────────────────────────────────────────

// Convert a dgCMatrix S4 object to arma::sp_mat (sparse, bulk memcpy).
arma::sp_mat dgCMatrix_to_sp_mat(SEXP x);

// Convert an R list of dgCMatrix objects to a vector of sparse matrices.
std::vector<arma::sp_mat> transition_list_to_sp_mats(Rcpp::List P_list, int K);

// Borrow the transition vector held by a SpMatCache external pointer.
const std::vector<arma::sp_mat> &transition_cache_from_xptr(SEXP cache);

// Convert a dgCMatrix S4 object to arma::mat (dense, CSC scatter loop).
arma::mat dgCMatrix_to_dense(SEXP x);

// Row-wise log-sum-exp + EULER_MASCHERONI.  v: S×K → out: length-S.
void emax_ev1_inplace(const arma::mat &v, arma::vec &out);

// Row-wise numerically-stable softmax.  v: S×K → out: S×K.
void softmax_rows_inplace(const arma::mat &v, arma::mat &out);

// EV[:,k] = P[k] * V  for k = 0, ..., K-1.
void compute_ev_cols(const std::vector<arma::sp_mat> &P, const arma::vec &V, arma::mat &EV);

// v_mat = U + beta * EV.
void combine_util_ev(const arma::mat &U, const arma::mat &EV, double beta, arma::mat &v_mat);

// Logit-entropy weighted utility:
//   u_pi(s) = γ + sum_a ccp(s,a) * [U(s,a) – log ccp(s,a)]
void policy_utility(const arma::mat &U, const arma::mat &ccp, arma::vec &u_pi);

// One policy-evaluation step:
//   V_new(s) = u_pi(s) + beta * sum_a ccp(s,a) * EV(s,a)
void policy_eval_step(const std::vector<arma::sp_mat> &P, const arma::mat &ccp, const arma::vec &V,
                      double beta, const arma::vec &u_pi, arma::mat &EV, arma::vec &V_new);

// Policy-weighted transition matrix A(s,s') = sum_k ccp(s,k) * P[k](s,s').
// Read-only on P — required when P is reused from an XPtr cache.
arma::sp_mat policy_weighted_transition(const std::vector<arma::sp_mat> &P, const arma::mat &ccp);

// Pack convergence results into a named R List
//   {V, EV, ccp, iter, tol_achieved, converged}.
Rcpp::List make_bellman_result(const std::vector<arma::sp_mat> &P, const arma::mat &U, double beta,
                               const arma::vec &V, int iter, double delta, bool converged);

inline void check_v_init_length(const Rcpp::NumericVector &V_init, int S) {
  if (V_init.size() != S) {
    Rcpp::stop("V_init must have length S = %d (got %d).", S, V_init.size());
  }
}

inline void check_obs_indices(const Rcpp::IntegerVector &state_idx,
                              const Rcpp::IntegerVector &action_idx,
                              int S, int K) {
  if (state_idx.size() != action_idx.size()) {
    Rcpp::stop("state_idx and action_idx must have the same length.");
  }
  const int n = state_idx.size();
  for (int i = 0; i < n; i++) {
    const int s = state_idx[i];
    const int a = action_idx[i];
    if (Rcpp::IntegerVector::is_na(s) || s < 1 || s > S) {
      Rcpp::stop("state_idx[%d] = %d is out of range [1, %d].", i + 1, s, S);
    }
    if (Rcpp::IntegerVector::is_na(a) || a < 1 || a > K) {
      Rcpp::stop("action_idx[%d] = %d is out of range [1, %d].", i + 1, a, K);
    }
  }
}

// ── bellman_step (inline) ─────────────────────────────────────────────────────
//
// One full Bellman contraction: V_new = T(V) = emax(U + beta * P*V).
// Declared inline so the compiler can avoid call overhead in tight loops.

inline void bellman_step(const std::vector<arma::sp_mat> &P, const arma::mat &U, double beta,
                         const arma::vec &V, arma::vec &V_new, arma::mat &EV, arma::mat &v_mat) {
  compute_ev_cols(P, V, EV);
  combine_util_ev(U, EV, beta, v_mat);
  emax_ev1_inplace(v_mat, V_new);
}
