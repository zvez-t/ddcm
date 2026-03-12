// bellman.cpp — Rcpp/Armadillo Bellman value-function iteration.
//
// Provides:
//   bellman_iterate_cpp()       — VFI from dgCMatrix list (one-off calls)
//   howard_iterate_cpp()        — Howard's PI from dgCMatrix list
//   pack_transitions_cpp()      — convert dgCMatrix list once → XPtr<SpMatCache>
//   bellman_prebuilt_cpp()      — VFI using XPtr cache (NFXP hot path)
//   howard_prebuilt_cpp()       — Howard's PI using XPtr cache
//
// Optimisation notes:
//   * dgCMatrix_to_sp_mat: typed int→uword cast + memcpy for doubles.
//   * EV/v_mat/V_new pre-allocated once outside loops (no per-iter alloc).
//   * emax_ev1_inplace / softmax_rows_inplace: scalar loops, no temporaries.
//   * pack_transitions_cpp returns an XPtr<SpMatCache> so sp_mat objects are
//     built exactly once per NFXP estimation and reused on every likelihood
//     call — zero S4 slot parsing, zero arma allocation per call.

#if defined(__GNUC__) || defined(__clang__)
#  pragma GCC optimize("O3,unroll-loops")
#  pragma GCC target("avx2,fma")
#endif

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]
#include <cstring>   // std::memcpy
#include <cmath>
#include <memory>    // std::shared_ptr

using namespace Rcpp;
using namespace arma;

// Cached container holding K already-converted sp_mat objects.
// Managed by an XPtr so R's GC keeps it alive for the lifetime of the
// NFXP optimisation loop without re-converting on every likelihood call.
struct SpMatCache {
  std::vector<sp_mat> P;
  explicit SpMatCache(int K) : P(K) {}
};


// ── Internal helpers ──────────────────────────────────────────────────────────

// Convert a dgCMatrix (CSC) to arma::sp_mat using std::memcpy bulk transfer.
static sp_mat dgCMatrix_to_sp_mat(SEXP x_) {
  S4            mat(x_);
  IntegerVector Dim = mat.slot("Dim");
  IntegerVector ri  = mat.slot("i");
  IntegerVector cp  = mat.slot("p");
  NumericVector xv  = mat.slot("x");

  const uword nr  = (uword) Dim[0];
  const uword nc  = (uword) Dim[1];
  const uword nnz = (uword) xv.size();

  if (nnz == 0L) return sp_mat(nr, nc);

  uvec row_indices(nnz);
  uvec col_ptrs(nc + 1);
  vec  values(nnz);

  // Bulk copy — one pass each, no per-element branch.
  // IntegerVector stores int (32-bit); uword is typically 64-bit, so we
  // cannot memcpy directly.  Use a typed loop but with no branch inside.
  const int* ri_ptr = ri.begin();
  const int* cp_ptr = cp.begin();
  for (uword k = 0; k < nnz;    ++k) row_indices[k] = (uword) ri_ptr[k];
  for (uword c = 0; c <= nc;    ++c) col_ptrs[c]    = (uword) cp_ptr[c];
  std::memcpy(values.memptr(), xv.begin(), nnz * sizeof(double));

  return sp_mat(row_indices, col_ptrs, values, nr, nc);
}

// Row-wise log-sum-exp + Euler-Mascheroni constant.
// v: S x K.  Returns S x 1 vector.
static inline void emax_ev1_inplace(const mat& v, vec& out) {
  const uword S = v.n_rows;
  const uword K = v.n_cols;
  out.set_size(S);
  for (uword s = 0; s < S; ++s) {
    double rm = v(s, 0);
    for (uword k = 1; k < K; ++k) {
      if (v(s, k) > rm) rm = v(s, k);
    }
    double acc = 0.0;
    for (uword k = 0; k < K; ++k) acc += std::exp(v(s, k) - rm);
    out[s] = std::log(acc) + rm + 0.5772156649015329;
  }
}

// Row-wise numerically-stable softmax.  v: S x K -> S x K.
static inline void softmax_rows_inplace(const mat& v, mat& out) {
  const uword S = v.n_rows;
  const uword K = v.n_cols;
  out.set_size(S, K);
  for (uword s = 0; s < S; ++s) {
    double rm = v(s, 0);
    for (uword k = 1; k < K; ++k) {
      if (v(s, k) > rm) rm = v(s, k);
    }
    double denom = 0.0;
    for (uword k = 0; k < K; ++k) {
      out(s, k) = std::exp(v(s, k) - rm);
      denom += out(s, k);
    }
    const double inv_denom = 1.0 / denom;
    for (uword k = 0; k < K; ++k) out(s, k) *= inv_denom;
  }
}

static inline void compute_ev_cols(const std::vector<sp_mat>& P,
                                   const vec& V,
                                   mat& EV) {
  const int K = static_cast<int>(P.size());
  for (int k = 0; k < K; ++k) EV.col(k) = P[k] * V;
}

static inline void combine_util_ev(const mat& U,
                                   const mat& EV,
                                   const double beta,
                                   mat& v_mat) {
  v_mat = U + beta * EV;
}

static inline void policy_utility(const mat& U,
                                  const mat& ccp,
                                  vec& u_pi) {
  const uword S = U.n_rows;
  const uword K = U.n_cols;
  u_pi.set_size(S);
  for (uword s = 0; s < S; ++s) {
    double acc = 0.5772156649015329;
    for (uword k = 0; k < K; ++k) {
      const double p = std::max(ccp(s, k), 1e-300);
      acc += ccp(s, k) * (U(s, k) - std::log(p));
    }
    u_pi[s] = acc;
  }
}

static inline void policy_eval_step(const std::vector<sp_mat>& P,
                                    const mat& ccp,
                                    const vec& V,
                                    const double beta,
                                    const vec& u_pi,
                                    mat& EV,
                                    vec& V_new) {
  compute_ev_cols(P, V, EV);
  const uword S = ccp.n_rows;
  const uword K = ccp.n_cols;
  V_new.set_size(S);
  for (uword s = 0; s < S; ++s) {
    double cont = 0.0;
    for (uword k = 0; k < K; ++k) cont += ccp(s, k) * EV(s, k);
    V_new[s] = u_pi[s] + beta * cont;
  }
}


// ── Exported: VFI Bellman contraction loop ────────────────────────────────────

//' Bellman value-function iteration — C++/Armadillo inner loop
//'
//' @param P_list   R list of K dgCMatrix sparse S x S transition matrices.
//' @param util     Numeric matrix, S x K.  Per-period utilities.
//' @param V_init   Numeric vector, length S.  Starting value function.
//' @param beta     Discount factor in [0, 1).
//' @param tol      Sup-norm convergence tolerance.
//' @param max_iter Maximum VFI iterations.
//' @param warn     Warn when max_iter reached without convergence.
//' @return Named list: V, EV, ccp, iter, tol_achieved, converged.
//' @keywords internal
// [[Rcpp::export]]
List bellman_iterate_cpp(List          P_list,
                         NumericMatrix util,
                         NumericVector V_init,
                         double        beta,
                         double        tol      = 1e-10,
                         int           max_iter = 10000,
                         bool          warn     = true) {
  const int S = util.nrow();
  const int K = util.ncol();

  std::vector<sp_mat> P(K);
  for (int k = 0; k < K; k++) P[k] = dgCMatrix_to_sp_mat(P_list[k]);

  const mat U(util.begin(), S, K, false);   // borrow R memory, no copy
  vec V = as<vec>(V_init);

  // Pre-allocate once outside the loop
  mat EV(S, K);
  mat v_mat(S, K);
  vec V_new(S);

  bool   converged = false;
  double delta     = R_PosInf;
  int    iter      = 0;

  while (iter < max_iter) {
    ++iter;
    compute_ev_cols(P, V, EV);
    combine_util_ev(U, EV, beta, v_mat);
    emax_ev1_inplace(v_mat, V_new);
    delta = max(abs(V_new - V));
    V     = V_new;
    if (delta < tol) { converged = true; break; }
  }

  if (!converged && warn) {
    Rcpp::warning(
      "bellman_iterate_cpp: did not converge after %d iterations. "
      "Final sup-norm: %.4g.", max_iter, delta);
  }

  // Recompute final EV/CCP only when convergence break was taken
  // (loop already holds current EV/v_mat in the non-convergence path)
  if (converged) {
    compute_ev_cols(P, V, EV);
    combine_util_ev(U, EV, beta, v_mat);
  }
  mat ccp(S, K);
  softmax_rows_inplace(v_mat, ccp);

  return List::create(
    Named("V")            = NumericVector(V.begin(), V.end()),
    Named("EV")           = wrap(EV),
    Named("ccp")          = wrap(ccp),
    Named("iter")         = iter,
    Named("tol_achieved") = delta,
    Named("converged")    = converged
  );
}


// ── Exported: Howard's policy-function iteration ──────────────────────────────

//' Howard's policy-function iteration — C++/Armadillo
//'
//' Alternates between a greedy CCP policy-improvement step and policy
//' evaluation.  For smaller problems this uses an exact sparse direct solve;
//' for larger problems it switches to modified policy iteration, which avoids
//' repeatedly rebuilding the policy-weighted sparse matrix and is often
//' substantially faster in practice.
//'
//' @param P_list   R list of K dgCMatrix sparse S x S transition matrices.
//' @param util     Numeric matrix, S x K.
//' @param V_init   Numeric vector, length S.
//' @param beta     Discount factor in [0, 1).
//' @param tol      Convergence tolerance on sup-norm of delta-V.
//' @param max_iter Maximum Howard sweeps.
//' @param warn     Warn on non-convergence.
//' @return Named list: V, EV, ccp, iter, tol_achieved, converged.
//' @keywords internal
// [[Rcpp::export]]
List howard_iterate_cpp(List          P_list,
                        NumericMatrix util,
                        NumericVector V_init,
                        double        beta,
                        double        tol      = 1e-10,
                        int           max_iter = 500,
                        bool          warn     = true) {
  const int S = util.nrow();
  const int K = util.ncol();

  std::vector<sp_mat> P(K);
  for (int k = 0; k < K; k++) P[k] = dgCMatrix_to_sp_mat(P_list[k]);

  const mat U(util.begin(), S, K, false);
  vec V = as<vec>(V_init);

  const bool use_exact_sparse_solve = (S <= 50);
  const int policy_eval_steps = 20;

  sp_mat I_S(S, S);
  if (use_exact_sparse_solve) I_S.eye();

  mat EV(S, K);
  mat v_mat(S, K);
  mat ccp(S, K);
  vec u_pi(S);
  vec V_new(S);

  bool   converged = false;
  double delta     = R_PosInf;
  int    iter      = 0;

  vec V_eval(S);

  while (iter < max_iter) {
    ++iter;

    // ── Step 1: policy improvement ───────────────────────────────────────────
    compute_ev_cols(P, V, EV);
    combine_util_ev(U, EV, beta, v_mat);
    softmax_rows_inplace(v_mat, ccp);

    // ── Step 2: policy-weighted utility (logit entropy correction) ───────────
    // u_pi(s) = sum_a ccp(s,a) [u(s,a) - log ccp(s,a)] + gamma
    policy_utility(U, ccp, u_pi);

    // ── Step 3: policy evaluation ────────────────────────────────────────────
    if (use_exact_sparse_solve) {
      sp_mat A(S, S);
      for (int k = 0; k < K; k++) {
        sp_mat Pk = P[k];
        for (sp_mat::iterator it = Pk.begin(); it != Pk.end(); ++it) {
          *it *= ccp((uword)it.row(), (uword)k);
        }
        A += Pk;
      }
      sp_mat lhs = I_S - beta * A;
      bool ok = arma::spsolve(V_new, lhs, u_pi, "lapack");
      if (!ok) {
        policy_eval_step(P, ccp, V, beta, u_pi, EV, V_new);
      }
    } else {
      V_eval = V;
      for (int pe = 0; pe < policy_eval_steps; ++pe) {
        policy_eval_step(P, ccp, V_eval, beta, u_pi, EV, V_new);
        if (max(abs(V_new - V_eval)) < std::max(1e-12, tol * 0.1)) break;
        V_eval = V_new;
      }
    }

    delta = max(abs(V_new - V));
    V     = V_new;
    if (delta < tol) { converged = true; break; }
  }

  if (!converged && warn) {
    Rcpp::warning(
      "howard_iterate_cpp: did not converge after %d iterations. "
      "Final sup-norm: %.4g.", max_iter, delta);
  }

  // Final EV and CCP at converged V
  compute_ev_cols(P, V, EV);
  combine_util_ev(U, EV, beta, v_mat);
  softmax_rows_inplace(v_mat, ccp);

  return List::create(
    Named("V")            = NumericVector(V.begin(), V.end()),
    Named("EV")           = wrap(EV),
    Named("ccp")          = wrap(ccp),
    Named("iter")         = iter,
    Named("tol_achieved") = delta,
    Named("converged")    = converged
  );
}

// ── Pre-built sp_mat cache via XPtr ──────────────────────────────────────────
//
// pack_transitions_cpp() converts a dgCMatrix list once and stores the
// resulting arma::sp_mat objects inside a heap-allocated SpMatCache held by
// an R external pointer (XPtr).  R's GC keeps the cache alive for the
// lifetime of the NFXP optimisation.  bellman_prebuilt_cpp /
// howard_prebuilt_cpp unwrap the XPtr and use the sp_mat objects directly --
// zero S4 slot parsing, zero re-allocation per likelihood call.


//' Convert a dgCMatrix list to a cached C++ sp_mat collection (XPtr)
//'
//' Parses each S4 dgCMatrix slot exactly once and stores the resulting
//' `arma::sp_mat` objects in a heap-allocated struct managed by an R external
//' pointer.  Pass the returned object to [bellman_prebuilt_cpp()] or
//' [howard_prebuilt_cpp()] to eliminate per-call S4 parsing overhead.
//'
//' @param P_list R list of K dgCMatrix S x S transition matrices.
//' @return An R external pointer wrapping the cached sp_mat collection.
//' @keywords internal
// [[Rcpp::export]]
SEXP pack_transitions_cpp(List P_list) {
  const int K = P_list.size();
  SpMatCache* cache = new SpMatCache(K);
  for (int k = 0; k < K; ++k)
    cache->P[k] = dgCMatrix_to_sp_mat(P_list[k]);
  Rcpp::XPtr<SpMatCache> xptr(cache, true);   // true = delete on GC
  return xptr;
}


// ── Exported: VFI from XPtr cache (NFXP hot path) ────────────────────────────

//' Bellman VFI using a pre-cached sp_mat collection
//'
//' Identical to [bellman_iterate_cpp()] but accepts the `XPtr` returned by
//' [pack_transitions_cpp()], so the dgCMatrix S4 parse is skipped entirely.
//'
//' @param cache  External pointer from [pack_transitions_cpp()].
//' @param util   Numeric matrix, S x K.
//' @param V_init Numeric vector, length S.
//' @param beta,tol,max_iter,warn Same as [bellman_iterate_cpp()].
//' @return Same named list as [bellman_iterate_cpp()].
//' @keywords internal
// [[Rcpp::export]]
List bellman_prebuilt_cpp(SEXP          cache,
                          NumericMatrix util,
                          NumericVector V_init,
                          double        beta,
                          double        tol      = 1e-10,
                          int           max_iter = 10000,
                          bool          warn     = true) {
  Rcpp::XPtr<SpMatCache> xptr(cache);
  const std::vector<sp_mat>& P = xptr->P;
  const int S = util.nrow();
  const int K = util.ncol();

  const mat U(util.begin(), S, K, false);
  vec V = as<vec>(V_init);

  mat EV(S, K), v_mat(S, K);
  vec V_new(S);
  bool   converged = false;
  double delta     = R_PosInf;
  int    iter      = 0;

  while (iter < max_iter) {
    ++iter;
    compute_ev_cols(P, V, EV);
    combine_util_ev(U, EV, beta, v_mat);
    emax_ev1_inplace(v_mat, V_new);
    delta = max(abs(V_new - V));
    V     = V_new;
    if (delta < tol) { converged = true; break; }
  }

  if (!converged && warn)
    Rcpp::warning("bellman_prebuilt_cpp: did not converge after %d iterations. "
                  "Final sup-norm: %.4g.", max_iter, delta);

  if (converged) {
    compute_ev_cols(P, V, EV);
    combine_util_ev(U, EV, beta, v_mat);
  }
  mat ccp(S, K);
  softmax_rows_inplace(v_mat, ccp);

  return List::create(
    Named("V")            = NumericVector(V.begin(), V.end()),
    Named("EV")           = wrap(EV),
    Named("ccp")          = wrap(ccp),
    Named("iter")         = iter,
    Named("tol_achieved") = delta,
    Named("converged")    = converged
  );
}


// ── Exported: Howard's PI from XPtr cache (NFXP hot path) ────────────────────

//' Howard's PI using a pre-cached sp_mat collection
//'
//' @param cache  External pointer from [pack_transitions_cpp()].
//' @param util,V_init,beta,tol,max_iter,warn Same as [howard_iterate_cpp()].
//' @return Same named list as [howard_iterate_cpp()].
//' @keywords internal
// [[Rcpp::export]]
List howard_prebuilt_cpp(SEXP          cache,
                         NumericMatrix util,
                         NumericVector V_init,
                         double        beta,
                         double        tol      = 1e-10,
                         int           max_iter = 500,
                         bool          warn     = true) {
  Rcpp::XPtr<SpMatCache> xptr(cache);
  const std::vector<sp_mat>& P = xptr->P;
  const int S = util.nrow();
  const int K = util.ncol();

  const mat U(util.begin(), S, K, false);
  vec V = as<vec>(V_init);

  const bool use_exact_sparse_solve = (S <= 50);
  const int  policy_eval_steps      = 20;

  sp_mat I_S(S, S);
  if (use_exact_sparse_solve) I_S.eye();

  mat EV(S, K), v_mat(S, K), ccp(S, K);
  vec u_pi(S), V_new(S), V_eval(S);
  bool   converged = false;
  double delta     = R_PosInf;
  int    iter      = 0;

  while (iter < max_iter) {
    ++iter;
    compute_ev_cols(P, V, EV);
    combine_util_ev(U, EV, beta, v_mat);
    softmax_rows_inplace(v_mat, ccp);
    policy_utility(U, ccp, u_pi);

    if (use_exact_sparse_solve) {
      sp_mat A(S, S);
      for (int k = 0; k < K; ++k) {
        sp_mat Pk = P[k];
        for (sp_mat::iterator it = Pk.begin(); it != Pk.end(); ++it)
          *it *= ccp((uword)it.row(), (uword)k);
        A += Pk;
      }
      sp_mat lhs = I_S - beta * A;
      bool ok = arma::spsolve(V_new, lhs, u_pi, "lapack");
      if (!ok) policy_eval_step(P, ccp, V, beta, u_pi, EV, V_new);
    } else {
      V_eval = V;
      for (int pe = 0; pe < policy_eval_steps; ++pe) {
        policy_eval_step(P, ccp, V_eval, beta, u_pi, EV, V_new);
        if (max(abs(V_new - V_eval)) < std::max(1e-12, tol * 0.1)) break;
        V_eval = V_new;
      }
    }

    delta = max(abs(V_new - V));
    V     = V_new;
    if (delta < tol) { converged = true; break; }
  }

  if (!converged && warn)
    Rcpp::warning("howard_prebuilt_cpp: did not converge after %d iterations. "
                  "Final sup-norm: %.4g.", max_iter, delta);

  compute_ev_cols(P, V, EV);
  combine_util_ev(U, EV, beta, v_mat);
  softmax_rows_inplace(v_mat, ccp);

  return List::create(
    Named("V")            = NumericVector(V.begin(), V.end()),
    Named("EV")           = wrap(EV),
    Named("ccp")          = wrap(ccp),
    Named("iter")         = iter,
    Named("tol_achieved") = delta,
    Named("converged")    = converged
  );
}
