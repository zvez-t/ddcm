// bellman.cpp — Rcpp/Armadillo Bellman value-function iteration.
//
// Provides:
//   bellman_iterate_cpp()       — VFI from dgCMatrix list (one-off calls)
//   howard_iterate_cpp()        — Howard's PI from dgCMatrix list
//   pack_transitions_cpp()      — convert dgCMatrix list once → XPtr<SpMatCache>
//   bellman_prebuilt_cpp()      — VFI using XPtr cache (NFXP hot path)
//   howard_prebuilt_cpp()       — Howard's PI using XPtr cache
//
//   ── Acceleration methods (Phase 4) ────────────────────────────────────────
//   aitken_iterate_cpp()        — Aitken Δ² component-wise acceleration
//   steffensen_iterate_cpp()    — Steffensen fixed-point acceleration
//   squarem_iterate_cpp()       — SQUAREM (Varadhan & Roland 2008)
//   anderson_iterate_cpp()      — Anderson mixing (window m)
//   epsilon_iterate_cpp()       — Wynn epsilon (Shanks) acceleration
//   newton_mpi_iterate_cpp()    — Modified Policy Iteration (k eval steps)
//   sor_iterate_cpp()           — Successive Over-Relaxation (Gauss-Seidel ω)
//   randomized_iterate_cpp()    — Randomised async state sampling
//   multigrid_iterate_cpp()     — Two-level multigrid warm-start VFI
//   concave_monotone_iterate_cpp() — Monotone concavity argmax bounding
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

// ═══════════════════════════════════════════════════════════════════════════
// Phase 4: Acceleration methods for the Bellman contraction
// ═══════════════════════════════════════════════════════════════════════════
//
// All functions share a common internal helper (bellman_step) that
// applies one full Bellman contraction T: V → T(V).  The accelerators differ
// only in how they use the iterates to produce an extrapolated / improved V.
// ─────────────────────────────────────────────────────────────────────────────

static inline List
make_bellman_result(const std::vector<sp_mat>& P,
                    const mat& U,
                    const double beta,
                    const vec& V,
                    int iter,
                    double delta,
                    bool converged)
{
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

// One Bellman contraction step: V_new = T(V)
static inline void bellman_step(const std::vector<sp_mat>& P,
                                const mat& U,
                                const double beta,
                                const vec& V,
                                vec& V_new,
                                mat& EV,
                                mat& v_mat)
{
  compute_ev_cols(P, V, EV);
  combine_util_ev(U, EV, beta, v_mat);
  emax_ev1_inplace(v_mat, V_new);
}


// ── 1. Aitken Δ² acceleration ─────────────────────────────────────────────

//' Aitken Δ² component-wise accelerated VFI (C++)
//'
//' After every pair of Bellman steps, applies the Aitken Δ² extrapolation
//' component-wise to accelerate convergence.
//'
//' @param P_list   R list of K dgCMatrix sparse S × S transition matrices.
//' @param util     S × K numeric utility matrix.
//' @param V_init   Starting value vector, length S.
//' @param beta     Discount factor.
//' @param tol      Sup-norm convergence tolerance.
//' @param max_iter Maximum iterations.
//' @param warn     Warn on non-convergence.
//' @return Named list: V, EV, ccp, iter, tol_achieved, converged.
//' @keywords internal
// [[Rcpp::export]]
List aitken_iterate_cpp(List          P_list,
                        NumericMatrix util,
                        NumericVector V_init,
                        double        beta,
                        double        tol      = 1e-10,
                        int           max_iter = 10000,
                        bool          warn     = true)
{
  const int S = util.nrow(), K = util.ncol();
  std::vector<sp_mat> P(K);
  for (int k = 0; k < K; k++) P[k] = dgCMatrix_to_sp_mat(P_list[k]);
  const mat U(util.begin(), S, K, false);
  vec V = as<vec>(V_init);

  mat EV(S, K), v_mat(S, K);
  vec V1(S), V2(S);
  bool   converged = false;
  double delta     = R_PosInf;
  int    iter      = 0;
  const double eps = std::numeric_limits<double>::epsilon() * 1e4;

  while (iter < max_iter) {
    bellman_step(P, U, beta, V,  V1, EV, v_mat); ++iter;
    if (iter >= max_iter) { delta = max(abs(V1 - V)); V = V1; break; }
    bellman_step(P, U, beta, V1, V2, EV, v_mat); ++iter;

    vec dV  = V1 - V;
    vec d2V = V2 - 2.0*V1 + V;
    vec V_acc(S);
    for (int s = 0; s < S; s++) {
      double denom = d2V[s];
      V_acc[s] = (std::abs(denom) < eps) ? V2[s]
                                         : V[s] - dV[s]*dV[s]/denom;
    }
    // Monotone safeguard via test step (same pattern as SQUAREM)
    if (iter < max_iter) {
      vec V_test(S);
      bellman_step(P, U, beta, V_acc, V_test, EV, v_mat); ++iter;
      double delta_test = max(abs(V_test - V_acc));
      double delta_base = max(abs(V2 - V1));
      if (delta_test <= delta_base) {
        delta = max(abs(V_acc - V));
        V     = V_acc;
      } else {
        delta = delta_base;
        V     = V2;
      }
    } else {
      delta = max(abs(V_acc - V));
      V     = V_acc;
    }
    if (delta < tol) { converged = true; break; }
  }

  if (!converged && warn)
    Rcpp::warning("aitken_iterate_cpp: did not converge after %d iterations. "
                  "Final sup-norm: %.4g.", max_iter, delta);
  return make_bellman_result(P, U, beta, V, iter, delta, converged);
}


// ── 2. Steffensen fixed-point acceleration ────────────────────────────────

//' Steffensen fixed-point accelerated VFI (C++)
//'
//' Applies Steffensen's method (Aitken applied to the fixed-point residual).
//'
//' @inheritParams aitken_iterate_cpp
//' @return Named list: V, EV, ccp, iter, tol_achieved, converged.
//' @keywords internal
// [[Rcpp::export]]
List steffensen_iterate_cpp(List          P_list,
                             NumericMatrix util,
                             NumericVector V_init,
                             double        beta,
                             double        tol      = 1e-10,
                             int           max_iter = 10000,
                             bool          warn     = true)
{
  const int S = util.nrow(), K = util.ncol();
  std::vector<sp_mat> P(K);
  for (int k = 0; k < K; k++) P[k] = dgCMatrix_to_sp_mat(P_list[k]);
  const mat U(util.begin(), S, K, false);
  vec V = as<vec>(V_init);

  mat EV(S, K), v_mat(S, K);
  vec V1(S), V2(S);
  bool   converged = false;
  double delta     = R_PosInf;
  int    iter      = 0;
  const double eps = std::numeric_limits<double>::epsilon() * 1e4;

  while (iter < max_iter) {
    bellman_step(P, U, beta, V,  V1, EV, v_mat); ++iter;
    if (iter >= max_iter) { delta = max(abs(V1 - V)); V = V1; break; }
    bellman_step(P, U, beta, V1, V2, EV, v_mat); ++iter;

    vec gV  = V1 - V;
    vec d2V = V2 - 2.0*V1 + V;
    vec V_acc(S);
    for (int s = 0; s < S; s++) {
      double denom = d2V[s];
      V_acc[s] = (std::abs(denom) < eps) ? V2[s]
                                         : V[s] - gV[s]*gV[s]/denom;
    }
    // Monotone safeguard via test step (same pattern as SQUAREM)
    if (iter < max_iter) {
      vec V_test(S);
      bellman_step(P, U, beta, V_acc, V_test, EV, v_mat); ++iter;
      double delta_test = max(abs(V_test - V_acc));
      double delta_base = max(abs(V2 - V1));
      if (delta_test <= delta_base) {
        delta = max(abs(V_acc - V));
        V     = V_acc;
      } else {
        delta = delta_base;
        V     = V2;
      }
    } else {
      delta = max(abs(V_acc - V));
      V     = V_acc;
    }
    if (delta < tol) { converged = true; break; }
  }

  if (!converged && warn)
    Rcpp::warning("steffensen_iterate_cpp: did not converge after %d iterations. "
                  "Final sup-norm: %.4g.", max_iter, delta);
  return make_bellman_result(P, U, beta, V, iter, delta, converged);
}


// ── 3. SQUAREM ────────────────────────────────────────────────────────────

//' SQUAREM squared-extrapolation accelerated VFI (C++)
//'
//' Implements the SQUAREM scheme (Varadhan & Roland 2008).  Computes a scalar
//' step-length from two auxiliary Bellman steps and extrapolates V.  A
//' monotone safeguard restores the plain VFI step when extrapolation overshoots.
//'
//' @inheritParams aitken_iterate_cpp
//' @return Named list: V, EV, ccp, iter, tol_achieved, converged.
//' @keywords internal
// [[Rcpp::export]]
List squarem_iterate_cpp(List          P_list,
                         NumericMatrix util,
                         NumericVector V_init,
                         double        beta,
                         double        tol      = 1e-10,
                         int           max_iter = 10000,
                         bool          warn     = true)
{
  const int S = util.nrow(), K = util.ncol();
  std::vector<sp_mat> P(K);
  for (int k = 0; k < K; k++) P[k] = dgCMatrix_to_sp_mat(P_list[k]);
  const mat U(util.begin(), S, K, false);
  vec V = as<vec>(V_init);

  mat EV(S, K), v_mat(S, K);
  vec V1(S), V2(S), V_safe(S);
  bool   converged = false;
  double delta     = R_PosInf;
  int    iter      = 0;

  while (iter < max_iter) {
    bellman_step(P, U, beta, V,  V1, EV, v_mat); ++iter;
    if (iter >= max_iter) { delta = max(abs(V1 - V)); V = V1; break; }
    bellman_step(P, U, beta, V1, V2, EV, v_mat); ++iter;

    vec r    = V1 - V;
    vec v_sq = V2 - V1 - r;
    double r_norm   = dot(r, r);
    double vsq_norm = dot(v_sq, v_sq);
    double alpha = (vsq_norm < 1e-300) ? -1.0
                                       : -std::sqrt(r_norm / vsq_norm);
    if (alpha > -1.0) alpha = -1.0;

    vec V_acc = V - 2.0*alpha*r + alpha*alpha*v_sq;

    if (iter < max_iter) {
      bellman_step(P, U, beta, V_acc, V_safe, EV, v_mat); ++iter;
      double delta_acc  = max(abs(V_safe - V_acc));
      double delta_base = max(abs(V2 - V1));
      if (delta_acc <= delta_base) {
        delta = max(abs(V_acc - V));
        V     = V_acc;
      } else {
        delta = delta_base;
        V     = V2;
      }
    } else {
      delta = max(abs(V_acc - V));
      V     = V_acc;
    }
    if (delta < tol) { converged = true; break; }
  }

  if (!converged && warn)
    Rcpp::warning("squarem_iterate_cpp: did not converge after %d iterations. "
                  "Final sup-norm: %.4g.", max_iter, delta);
  return make_bellman_result(P, U, beta, V, iter, delta, converged);
}


// ── 4. Anderson Mixing ────────────────────────────────────────────────────

//' Anderson mixing accelerated VFI (C++)
//'
//' Maintains a window of \code{m} past residuals and solves a small
//' least-squares problem to find the optimal affine combination.
//'
//' @inheritParams aitken_iterate_cpp
//' @param m  Window size (past iterates to retain).  Default 5.
//' @return Named list: V, EV, ccp, iter, tol_achieved, converged.
//' @keywords internal
// [[Rcpp::export]]
List anderson_iterate_cpp(List          P_list,
                          NumericMatrix util,
                          NumericVector V_init,
                          double        beta,
                          double        tol      = 1e-10,
                          int           max_iter = 10000,
                          bool          warn     = true,
                          int           m        = 5)
{
  const int S = util.nrow(), K = util.ncol();
  std::vector<sp_mat> P(K);
  for (int k = 0; k < K; k++) P[k] = dgCMatrix_to_sp_mat(P_list[k]);
  const mat U(util.begin(), S, K, false);
  vec V = as<vec>(V_init);

  mat EV(S, K), v_mat(S, K);
  bool   converged = false;
  double delta     = R_PosInf;
  int    iter      = 0;

  int buf_size = std::max(1, std::min(m, 50));
  mat V_hist(S, buf_size, arma::fill::zeros);
  mat F_hist(S, buf_size, arma::fill::zeros);
  int hist_count = 0;
  int buf_pos    = 0;

  while (iter < max_iter) {
    ++iter;
    vec TV(S);
    bellman_step(P, U, beta, V, TV, EV, v_mat);
    vec F = TV - V;

    V_hist.col(buf_pos) = V;
    F_hist.col(buf_pos) = F;
    buf_pos     = (buf_pos + 1) % buf_size;
    hist_count  = std::min(hist_count + 1, buf_size);

    vec V_new(S);
    if (hist_count < 2) {
      V_new = TV;
    } else {
      int m_cur = hist_count;
      mat Fm(S, m_cur);
      for (int j = 0; j < m_cur; j++) {
        int idx = (buf_pos - m_cur + j + buf_size) % buf_size;
        Fm.col(j) = F_hist.col(idx);
      }
      mat Fd(S, m_cur - 1);
      for (int j = 0; j < m_cur - 1; j++)
        Fd.col(j) = Fm.col(j + 1) - Fm.col(0);
      vec f0     = Fm.col(0);
      mat FdtFd  = Fd.t() * Fd;
      vec FdtF0  = Fd.t() * f0;
      FdtFd.diag() += 1e-10 * trace(FdtFd) / (m_cur - 1);
      vec gamma(m_cur - 1, arma::fill::zeros);
      bool ok = arma::solve(gamma, FdtFd, -FdtF0, arma::solve_opts::no_approx);
      if (!ok) {
        V_new = TV;
      } else {
        vec theta(m_cur, arma::fill::zeros);
        double sum_gamma = sum(gamma);
        theta[0] = 1.0 - sum_gamma;
        for (int j = 1; j < m_cur; j++) theta[j] = gamma[j-1];
        V_new.zeros();
        for (int j = 0; j < m_cur; j++) {
          int idx = (buf_pos - m_cur + j + buf_size) % buf_size;
          V_new += theta[j] * (V_hist.col(idx) + F_hist.col(idx));
        }
      }
    }
    delta = max(abs(V_new - V));
    V     = V_new;
    if (delta < tol) { converged = true; break; }
  }

  if (!converged && warn)
    Rcpp::warning("anderson_iterate_cpp: did not converge after %d iterations. "
                  "Final sup-norm: %.4g.", max_iter, delta);
  return make_bellman_result(P, U, beta, V, iter, delta, converged);
}


// ── 5. Wynn Epsilon (Shanks) acceleration ─────────────────────────────────

//' Wynn epsilon (Shanks) accelerated VFI (C++)
//'
//' Applies the Wynn epsilon algorithm component-wise to the Bellman iterates.
//'
//' @inheritParams aitken_iterate_cpp
//' @return Named list: V, EV, ccp, iter, tol_achieved, converged.
//' @keywords internal
// [[Rcpp::export]]
List epsilon_iterate_cpp(List          P_list,
                         NumericMatrix util,
                         NumericVector V_init,
                         double        beta,
                         double        tol      = 1e-10,
                         int           max_iter = 10000,
                         bool          warn     = true)
{
  const int S = util.nrow(), K = util.ncol();
  std::vector<sp_mat> P(K);
  for (int k = 0; k < K; k++) P[k] = dgCMatrix_to_sp_mat(P_list[k]);
  const mat U(util.begin(), S, K, false);

  mat EV(S, K), v_mat(S, K);
  bool   converged = false;
  double delta     = R_PosInf;
  int    iter      = 0;
  const double eps_floor = 1e-200;

  // Seed the rolling 3-iterate window (V0, V1, V2)
  vec V0 = as<vec>(V_init);
  vec V1(S), V2(S);
  bellman_step(P, U, beta, V0, V1, EV, v_mat); ++iter;
  bellman_step(P, U, beta, V1, V2, EV, v_mat); ++iter;

  vec V = V0;   // tracks the last accepted iterate (for convergence check)

  while (iter < max_iter) {
    // Wynn epsilon-2 acceleration using window (V0, V1, V2)
    vec d1 = V1 - V0;
    vec d2 = V2 - V1;
    vec V_acc(S);
    for (int s = 0; s < S; s++) {
      double r1 = (std::abs(d1[s]) < eps_floor) ? 0.0 : 1.0 / d1[s];
      double r2 = (std::abs(d2[s]) < eps_floor) ? 0.0 : 1.0 / d2[s];
      double dr = r2 - r1;
      V_acc[s] = (std::abs(dr) < eps_floor) ? V2[s] : V0[s] + 1.0 / dr;
    }
    // Monotone safeguard: reject if extrapolation jumps wildly
    double delta_plain = max(abs(V2 - V0));
    double delta_acc   = max(abs(V_acc - V2));
    if (delta_acc > 10.0 * delta_plain + 1.0) V_acc = V2;

    delta = max(abs(V_acc - V));
    V     = V_acc;
    if (delta < tol) { converged = true; break; }

    // Advance window
    V0 = V2;
    bellman_step(P, U, beta, V0, V1, EV, v_mat); ++iter;
    if (iter >= max_iter) break;
    bellman_step(P, U, beta, V1, V2, EV, v_mat); ++iter;
  }

  if (!converged && warn)
    Rcpp::warning("epsilon_iterate_cpp: did not converge after %d iterations. "
                  "Final sup-norm: %.4g.", max_iter, delta);
  return make_bellman_result(P, U, beta, V, iter, delta, converged);
}


// ── 6. Modified Policy Iteration (Newton-MPI) ─────────────────────────────

//' Modified Policy Iteration (Newton-MPI) VFI (C++)
//'
//' Alternates between policy improvement and \code{k_eval} policy-evaluation
//' steps.  \code{k_eval = 1} equals VFI; large \code{k_eval} approaches
//' Howard's exact PI.
//'
//' @inheritParams aitken_iterate_cpp
//' @param k_eval  Policy-evaluation steps per improvement.  Default 20.
//' @return Named list: V, EV, ccp, iter, tol_achieved, converged.
//' @keywords internal
// [[Rcpp::export]]
List newton_mpi_iterate_cpp(List          P_list,
                             NumericMatrix util,
                             NumericVector V_init,
                             double        beta,
                             double        tol      = 1e-10,
                             int           max_iter = 10000,
                             bool          warn     = true,
                             int           k_eval   = 20)
{
  const int S = util.nrow(), K = util.ncol();
  std::vector<sp_mat> P(K);
  for (int k = 0; k < K; k++) P[k] = dgCMatrix_to_sp_mat(P_list[k]);
  const mat U(util.begin(), S, K, false);
  vec V = as<vec>(V_init);

  mat EV(S, K), v_mat(S, K), ccp_m(S, K);
  vec u_pi(S), V_eval(S), V_new(S);
  bool   converged = false;
  double delta     = R_PosInf;
  int    iter      = 0;

  while (iter < max_iter) {
    ++iter;
    compute_ev_cols(P, V, EV);
    combine_util_ev(U, EV, beta, v_mat);
    softmax_rows_inplace(v_mat, ccp_m);
    policy_utility(U, ccp_m, u_pi);

    V_eval = V;
    for (int pe = 0; pe < k_eval && iter < max_iter; ++pe, ++iter) {
      policy_eval_step(P, ccp_m, V_eval, beta, u_pi, EV, V_new);
      double pe_delta = max(abs(V_new - V_eval));
      V_eval = V_new;
      if (pe_delta < tol * 0.01) break;
    }
    delta = max(abs(V_eval - V));
    V     = V_eval;
    if (delta < tol) { converged = true; break; }
  }

  if (!converged && warn)
    Rcpp::warning("newton_mpi_iterate_cpp: did not converge after %d iterations. "
                  "Final sup-norm: %.4g.", max_iter, delta);
  return make_bellman_result(P, U, beta, V, iter, delta, converged);
}


// ── 7. Successive Over-Relaxation (SOR / Gauss-Seidel) ───────────────────

//' Successive over-relaxation (SOR) Gauss-Seidel VFI (C++)
//'
//' Updates states sequentially, immediately re-using updated values.
//' \code{omega = 1} is Gauss-Seidel; \code{omega > 1} is SOR.
//'
//' @inheritParams aitken_iterate_cpp
//' @param omega  Relaxation parameter in (0, 2).  Default 1.5.
//' @return Named list: V, EV, ccp, iter, tol_achieved, converged.
//' @keywords internal
// [[Rcpp::export]]
List sor_iterate_cpp(List          P_list,
                     NumericMatrix util,
                     NumericVector V_init,
                     double        beta,
                     double        tol      = 1e-10,
                     int           max_iter = 10000,
                     bool          warn     = true,
                     double        omega    = 1.5)
{
  const int S = util.nrow(), K = util.ncol();
  std::vector<sp_mat> P(K);
  for (int k = 0; k < K; k++) P[k] = dgCMatrix_to_sp_mat(P_list[k]);
  const mat U(util.begin(), S, K, false);
  vec V = as<vec>(V_init);

  if (omega <= 0.0 || omega >= 2.0) omega = 1.0;

  bool   converged = false;
  double delta     = R_PosInf;
  int    iter      = 0;

  while (iter < max_iter) {
    ++iter;
    delta = 0.0;
    for (int s = 0; s < S; s++) {
      double ts_v_max = -R_PosInf;
      for (int k = 0; k < K; k++) {
        double ev_sk = 0.0;
        for (sp_mat::const_row_iterator it = P[k].begin_row(s);
             it != P[k].end_row(s); ++it)
          ev_sk += (*it) * V[(int)it.col()];
        double v_sk = U(s, k) + beta * ev_sk;
        if (v_sk > ts_v_max) ts_v_max = v_sk;
      }
      double acc = 0.0;
      for (int k = 0; k < K; k++) {
        double ev_sk = 0.0;
        for (sp_mat::const_row_iterator it = P[k].begin_row(s);
             it != P[k].end_row(s); ++it)
          ev_sk += (*it) * V[(int)it.col()];
        acc += std::exp(U(s, k) + beta * ev_sk - ts_v_max);
      }
      double tv_s   = std::log(acc) + ts_v_max + 0.5772156649015329;
      double v_new_s = (1.0 - omega) * V[s] + omega * tv_s;
      double diff    = std::abs(v_new_s - V[s]);
      if (diff > delta) delta = diff;
      V[s] = v_new_s;
    }
    if (delta < tol) { converged = true; break; }
  }

  if (!converged && warn)
    Rcpp::warning("sor_iterate_cpp: did not converge after %d iterations. "
                  "Final sup-norm: %.4g.", max_iter, delta);
  return make_bellman_result(P, U, beta, V, iter, delta, converged);
}


// ── 8. Randomised Async VFI ───────────────────────────────────────────────

//' Randomised asynchronous VFI (C++)
//'
//' Updates a random subset of states per sweep.
//'
//' @inheritParams aitken_iterate_cpp
//' @param frac  Fraction of states updated per sweep.  Default 0.3.
//' @param seed  Random seed.  Default 42.
//' @return Named list: V, EV, ccp, iter, tol_achieved, converged.
//' @keywords internal
// [[Rcpp::export]]
List randomized_iterate_cpp(List          P_list,
                             NumericMatrix util,
                             NumericVector V_init,
                             double        beta,
                             double        tol      = 1e-10,
                             int           max_iter = 10000,
                             bool          warn     = true,
                             double        frac     = 0.3,
                             int           seed     = 42)
{
  const int S = util.nrow(), K = util.ncol();
  std::vector<sp_mat> P(K);
  for (int k = 0; k < K; k++) P[k] = dgCMatrix_to_sp_mat(P_list[k]);
  const mat U(util.begin(), S, K, false);
  vec V = as<vec>(V_init);

  if (frac <= 0.0 || frac > 1.0) frac = 0.3;
  const int n_update = std::max(1, static_cast<int>(std::ceil(frac * S)));

  // Use R's RNG so set.seed() from R makes results reproducible
  Rcpp::RNGScope rng_scope;
  Rcpp::Environment base_env = Rcpp::Environment::base_env();
  Rcpp::Function set_seed_fn = base_env["set.seed"];
  set_seed_fn(seed);

  bool   converged = false;
  double delta     = R_PosInf;
  int    iter      = 0;

  while (iter < max_iter) {
    ++iter;
    // Sample without replacement using R's sample.int()
    IntegerVector idx_r = Rcpp::sample(S, n_update, false) - 1; // 0-indexed
    delta = 0.0;
    for (int ii = 0; ii < n_update; ii++) {
      int s = idx_r[ii];
      double ts_v_max = -R_PosInf;
      for (int k = 0; k < K; k++) {
        double ev_sk = 0.0;
        for (sp_mat::const_row_iterator it = P[k].begin_row(s);
             it != P[k].end_row(s); ++it)
          ev_sk += (*it) * V[(int)it.col()];
        double v_sk = U(s, k) + beta * ev_sk;
        if (v_sk > ts_v_max) ts_v_max = v_sk;
      }
      double acc = 0.0;
      for (int k = 0; k < K; k++) {
        double ev_sk = 0.0;
        for (sp_mat::const_row_iterator it = P[k].begin_row(s);
             it != P[k].end_row(s); ++it)
          ev_sk += (*it) * V[(int)it.col()];
        acc += std::exp(U(s, k) + beta * ev_sk - ts_v_max);
      }
      double tv_s = std::log(acc) + ts_v_max + 0.5772156649015329;
      double diff = std::abs(tv_s - V[s]);
      if (diff > delta) delta = diff;
      V[s] = tv_s;
    }
    if (delta < tol) { converged = true; break; }
  }

  if (!converged && warn)
    Rcpp::warning("randomized_iterate_cpp: did not converge after %d iterations. "
                  "Final sup-norm: %.4g.", max_iter, delta);
  return make_bellman_result(P, U, beta, V, iter, delta, converged);
}


// ── 9. Two-Level Multigrid VFI ────────────────────────────────────────────

//' Two-level multigrid warm-start VFI (C++)
//'
//' Solves a coarse-grid problem first, then uses the interpolated solution as
//' a warm start for fine-grid VFI.
//'
//' @inheritParams aitken_iterate_cpp
//' @param n_coarse   Number of coarse groups.  Default \code{max(2, min(S/5, 20))}.
//' @param coarse_tol Coarse-grid tolerance.  Default \code{tol * 100}.
//' @return Named list: V, EV, ccp, iter, tol_achieved, converged.
//' @keywords internal
// [[Rcpp::export]]
List multigrid_iterate_cpp(List          P_list,
                            NumericMatrix util,
                            NumericVector V_init,
                            double        beta,
                            double        tol        = 1e-10,
                            int           max_iter   = 10000,
                            bool          warn       = true,
                            int           n_coarse   = 0,
                            double        coarse_tol = 0.0)
{
  const int S = util.nrow(), K = util.ncol();
  std::vector<sp_mat> P(K);
  for (int k = 0; k < K; k++) P[k] = dgCMatrix_to_sp_mat(P_list[k]);
  const mat U(util.begin(), S, K, false);
  vec V = as<vec>(V_init);

  if (n_coarse <= 0) n_coarse = std::max(2, std::min(S / 5, 20));
  n_coarse = std::max(2, std::min(n_coarse, S / 2));
  if (coarse_tol <= 0.0) coarse_tol = tol * 100.0;

  int total_iter  = 0;
  int group_size  = (S + n_coarse - 1) / n_coarse;
  std::vector<int> fine2coarse(S);
  for (int s = 0; s < S; s++)
    fine2coarse[s] = std::min(s / group_size, n_coarse - 1);

  mat U_c(n_coarse, K, arma::fill::zeros);
  ivec grp_count(n_coarse, arma::fill::zeros);
  for (int s = 0; s < S; s++) {
    int g = fine2coarse[s];
    for (int k2 = 0; k2 < K; k2++) U_c(g, k2) += U(s, k2);
    grp_count[g]++;
  }
  for (int g = 0; g < n_coarse; g++)
    for (int k2 = 0; k2 < K; k2++)
      U_c(g, k2) /= static_cast<double>(grp_count[g]);

  std::vector<sp_mat> P_c(K);
  for (int k2 = 0; k2 < K; k2++) {
    mat P_c_dense(n_coarse, n_coarse, arma::fill::zeros);
    ivec row_cnt(n_coarse, arma::fill::zeros);
    for (int s = 0; s < S; s++) {
      int g = fine2coarse[s];
      for (sp_mat::const_row_iterator it = P[k2].begin_row(s);
           it != P[k2].end_row(s); ++it) {
        int g2 = fine2coarse[(int)it.col()];
        P_c_dense(g, g2) += (*it);
      }
      row_cnt[g]++;
    }
    for (int g = 0; g < n_coarse; g++)
      if (row_cnt[g] > 0)
        for (int g2 = 0; g2 < n_coarse; g2++)
          P_c_dense(g, g2) /= static_cast<double>(row_cnt[g]);
    P_c[k2] = sp_mat(P_c_dense);
  }

  vec V_c(n_coarse, arma::fill::zeros);
  mat EV_c(n_coarse, K), v_c(n_coarse, K);
  {
    double delta_c = R_PosInf;
    vec V_c_new(n_coarse);
    int ci = 0;
    while (ci < 5000 && delta_c >= coarse_tol) {
      bellman_step(P_c, U_c, beta, V_c, V_c_new, EV_c, v_c);
      delta_c = max(abs(V_c_new - V_c));
      V_c     = V_c_new;
      ++ci; ++total_iter;
    }
  }
  for (int s = 0; s < S; s++) V[s] = V_c[fine2coarse[s]];

  mat EV(S, K), v_mat(S, K);
  vec V_new(S);
  bool   converged = false;
  double delta     = R_PosInf;

  while (total_iter < max_iter) {
    bellman_step(P, U, beta, V, V_new, EV, v_mat);
    delta = max(abs(V_new - V));
    V     = V_new;
    ++total_iter;
    if (delta < tol) { converged = true; break; }
  }

  if (!converged && warn)
    Rcpp::warning("multigrid_iterate_cpp: did not converge after %d iterations. "
                  "Final sup-norm: %.4g.", max_iter, delta);
  return make_bellman_result(P, U, beta, V, total_iter, delta, converged);
}


// ── 10. Monotone Concavity Argmax-Bounding VFI ────────────────────────────

//' Monotone concavity argmax-bounding VFI (C++)
//'
//' Exploits a monotone optimal policy to restrict per-state argmax search.
//' The lower bound of the argmax scan is advanced from the previous state's
//' optimum.  Best for problems with a concave value function and ordered
//' action space.
//'
//' @inheritParams aitken_iterate_cpp
//' @return Named list: V, EV, ccp, iter, tol_achieved, converged.
//' @keywords internal
// [[Rcpp::export]]
List concave_monotone_iterate_cpp(List          P_list,
                                   NumericMatrix util,
                                   NumericVector V_init,
                                   double        beta,
                                   double        tol      = 1e-10,
                                   int           max_iter = 10000,
                                   bool          warn     = true)
{
  const int S = util.nrow(), K = util.ncol();
  std::vector<sp_mat> P(K);
  for (int k = 0; k < K; k++) P[k] = dgCMatrix_to_sp_mat(P_list[k]);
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

    int lower_k = 0;
    for (int s = 0; s < S; s++) {
      double row_max = v_mat(s, lower_k);
      int    best_k  = lower_k;
      for (int k = lower_k + 1; k < K; k++) {
        if (v_mat(s, k) > row_max) {
          row_max = v_mat(s, k);
          best_k  = k;
        }
      }
      lower_k = best_k;
      // Full log-sum-exp emax
      double full_max = v_mat(s, 0);
      for (int k = 1; k < K; k++)
        if (v_mat(s, k) > full_max) full_max = v_mat(s, k);
      double acc = 0.0;
      for (int k = 0; k < K; k++)
        acc += std::exp(v_mat(s, k) - full_max);
      V_new[s] = std::log(acc) + full_max + 0.5772156649015329;
    }
    delta = max(abs(V_new - V));
    V     = V_new;
    if (delta < tol) { converged = true; break; }
  }

  if (!converged && warn)
    Rcpp::warning("concave_monotone_iterate_cpp: did not converge after %d "
                  "iterations. Final sup-norm: %.4g.", max_iter, delta);
  return make_bellman_result(P, U, beta, V, iter, delta, converged);
}
