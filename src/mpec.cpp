// mpec.cpp — MPEC (Su & Judd 2012) hot-path functions.
//
// Provides:
//   mpec_bellman_residual_cpp()  — Bellman residual V - T(V; theta)
//                                  using pre-converted dense transition matrices.
//   mpec_loglik_grad_V_cpp()     — analytical gradient of the log-likelihood
//                                  with respect to V (d ell / d V[s']).
//
// Design notes:
//   * Both functions accept dense numeric matrices for the transition
//     probabilities.  The R caller pre-converts the sparse dgCMatrix objects
//     once before the optimisation loop so the conversion overhead is paid
//     exactly once, not on every constraint or gradient evaluation.
//   * mpec_bellman_residual_cpp: O(S * K) per call.
//   * mpec_loglik_grad_V_cpp:    O(S * K + N) per call.

#if defined(__GNUC__) || defined(__clang__)
#  pragma GCC optimize("O3,unroll-loops")
#  pragma GCC target("avx2,fma")
#endif

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]
#include <cmath>

using namespace Rcpp;
using namespace arma;


// ── Internal helpers ──────────────────────────────────────────────────────────

// Row-wise log-sum-exp + Euler-Mascheroni constant.
// v: S x K.  Writes the length-S result into out.
static inline void emax_ev1_mpec(const mat& v, vec& out) {
  const uword S = v.n_rows;
  const uword K = v.n_cols;
  out.set_size(S);
  for (uword s = 0; s < S; ++s) {
    double rm = v(s, 0);
    for (uword k = 1; k < K; ++k) if (v(s, k) > rm) rm = v(s, k);
    double acc = 0.0;
    for (uword k = 0; k < K; ++k) acc += std::exp(v(s, k) - rm);
    out[s] = std::log(acc) + rm + 0.5772156649015329;
  }
}

// Row-wise softmax.  v: S x K.  Returns S x K CCP matrix.
static inline mat softmax_rows_mpec(const mat& v) {
  const uword S = v.n_rows;
  const uword K = v.n_cols;
  mat ccp(S, K);
  for (uword s = 0; s < S; ++s) {
    double rm = v(s, 0);
    for (uword k = 1; k < K; ++k) if (v(s, k) > rm) rm = v(s, k);
    double acc = 0.0;
    for (uword k = 0; k < K; ++k) acc += std::exp(v(s, k) - rm);
    for (uword k = 0; k < K; ++k) ccp(s, k) = std::exp(v(s, k) - rm) / acc;
  }
  return ccp;
}


// ── Exported functions ────────────────────────────────────────────────────────

//' Bellman residual for MPEC (C++/Armadillo, dense transitions)
//'
//' Computes the Bellman operator residual \eqn{r(V,\theta) = V - \mathcal{T}(V;\theta)},
//' where
//' \deqn{\mathcal{T}(V;\theta)(s) =
//'   \log \sum_a \exp\!\bigl[u_a(s;\theta) + \beta \sum_{s'} P_a(s,s')\,V(s')\bigr]
//'   + \gamma}
//'
//' The function accepts **dense** transition matrices (as an R `list` of
//' `matrix` objects) because the MPEC solver pre-converts the sparse
//' `dgCMatrix` objects once before the optimisation loop.
//'
//' @param V_r    Numeric vector of length S.  Current value function.
//' @param util_r Numeric matrix, S × K.  Per-period utilities at the current
//'   parameter vector.
//' @param P_list R `list` of K dense numeric matrices, each S × S.  Transition
//'   probability matrices (pre-converted from \code{dgCMatrix}).
//' @param beta   Numeric scalar.  Discount factor in \eqn{[0, 1)}.
//'
//' @return Numeric vector of length S — the Bellman residual
//'   \eqn{V - \mathcal{T}(V;\theta)}.
//' @keywords internal
// [[Rcpp::export]]
NumericVector mpec_bellman_residual_cpp(NumericVector V_r,
                                        NumericMatrix util_r,
                                        List          P_list,
                                        double        beta) {
  const int S = V_r.size();
  const int K = util_r.ncol();

  vec V(V_r.begin(), S, false);          // borrow R memory, no copy
  mat U(util_r.begin(), S, K, false);

  // EV(s, a) = sum_{s'} P_a(s, s') V(s')
  mat EV(S, K, fill::zeros);
  for (int a = 0; a < K; ++a) {
    NumericMatrix Pa_r = P_list[a];
    mat Pa(Pa_r.begin(), S, S, false);   // borrow
    EV.col(a) = Pa * V;
  }

  mat v = U + beta * EV;

  vec emax(S);
  emax_ev1_mpec(v, emax);

  vec resid = V - emax;
  return NumericVector(resid.begin(), resid.end());
}


//' Analytical gradient of the log-likelihood with respect to V (MPEC)
//'
//' Computes
//' \deqn{\frac{\partial \ell}{\partial V(s')} =
//'   \beta \sum_a P_a(\cdot, s')^\top \cdot \text{score}(\cdot, a)}
//' where
//' \deqn{\text{score}(s, a) = C(s, a) - N(s)\,\hat P(a \mid s)}
//' and \eqn{C(s,a)} is the count of observations with state \eqn{s} and action
//' \eqn{a}, \eqn{N(s)} is the total count in state \eqn{s}, and
//' \eqn{\hat P(a \mid s)} is the logit CCP implied by the current choice-specific
//' value matrix \code{v}.
//'
//' This analytical gradient is used in the MPEC objective (as the V-component
//' of the gradient of \eqn{-\ell}) to avoid one extra round of finite-difference
//' evaluations for the V block.
//'
//' @param v_r        Numeric matrix, S × K.  Choice-specific values
//'   \eqn{v(s, a) = u(s, a) + \beta E[V(s') \mid s, a]}.
//' @param P_list     R `list` of K dense numeric matrices (S × S each).
//' @param obs_state  Integer vector (1-based), length N.  Observed state indices.
//' @param obs_action Integer vector (1-based), length N.  Observed action indices.
//' @param beta       Numeric scalar.  Discount factor.
//'
//' @return Numeric vector of length S — the analytical gradient
//'   \eqn{\partial \ell / \partial V}.
//' @keywords internal
// [[Rcpp::export]]
NumericVector mpec_loglik_grad_V_cpp(NumericMatrix v_r,
                                     List          P_list,
                                     IntegerVector obs_state,
                                     IntegerVector obs_action,
                                     double        beta) {
  const int S = v_r.nrow();
  const int K = v_r.ncol();
  const int N = obs_state.size();

  mat v(v_r.begin(), S, K, false);

  // CCP via softmax rows
  mat ccp = softmax_rows_mpec(v);

  // Count tables
  mat obs_count(S, K, fill::zeros);
  vec n_state(S, fill::zeros);
  for (int i = 0; i < N; ++i) {
    int s = obs_state[i] - 1;
    int a = obs_action[i] - 1;
    obs_count(s, a) += 1.0;
    n_state[s]      += 1.0;
  }

  // score(s, a) = C(s, a) - N(s) * CCP(a|s)
  mat score(S, K);
  for (int s = 0; s < S; ++s)
    for (int a = 0; a < K; ++a)
      score(s, a) = obs_count(s, a) - n_state[s] * ccp(s, a);

  // grad_V[s'] = beta * sum_a  P_a(:, s')^T * score(:, a)
  //            = beta * sum_a  (P_a^T * score_col_a)[s']
  vec grad_V(S, fill::zeros);
  for (int a = 0; a < K; ++a) {
    NumericMatrix Pa_r = P_list[a];
    mat Pa(Pa_r.begin(), S, S, false);
    grad_V += beta * Pa.t() * score.col(a);
  }

  return NumericVector(grad_V.begin(), grad_V.end());
}
