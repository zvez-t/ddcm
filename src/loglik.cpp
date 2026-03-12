// loglik.cpp — Vectorised conditional log-likelihood for DDC models.
//
// ddcm_loglik_cpp() replaces the pure-R per-observation log-extraction used
// in nfxp_solve() and ccp_solve().
//
// Optimisation: only compute log-normaliser for states that actually appear
// in state_idx.  For large state spaces with sparse observation coverage this
// can eliminate the vast majority of log-sum-exp work.

#if defined(__GNUC__) || defined(__clang__)
#  pragma GCC optimize("O3,unroll-loops")
#  pragma GCC target("avx2,fma")
#endif

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]
#include <vector>
#include <cmath>

using namespace Rcpp;
using namespace arma;


//' Conditional log-likelihood from choice-specific values (C++/Armadillo)
//'
//' Given the S × K matrix of choice-specific values
//' \eqn{v(s, a) = u(s, a) + \beta\,E[V(s') \mid s, a]}
//' and vectors of observed (state, action) pairs, returns the scalar
//' conditional log-likelihood under logit errors:
//' \deqn{\ell = \sum_{i=1}^{N}
//'   \bigl[v(s_i, a_i) - \log \sum_a \exp v(s_i, a)\bigr]}
//'
//' Numerically stable: the log-sum-exp is computed with a per-row max shift.
//' Only rows that appear in \code{state_idx} are processed.
//'
//' @param v          Numeric matrix, S × K.  Choice-specific values.
//' @param state_idx  Integer vector (1-based), length N.  State index per obs.
//' @param action_idx Integer vector (1-based), length N.  Action index per obs.
//'
//' @return Scalar log-likelihood (double).
//' @keywords internal
// [[Rcpp::export]]
double ddcm_loglik_cpp(NumericMatrix v,
                       IntegerVector state_idx,
                       IntegerVector action_idx) {
  const int n = state_idx.size();
  const int S = v.nrow();
  const int K = v.ncol();

  mat V(v.begin(), S, K, false);   // borrow R memory, no copy

  // Mark only the states we actually need
  std::vector<bool> needed(S, false);
  std::vector<int> needed_states;
  needed_states.reserve(std::min(S, n));
  for (int i = 0; i < n; i++) {
    const int s = state_idx[i] - 1;
    if (!needed[s]) {
      needed[s] = true;
      needed_states.push_back(s);
    }
  }

  // Compute log-normaliser only for needed rows
  vec lse(S, fill::zeros);
  for (int idx = 0, n_needed = static_cast<int>(needed_states.size());
       idx < n_needed; ++idx) {
    const int s = needed_states[idx];
    double rm = V(s, 0);
    for (int a = 1; a < K; ++a) {
      if (V(s, a) > rm) rm = V(s, a);
    }
    double acc = 0.0;
    for (int a = 0; a < K; a++) acc += std::exp(V(s, a) - rm);
    lse[s] = std::log(acc) + rm;
  }

  double ll = 0.0;
  for (int i = 0; i < n; i++) {
    int s = state_idx[i]  - 1;
    int a = action_idx[i] - 1;
    ll += V(s, a) - lse[s];
  }
  return ll;
}
