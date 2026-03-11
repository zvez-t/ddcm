// loglik.cpp — Vectorised conditional log-likelihood for DDC models.
//
// ddcm_loglik_cpp() replaces the pure-R per-observation log-extraction used
// in nfxp_solve() and ccp_solve().  Operating on the raw S × K matrix of
// choice-specific values v(s, a) rather than on an already-formed CCP matrix
// saves one S × K allocation and one softmax pass per likelihood evaluation.

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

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
  int n = state_idx.size();

  // Borrow R memory for the value matrix — read-only, no copy
  mat V(v.begin(), v.nrow(), v.ncol(), false);

  // Pre-compute row-wise log-normaliser log(Σ_a exp(v(s, a))) for all states
  vec rm  = max(V, 1);                 // row-wise max  S × 1
  mat vs  = exp(V.each_col() - rm);   // numerically shifted exponentials
  vec lse = log(sum(vs, 1)) + rm;     // log-sum-exp per state  S × 1

  double ll = 0.0;
  for (int i = 0; i < n; i++) {
    int s = state_idx[i]  - 1;   // convert from 1-based to 0-based
    int a = action_idx[i] - 1;
    ll += V(s, a) - lse[s];       // log P(a | s) = v(s,a) − log Σ_a exp(v)
  }
  return ll;
}
