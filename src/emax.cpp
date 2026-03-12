// emax.cpp — Standalone Emax / social-surplus functions (C++/Armadillo).
//
// Per-TU optimisation pragmas (CRAN-safe — no Makevars changes needed).
#if defined(__GNUC__) || defined(__clang__)
#  pragma GCC optimize("O3,unroll-loops")
#  pragma GCC target("avx2,fma")
#endif
//
// emax_ev1_cpp():    Type I extreme-value (logit) errors.  This is the same
//                    computation performed inside bellman_iterate_cpp() and is
//                    exposed here so that Extension 4 (generalised errors) and
//                    Extension 5 (non-separable errors) can call it without
//                    depending on the full Bellman module.
//
// emax_normal_cpp(): Placeholder for normal-error Emax (Extension 4).
//                    Currently falls back to the EV1 approximation and emits
//                    a warning so users know the proper implementation is
//                    pending.

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;


//' Emax under Type I extreme-value (logit) errors — C++/Armadillo
//'
//' Computes the integrated expected maximum utility (social surplus function)
//' for each state row:
//' \deqn{\text{Emax}(s) = \log \sum_{a=1}^{K} \exp v(s, a) + \gamma}
//' where \eqn{\gamma \approx 0.5772} is the Euler–Mascheroni constant.
//' Uses the log-sum-exp trick for numerical stability.
//'
//' This is the C++ counterpart to [emax_logsum()].  It is called by
//' [bellman_operator()] when `engine = "cpp"` and is exposed as a standalone
//' function for Extension 4 (generalised error distributions).
//'
//' @param v Numeric matrix, S rows × K columns.  Choice-specific values
//'   \eqn{v(s, a) = u(s, a) + \beta\,E[V(s') \mid s, a]}.
//'
//' @return Numeric vector of length S.
//' @keywords internal
// [[Rcpp::export]]
NumericVector emax_ev1_cpp(NumericMatrix v) {
  mat V(v.begin(), v.nrow(), v.ncol(), false);
  vec rm = max(V, 1);
  vec out = log(sum(exp(V.each_col() - rm), 1)) + rm + 0.5772156649015329;
  return NumericVector(out.begin(), out.end());
}


//' Emax under normal errors — Extension 4 placeholder
//'
//' @description
//' **Placeholder** — currently uses the Type I EV (logit) Emax as an
//' approximation.  Extension 4 (Generalised error distribution) will replace
//' this with a proper Gauss-Hermite quadrature or GHK simulator.
//'
//' @param v     Numeric matrix, S × K.  Choice-specific values.
//' @param sigma Standard deviation of the normal shock.  Default `1.0`.
//'
//' @return Numeric vector of length S.
//' @keywords internal
// [[Rcpp::export]]
NumericVector emax_normal_cpp(NumericMatrix v, double sigma = 1.0) {
  Rcpp::warning(
    "emax_normal_cpp: placeholder (uses EV1 Emax). "
    "Proper normal-error Emax requires Extension 4 (generalised error "
    "distributions)."
  );
  (void) sigma;   // suppress unused-parameter warning until Extension 4

  mat V(v.begin(), v.nrow(), v.ncol(), false);
  vec rm = max(V, 1);
  vec out = log(sum(exp(V.each_col() - rm), 1)) + rm + 0.5772156649015329;
  return NumericVector(out.begin(), out.end());
}
