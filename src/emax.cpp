// emax.cpp — Standalone Emax / social-surplus functions (C++/Armadillo).
//
// emax_ev1_cpp():     Type I extreme-value (logit) errors — analytic.
// emax_normal_cpp():  Normal-error Emax via Monte Carlo simulation (Ext. 4).
// emax_mc_cpp():      General Monte Carlo Emax from user-supplied draws.
// ccp_normal_cpp():   Monte Carlo CCPs for normal errors (Ext. 4).

// [[Rcpp::depends(RcppArmadillo)]]
#include "ddcm_internal.h"
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;
using namespace arma;


static inline void maybe_check_interrupt(int iter) {
  if ((iter & 63) != 0) return;
#ifdef _OPENMP
  if (omp_in_parallel()) return;
#endif
  Rcpp::checkUserInterrupt();
}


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
//' @noRd
// [[Rcpp::export]]
NumericVector emax_ev1_cpp(NumericMatrix v) {
  mat V(v.begin(), v.nrow(), v.ncol(), false);
  vec rm = max(V, 1);
  vec out = log(sum(exp(V.each_col() - rm), 1)) + rm + EULER_MASCHERONI;
  return NumericVector(out.begin(), out.end());
}


//' Emax under normal errors — Monte Carlo simulation
//'
//' Estimates the integrated expected maximum utility for iid Normal(0, sigma^2)
//' private information shocks via crude Monte Carlo:
//' \deqn{\text{Emax}(s) \approx \frac{1}{R} \sum_{r=1}^{R}
//'         \max_{a=1}^{K}\!\bigl[v(s,a) + \varepsilon_a^{(r)}\bigr]}
//' where \eqn{\varepsilon^{(r)} \sim \mathcal{N}(0, \sigma^2 I_K)}.
//'
//' The draw matrix (R × K) is generated once with a fixed Armadillo seed so
//' repeated calls at the same `seed` return identical results.  Antithetic
//' variates (first R/2 rows plus their negatives) halve the MC variance.
//'
//' @param v     Numeric matrix, S × K.  Choice-specific values.
//' @param R     Number of Monte Carlo draws.  Default `500`.
//' @param sigma Standard deviation of the normal shock.  Default `1.0`.
//' @param seed  Integer random seed (set via R's `set.seed()` before the call).
//'   The value is forwarded to `set.seed()` internally when non-negative;
//'   pass `seed = -1L` to leave R's current RNG state untouched.
//'
//' @return Numeric vector of length S.
//' @noRd
// [[Rcpp::export]]
NumericVector emax_normal_cpp(NumericMatrix v,
                               int    R     = 500,
                               double sigma = 1.0,
                               int    seed  = 42) {
  // Set R's RNG seed so draws are reproducible across calls.
  if (seed >= 0) { Rcpp::Function set_seed("set.seed"); set_seed(seed); }

  int S = v.nrow(), K = v.ncol();
  arma::mat V(v.begin(), S, K, false);

  // Antithetic variates: generate R/2 base draws, then append their negatives.
  int R_half = R / 2;
  int R_use  = R_half * 2;   // ensure even
  // Use R's rnorm() so that set.seed() controls reproducibility.
  Rcpp::NumericVector rv = Rcpp::rnorm(R_half * K, 0.0, sigma);
  arma::mat eps_base(rv.begin(), R_half, K);
  arma::mat eps = arma::join_cols(eps_base, -eps_base);

  // RNG is pre-generated on the main thread above; the state loop has
  // no RNG calls and is safe for OpenMP parallelism.
  arma::vec out(S);
#ifdef _OPENMP
  const int block = 64;
#else
  const int block = S;
#endif
  for (int lo = 0; lo < S; lo += block) {
    maybe_check_interrupt(lo);
    int hi = std::min(lo + block, S);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int s = lo; s < hi; ++s) {
      arma::rowvec vs = V.row(s);   // 1 × K  (values for state s)
      double acc = 0.0;
      for (int r = 0; r < R_use; ++r) {
        acc += arma::max(vs + eps.row(r));
      }
      out(s) = acc / static_cast<double>(R_use);
    }
  }
  return NumericVector(out.begin(), out.end());
}


//' Emax via general Monte Carlo from user-supplied draws
//'
//' For each state row computes the average of the row-wise maximum of
//' `v[s, ] + draws[r, ]` over all R rows of `draws`.  The caller is
//' responsible for pre-generating the draw matrix (e.g. quasi-MC,
//' antithetic variates, or importance sampling).
//'
//' @param v      Numeric matrix, S × K.  Choice-specific values.
//' @param draws  Numeric matrix, R × K.  One row of shock realisations per
//'   draw; columns correspond to actions.
//'
//' @return Numeric vector of length S.
//' @noRd
// [[Rcpp::export]]
NumericVector emax_mc_cpp(NumericMatrix v, NumericMatrix draws) {
  int S = v.nrow(), K = v.ncol(), R = draws.nrow();
  if (draws.ncol() != K) {
    Rcpp::stop("`draws` must have the same number of columns as `v` (K = %d).", K);
  }
  arma::mat V(v.begin(), S, K, false);
  arma::mat D(draws.begin(), R, K, false);

  // Draw matrix pre-supplied by caller — no RNG inside loop; OMP-safe.
  arma::vec out(S);
#ifdef _OPENMP
  const int block = 64;
#else
  const int block = S;
#endif
  for (int lo = 0; lo < S; lo += block) {
    maybe_check_interrupt(lo);
    int hi = std::min(lo + block, S);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int s = lo; s < hi; ++s) {
      arma::rowvec vs = V.row(s);
      double acc = 0.0;
      for (int r = 0; r < R; ++r) {
        acc += arma::max(vs + D.row(r));
      }
      out(s) = acc / static_cast<double>(R);
    }
  }
  return NumericVector(out.begin(), out.end());
}


//' Conditional choice probabilities under normal errors — Monte Carlo
//'
//' For each state s and action a estimates
//' \eqn{P(a \mid s) \approx \frac{1}{R}\sum_{r=1}^{R}
//'       \mathbf{1}\!\bigl[a = \arg\max_k v(s,k) + \varepsilon_k^{(r)}\bigr]}
//' with \eqn{\varepsilon^{(r)} \sim \mathcal{N}(0,\sigma^2 I_K)}.
//' Antithetic variates are used to reduce Monte Carlo variance.
//'
//' @param v     Numeric matrix, S × K.  Choice-specific values.
//' @param R     Number of Monte Carlo draws.  Default `500`.
//' @param sigma Standard deviation of the normal shock.  Default `1.0`.
//' @param seed  Integer random seed.  Default `42`.
//'
//' @return Numeric matrix, S × K, row-stochastic (rows sum to 1).
//' @noRd
// [[Rcpp::export]]
NumericMatrix ccp_normal_cpp(NumericMatrix v,
                              int    R     = 500,
                              double sigma = 1.0,
                              int    seed  = 42) {
  if (seed >= 0) { Rcpp::Function set_seed("set.seed"); set_seed(seed); }

  int S = v.nrow(), K = v.ncol();
  arma::mat V(v.begin(), S, K, false);

  int R_half = R / 2;
  int R_use  = R_half * 2;
  Rcpp::NumericVector rv = Rcpp::rnorm(R_half * K, 0.0, sigma);
  arma::mat eps_base(rv.begin(), R_half, K);
  arma::mat eps = arma::join_cols(eps_base, -eps_base);

  // eps pre-generated on main thread; state loop has no RNG calls — OMP-safe.
  arma::mat out(S, K, arma::fill::zeros);
#ifdef _OPENMP
  const int block = 64;
#else
  const int block = S;
#endif
  for (int lo = 0; lo < S; lo += block) {
    maybe_check_interrupt(lo);
    int hi = std::min(lo + block, S);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int s = lo; s < hi; ++s) {
      arma::rowvec vs = V.row(s);
      for (int r = 0; r < R_use; ++r) {
        arma::uword best = (vs + eps.row(r)).index_max();
        out(s, best) += 1.0;
      }
      out.row(s) /= static_cast<double>(R_use);
    }
  }

  NumericMatrix result(S, K);
  for (int s = 0; s < S; ++s) {
    maybe_check_interrupt(s);
    for (int k = 0; k < K; ++k)
      result(s, k) = out(s, k);
  }
  return result;
}

