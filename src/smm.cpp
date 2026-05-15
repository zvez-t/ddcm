// smm.cpp — forward simulation kernel for SMM moment evaluation.

// [[Rcpp::depends(RcppArmadillo)]]
#include "ddcm_internal.h"

using namespace Rcpp;
using namespace arma;

static inline void maybe_check_interrupt(int iter) {
  if ((iter & 31) != 0) return;
  Rcpp::checkUserInterrupt();
}

static inline int draw_from_cum_row(const arma::mat& cum, int row, double u) {
  int out = 0;
  while (out < static_cast<int>(cum.n_cols) && cum(row, out) < u) ++out;
  return out + 1;
}

static IntegerVector draw_from_rows_cpp(const IntegerVector& states,
                                        const arma::mat& cum) {
  const int n = states.size();
  IntegerVector out(n);
  for (int i = 0; i < n; ++i) {
    if ((i & 1023) == 0) maybe_check_interrupt(i);
    out[i] = draw_from_cum_row(cum, states[i] - 1, R::runif(0.0, 1.0));
  }
  return out;
}

//' Forward-simulated SMM moments from CCPs and cumulative transitions
//'
//' @param ccp Numeric matrix, S x K conditional choice probabilities.
//' @param P_cum_list List of K dense S x S cumulative transition matrices.
//' @param n_agents Number of simulated agents.
//' @param n_periods Number of periods recorded after burn-in.
//' @param burn_in Number of discarded burn-in periods.
//'
//' @return Named numeric vector of length S * K with simulated joint
//'   state-action frequencies.
//' @noRd
// [[Rcpp::export]]
NumericVector smm_forward_moments_cpp(NumericMatrix ccp,
                                      List          P_cum_list,
                                      int           n_agents = 200,
                                      int           n_periods = 200,
                                      int           burn_in = 50) {
  const int S = ccp.nrow();
  const int K = ccp.ncol();
  const int total = n_agents * n_periods;

  arma::mat CCP(ccp.begin(), S, K, false);
  arma::mat ccp_cum(S, K, fill::zeros);
  for (int s = 0; s < S; ++s) {
    double rs = accu(CCP.row(s));
    double acc = 0.0;
    for (int k = 0; k < K; ++k) {
      double prob = (rs > 0.0) ? CCP(s, k) / rs : 1.0 / static_cast<double>(K);
      acc += prob;
      ccp_cum(s, k) = acc;
    }
  }

  std::vector<arma::mat> P_cum(K);
  for (int k = 0; k < K; ++k) {
    NumericMatrix Pk_r = P_cum_list[k];
    P_cum[k] = arma::mat(Pk_r.begin(), S, S, false);
  }

  Rcpp::Function sample_int("sample.int");
  IntegerVector states = sample_int(S, n_agents, true);
  IntegerVector acts(n_agents);
  IntegerVector new_states(n_agents);
  NumericVector counts(S * K);

  for (int t = 0; t < burn_in; ++t) {
    maybe_check_interrupt(t);
    acts = draw_from_rows_cpp(states, ccp_cum);
    for (int k = 1; k <= K; ++k) {
      std::vector<int> idx;
      idx.reserve(n_agents);
      for (int i = 0; i < n_agents; ++i) if (acts[i] == k) idx.push_back(i);
      if (idx.empty()) continue;
      IntegerVector sub_states(idx.size());
      for (std::size_t j = 0; j < idx.size(); ++j) sub_states[j] = states[idx[j]];
      IntegerVector draws = draw_from_rows_cpp(sub_states, P_cum[k - 1]);
      for (std::size_t j = 0; j < idx.size(); ++j) new_states[idx[j]] = draws[j];
    }
    states = clone(new_states);
  }

  for (int t = 0; t < n_periods; ++t) {
    maybe_check_interrupt(burn_in + t);
    acts = draw_from_rows_cpp(states, ccp_cum);
    for (int i = 0; i < n_agents; ++i) {
      if ((i & 1023) == 0) maybe_check_interrupt(i);
      counts[states[i] - 1 + S * (acts[i] - 1)] += 1.0;
    }
    for (int k = 1; k <= K; ++k) {
      std::vector<int> idx;
      idx.reserve(n_agents);
      for (int i = 0; i < n_agents; ++i) if (acts[i] == k) idx.push_back(i);
      if (idx.empty()) continue;
      IntegerVector sub_states(idx.size());
      for (std::size_t j = 0; j < idx.size(); ++j) sub_states[j] = states[idx[j]];
      IntegerVector draws = draw_from_rows_cpp(sub_states, P_cum[k - 1]);
      for (std::size_t j = 0; j < idx.size(); ++j) new_states[idx[j]] = draws[j];
    }
    states = clone(new_states);
  }

  counts = counts / static_cast<double>(total);
  CharacterVector nm(S * K);
  int pos = 0;
  for (int k = 1; k <= K; ++k) {
    for (int s = 1; s <= S; ++s) {
      nm[pos++] = "s" + std::to_string(s) + "_a" + std::to_string(k);
    }
  }
  counts.attr("names") = nm;
  return counts;
}