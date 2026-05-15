// hmm_filter.cpp — Fast C++/Armadillo HMM forward-backward and Viterbi.
//
// Extension 5b — Latent-State HMM Filtering.
//
// Provides:
//   hmm_forward_cpp()       — forward algorithm for one agent sequence
//   hmm_backward_cpp()      — backward algorithm for one agent sequence
//   hmm_smooth_cpp()        — combined forward-backward smoother
//   hmm_viterbi_cpp()       — Viterbi MAP state sequence
//   hmm_panel_loglik_cpp()  — total log-likelihood for a panel (fast path)
//
// All algorithms use linear-space computation with per-step rescaling for
// numerical stability.  The rescaling trick replaces the usual log-space
// computation: at each step the alpha (or beta) vector is divided by its sum,
// and the log of the sum is added to the running log-likelihood accumulator.
// This avoids underflow while keeping the inner arithmetic in probability
// space (fast BLAS matrix-vector multiplies rather than log-sum-exp loops).
//
// Notation (T periods, S true states, S_obs observed states, K actions):
//
//   emit(s, y)  — P(observed_state = y | true_state = s)   [S x S_obs]
//   ccp(s, a)   — P(action = a | true_state = s; theta)    [S x K]
//   P_list[[k]] — P(true s' | true s, action k)            [S x S] sparse
//   init(s)     — P(true_state_1 = s)                      [S]
//   obs_seq[t]  — 0-indexed observed state at period t
//   act_seq[t]  — 0-indexed action at period t
//
// Forward variable:  alpha_t(s) = P(obs_1, act_1, ..., obs_t, act_t, s_t = s)
// Backward variable: beta_t(s)  = P(obs_{t+1}, act_{t+1}, ..., obs_T, act_T | s_t = s)
//
// Forward recursion (0-indexed t from 1 to T-1):
//   pred(s') = sum_s P[act[t-1]][s, s'] * alpha_{t-1}(s)   -- transition
//   alpha_t(s') = pred(s') * emit(s', obs[t]) * ccp(s', act[t])
//   c_t = sum_s alpha_t(s);  alpha_t /= c_t;  loglik += log(c_t)
//
// Backward recursion (t from T-2 down to 0):
//   kern(s') = emit(s', obs[t+1]) * ccp(s', act[t+1]) * beta_{t+1}(s')
//   beta_t(s) = sum_s' P[act[t]][s, s'] * kern(s')
//   d_t = sum_s beta_t(s);  beta_t /= d_t   [scaling optional but symmetric]
//
// Smoother:  gamma_t(s) proportional to alpha_t(s) * beta_t(s)  [both scaled]
//
// Viterbi (log-space, in terms of log_ccp, log_emit, log_init):
//   delta_t(s') = max_s [delta_{t-1}(s) + log P[act[t-1]][s,s']]
//                       + log_emit(s', obs[t]) + log_ccp(s', act[t])
//   psi_t(s')   = argmax_s [delta_{t-1}(s) + log P[act[t-1]][s,s']]

// [[Rcpp::depends(RcppArmadillo)]]
#include "ddcm_internal.h"
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;
using namespace arma;

struct HmmTransitionCache {
  std::vector<mat> dense;
  std::vector<mat> log_dense;
};

static inline void maybe_check_interrupt(int iter) {
  if ((iter & 63) != 0) return;
#ifdef _OPENMP
  if (omp_in_parallel()) return;
#endif
  Rcpp::checkUserInterrupt();
}

static std::vector<mat> hmm_list_to_dense(List P_list) {
  const int K = P_list.size();
  std::vector<mat> P_dense(K);
  for (int k = 0; k < K; ++k) {
    maybe_check_interrupt(k);
    P_dense[k] = dgCMatrix_to_dense(P_list[k]);
  }
  return P_dense;
}

static std::vector<mat> hmm_dense_to_log(const std::vector<mat>& P_dense) {
  const double NEG_INF = -1e300;
  std::vector<mat> logP(P_dense.size());
  for (std::size_t k = 0; k < P_dense.size(); ++k) {
    mat d = P_dense[k];
    for (uword i = 0; i < d.n_elem; ++i)
      d(i) = (d(i) > 0.0) ? std::log(d(i)) : NEG_INF;
    logP[k] = d;
  }
  return logP;
}

//' Convert HMM transitions to cached dense and log-dense matrices
//'
//' @param P_list R list of K dgCMatrix sparse S x S transition matrices.
//' @return External pointer wrapping dense and log-dense transition matrices.
//' @noRd
// [[Rcpp::export]]
SEXP pack_hmm_transitions_cpp(List P_list) {
  HmmTransitionCache* cache = new HmmTransitionCache();
  cache->dense = hmm_list_to_dense(P_list);
  cache->log_dense = hmm_dense_to_log(cache->dense);
  Rcpp::XPtr<HmmTransitionCache> ptr(cache, true);
  return ptr;
}

// Run the forward algorithm for a single (obs, act) sequence.
// Returns the normalized alpha matrix (S x T) and total log-likelihood.
// P_list_dense: K-element vector of S x S dense transition matrices
//               (NOT transposed; P[k](s, s') = P(s' | s, action k))
// emit: S x S_obs emission matrix
// ccp:  S x K CCP matrix
// init: S-vector initial state distribution
static inline double forward_single(
    const IntegerVector&       obs_seq,
    const IntegerVector&       act_seq,
    const std::vector<mat>&    P_dense,
    const mat&                 emit,
    const mat&                 ccp,
    const vec&                 init,
    mat&                       alpha_out   // filled in-place, S x T
) {
  const int S = (int) emit.n_rows;
  const int T = obs_seq.size();
  alpha_out.set_size(S, T);

  double loglik = 0.0;

  // Initialise: alpha_0(s) = init(s) * emit(s, obs[0]) * ccp(s, act[0])
  int y0 = obs_seq[0], a0 = act_seq[0];
  vec alpha(S);
  for (int s = 0; s < S; ++s)
    alpha(s) = init(s) * emit(s, y0) * ccp(s, a0);

  double c = accu(alpha);
  if (c < 1e-300) { c = 1e-300; }   // guard against total failure
  loglik += std::log(c);
  alpha /= c;
  alpha_out.col(0) = alpha;

  // Recursion: t = 1 ... T-1
  vec pred(S);
  for (int t = 1; t < T; ++t) {
    maybe_check_interrupt(t);
    int a_prev = act_seq[t - 1];
    int yt     = obs_seq[t];
    int at     = act_seq[t];

    // Predicted distribution after transition from t-1 under action a_prev
    // pred(s') = sum_s P[a_prev](s, s') * alpha(s)
    //          = (P[a_prev]^T * alpha)[s']
    pred = P_dense[a_prev].t() * alpha;

    // Update: multiply by emission and CCP at time t
    for (int s2 = 0; s2 < S; ++s2)
      alpha(s2) = pred(s2) * emit(s2, yt) * ccp(s2, at);

    c = accu(alpha);
    if (c < 1e-300) { c = 1e-300; }
    loglik += std::log(c);
    alpha /= c;
    alpha_out.col(t) = alpha;
  }

  return loglik;
}

// Run the backward algorithm for a single sequence.
// Returns the normalized beta matrix (S x T).
static inline void backward_single(
    const IntegerVector&       obs_seq,
    const IntegerVector&       act_seq,
    const std::vector<mat>&    P_dense,
    const mat&                 emit,
    const mat&                 ccp,
    mat&                       beta_out    // S x T, filled in-place
) {
  const int S = (int) emit.n_rows;
  const int T = obs_seq.size();
  beta_out.set_size(S, T);

  // Initialise: beta_{T-1} = all ones
  vec beta(S, fill::ones);
  beta_out.col(T - 1) = beta;

  // Backward recursion: t = T-2 down to 0
  vec kern(S), beta_new(S);
  for (int t = T - 2; t >= 0; --t) {
    maybe_check_interrupt(T - 2 - t);
    int at    = act_seq[t];
    int yt1   = obs_seq[t + 1];
    int at1   = act_seq[t + 1];

    // kernel(s') = emit(s', obs[t+1]) * ccp(s', act[t+1]) * beta_{t+1}(s')
    for (int s2 = 0; s2 < S; ++s2)
      kern(s2) = emit(s2, yt1) * ccp(s2, at1) * beta(s2);

    // beta_t(s) = sum_s' P[at](s, s') * kern(s')
    // (NOT transposed: P[at](s, s') summed over s')
    beta_new = P_dense[at] * kern;

    double d = accu(beta_new);
    if (d < 1e-300) d = 1e-300;
    beta_new /= d;
    beta = beta_new;
    beta_out.col(t) = beta;
  }
}


// ── Exported: panel log-likelihood (fast NFXP inner-loop path) ───────────────

//' Total HMM log-likelihood for a panel of agent sequences
//'
//' Runs the scaled forward algorithm for every agent in the panel and
//' accumulates the log-likelihood.  This is the performance-critical path
//' called thousands of times during NFXP optimisation.
//'
//' @param obs_list  List of integer vectors — observed state ids (0-indexed)
//'   for each agent.
//' @param act_list  List of integer vectors — action ids (0-indexed) for each
//'   agent.  Must have the same length and per-element length as `obs_list`.
//' @param ccp       Numeric matrix, S × K.  Conditional choice probabilities.
//' @param P_list    R list of K dgCMatrix sparse S × S transition matrices.
//'   Element \code{P_list[[k]]} is the transition matrix under action k.
//' @param emit      Numeric matrix, S × S_obs.  Emission probability matrix:
//'   \code{emit[s, y]} = P(observe y | true state s).  Row-stochastic.
//' @param init      Numeric vector, length S.  Initial state distribution.
//'
//' @return Scalar double — total log-likelihood across all agents.
//' @noRd
// [[Rcpp::export]]
double hmm_panel_loglik_cpp(
    List             obs_list,
    List             act_list,
    NumericMatrix    ccp,
    List             P_list,
    NumericMatrix    emit,
    NumericVector    init,
    SEXP             prebuilt = R_NilValue)
{
  const int S = ccp.nrow();

  std::vector<mat> P_dense_owned;
  const std::vector<mat>* P_dense_ptr = nullptr;
  if (prebuilt != R_NilValue) {
    Rcpp::XPtr<HmmTransitionCache> cache(prebuilt);
    P_dense_ptr = &cache->dense;
  } else {
    P_dense_owned = hmm_list_to_dense(P_list);
    P_dense_ptr = &P_dense_owned;
  }
  const std::vector<mat>& P_dense = *P_dense_ptr;

  // Wrap R matrices in arma objects (no copy)
  const mat Emit(emit.begin(), emit.nrow(), emit.ncol(), false);
  const mat Ccp(ccp.begin(), S, ccp.ncol(), false);
  const vec Init(init.begin(), S, false);

  const int N = obs_list.size();

  // Pre-extract all sequences on the main thread before the OMP region.
  // Rcpp List::operator[] touches the R protect stack and must not be called
  // from OMP worker threads.
  std::vector<IntegerVector> obs_vecs(N), act_vecs(N);
  for (int i = 0; i < N; ++i) {
    maybe_check_interrupt(i);
    obs_vecs[i] = obs_list[i];
    act_vecs[i] = act_list[i];
  }

  double total_ll = 0.0;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:total_ll)
#endif
  for (int i = 0; i < N; ++i) {
    if (obs_vecs[i].size() == 0) continue;
    // alpha_dummy is declared inside the loop so each OMP thread gets its own
    // private allocation — required for thread safety.
    mat alpha_dummy;
    total_ll += forward_single(obs_vecs[i], act_vecs[i], P_dense, Emit, Ccp, Init, alpha_dummy);
  }

  return total_ll;
}


// ── Exported: forward algorithm for one sequence ──────────────────────────────

//' HMM forward algorithm for a single agent sequence
//'
//' Runs the scaled forward algorithm and returns both the normalised forward
//' variables (for smoothing) and the sequence log-likelihood.
//'
//' @param obs_seq  Integer vector, length T.  0-indexed observed state ids.
//' @param act_seq  Integer vector, length T.  0-indexed action ids.
//' @param ccp      Numeric matrix, S × K.  Conditional choice probabilities.
//' @param P_list   List of K dgCMatrix sparse S × S matrices.
//' @param emit     Numeric matrix, S × S_obs.  Emission probabilities.
//' @param init     Numeric vector, length S.  Initial state distribution.
//'
//' @return Named list: \describe{
//'   \item{`alpha`}{Numeric matrix S × T — normalised forward variables.}
//'   \item{`loglik`}{Scalar double — log-likelihood of the sequence.}
//' }
//' @noRd
// [[Rcpp::export]]
List hmm_forward_cpp(
    IntegerVector obs_seq,
    IntegerVector act_seq,
    NumericMatrix ccp,
    List          P_list,
    NumericMatrix emit,
    NumericVector init,
    SEXP          prebuilt = R_NilValue)
{
  const int S = ccp.nrow();

  std::vector<mat> P_dense_owned;
  const std::vector<mat>* P_dense_ptr = nullptr;
  if (prebuilt != R_NilValue) {
    Rcpp::XPtr<HmmTransitionCache> cache(prebuilt);
    P_dense_ptr = &cache->dense;
  } else {
    P_dense_owned = hmm_list_to_dense(P_list);
    P_dense_ptr = &P_dense_owned;
  }
  const std::vector<mat>& P_dense = *P_dense_ptr;

  const mat Emit(emit.begin(), emit.nrow(), emit.ncol(), false);
  const mat Ccp(ccp.begin(), S, ccp.ncol(), false);
  const vec Init(init.begin(), S, false);

  mat alpha_mat;
  double ll = forward_single(obs_seq, act_seq, P_dense, Emit, Ccp, Init, alpha_mat);

  NumericMatrix out(alpha_mat.n_rows, alpha_mat.n_cols);
  for (uword c = 0; c < alpha_mat.n_cols; ++c) {
    maybe_check_interrupt(static_cast<int>(c));
    for (uword r = 0; r < alpha_mat.n_rows; ++r)
      out(r, c) = alpha_mat(r, c);
  }

  return List::create(_["alpha"] = out, _["loglik"] = ll);
}


// ── Exported: backward algorithm for one sequence ────────────────────────────

//' HMM backward algorithm for a single agent sequence
//'
//' Runs the scaled backward algorithm, returning the normalised backward
//' variables needed for the forward-backward smoother.
//'
//' @param obs_seq  Integer vector, length T.  0-indexed observed state ids.
//' @param act_seq  Integer vector, length T.  0-indexed action ids.
//' @param ccp      Numeric matrix, S × K.  Conditional choice probabilities.
//' @param P_list   List of K dgCMatrix sparse S × S matrices.
//' @param emit     Numeric matrix, S × S_obs.  Emission probabilities.
//'
//' @return Numeric matrix S × T — normalised backward variables.
//' @noRd
// [[Rcpp::export]]
NumericMatrix hmm_backward_cpp(
    IntegerVector obs_seq,
    IntegerVector act_seq,
    NumericMatrix ccp,
    List          P_list,
    NumericMatrix emit,
    SEXP          prebuilt = R_NilValue)
{
  const int S = ccp.nrow();

  std::vector<mat> P_dense_owned;
  const std::vector<mat>* P_dense_ptr = nullptr;
  if (prebuilt != R_NilValue) {
    Rcpp::XPtr<HmmTransitionCache> cache(prebuilt);
    P_dense_ptr = &cache->dense;
  } else {
    P_dense_owned = hmm_list_to_dense(P_list);
    P_dense_ptr = &P_dense_owned;
  }
  const std::vector<mat>& P_dense = *P_dense_ptr;

  const mat Emit(emit.begin(), emit.nrow(), emit.ncol(), false);
  const mat Ccp(ccp.begin(), S, ccp.ncol(), false);

  mat beta_mat;
  backward_single(obs_seq, act_seq, P_dense, Emit, Ccp, beta_mat);

  NumericMatrix out(beta_mat.n_rows, beta_mat.n_cols);
  for (uword c = 0; c < beta_mat.n_cols; ++c) {
    maybe_check_interrupt(static_cast<int>(c));
    for (uword r = 0; r < beta_mat.n_rows; ++r)
      out(r, c) = beta_mat(r, c);
  }

  return out;
}


// ── Exported: forward-backward smoother ──────────────────────────────────────

//' HMM forward-backward smoother for a single agent sequence
//'
//' Combines the forward and backward passes to produce the smoothed marginal
//' state probabilities \eqn{P(s_t \mid \text{all observations and actions})}.
//'
//' @param obs_seq  Integer vector, length T.  0-indexed observed state ids.
//' @param act_seq  Integer vector, length T.  0-indexed action ids.
//' @param ccp      Numeric matrix, S × K.  Conditional choice probabilities.
//' @param P_list   List of K dgCMatrix sparse S × S matrices.
//' @param emit     Numeric matrix, S × S_obs.  Emission probabilities.
//' @param init     Numeric vector, length S.  Initial state distribution.
//'
//' @return Named list: \describe{
//'   \item{`gamma`}{S × T matrix — smoothed state probabilities (rows sum to 1
//'     at each t).}
//'   \item{`alpha`}{S × T matrix — normalised forward variables.}
//'   \item{`beta`}{S × T matrix — normalised backward variables.}
//'   \item{`loglik`}{Scalar — sequence log-likelihood.}
//' }
//' @noRd
// [[Rcpp::export]]
List hmm_smooth_cpp(
    IntegerVector obs_seq,
    IntegerVector act_seq,
    NumericMatrix ccp,
    List          P_list,
    NumericMatrix emit,
    NumericVector init,
    SEXP          prebuilt = R_NilValue)
{
  const int S = ccp.nrow();

  std::vector<mat> P_dense_owned;
  const std::vector<mat>* P_dense_ptr = nullptr;
  if (prebuilt != R_NilValue) {
    Rcpp::XPtr<HmmTransitionCache> cache(prebuilt);
    P_dense_ptr = &cache->dense;
  } else {
    P_dense_owned = hmm_list_to_dense(P_list);
    P_dense_ptr = &P_dense_owned;
  }
  const std::vector<mat>& P_dense = *P_dense_ptr;

  const mat Emit(emit.begin(), emit.nrow(), emit.ncol(), false);
  const mat Ccp(ccp.begin(), S, ccp.ncol(), false);
  const vec Init(init.begin(), S, false);

  mat alpha_mat, beta_mat;
  double ll = forward_single(obs_seq, act_seq, P_dense, Emit, Ccp, Init, alpha_mat);
  backward_single(obs_seq, act_seq, P_dense, Emit, Ccp, beta_mat);

  const int T = obs_seq.size();
  mat gamma(S, T);
  for (int t = 0; t < T; ++t) {
    maybe_check_interrupt(t);
    vec g = alpha_mat.col(t) % beta_mat.col(t);
    double z = accu(g);
    if (z < 1e-300) z = 1e-300;
    gamma.col(t) = g / z;
  }

  // Convert arma::mat to NumericMatrix for R
  auto to_r_mat = [](const mat& m) {
    NumericMatrix r(m.n_rows, m.n_cols);
    for (uword c = 0; c < m.n_cols; ++c) {
      maybe_check_interrupt(static_cast<int>(c));
      for (uword r2 = 0; r2 < m.n_rows; ++r2)
        r(r2, c) = m(r2, c);
    }
    return r;
  };

  return List::create(
    _["gamma"]  = to_r_mat(gamma),
    _["alpha"]  = to_r_mat(alpha_mat),
    _["beta"]   = to_r_mat(beta_mat),
    _["loglik"] = ll
  );
}


// ── Exported: Viterbi MAP state sequence ─────────────────────────────────────

//' Viterbi algorithm for MAP state-sequence decoding
//'
//' Finds the most probable hidden state sequence
//' \eqn{s^* = \arg\max_{s_{1:T}} P(s_{1:T} \mid \text{obs, actions})}
//' using the Viterbi dynamic programming algorithm in log-space.
//'
//' @param obs_seq   Integer vector, length T.  0-indexed observed state ids.
//' @param act_seq   Integer vector, length T.  0-indexed action ids.
//' @param log_ccp   Numeric matrix, S × K.  **Log** conditional choice probabilities.
//' @param P_list    List of K dgCMatrix sparse S × S transition matrices.
//' @param log_emit  Numeric matrix, S × S_obs.  **Log** emission probabilities.
//' @param log_init  Numeric vector, length S.  **Log** initial state distribution.
//'
//' @return Named list: \describe{
//'   \item{`path`}{Integer vector, length T — 0-indexed MAP state sequence.}
//'   \item{`logp`}{Scalar double — log-probability of the optimal path.}
//' }
//' @noRd
// [[Rcpp::export]]
List hmm_viterbi_cpp(
    IntegerVector obs_seq,
    IntegerVector act_seq,
    NumericMatrix log_ccp,
    List          P_list,
    NumericMatrix log_emit,
    NumericVector log_init,
    SEXP          prebuilt = R_NilValue)
{
  const int S = log_ccp.nrow();
  const int T = obs_seq.size();
  const double NEG_INF = -1e300;

  std::vector<mat> logP_owned;
  const std::vector<mat>* logP_ptr = nullptr;
  if (prebuilt != R_NilValue) {
    Rcpp::XPtr<HmmTransitionCache> cache(prebuilt);
    logP_ptr = &cache->log_dense;
  } else {
    logP_owned = hmm_dense_to_log(hmm_list_to_dense(P_list));
    logP_ptr = &logP_owned;
  }
  const std::vector<mat>& logP = *logP_ptr;

  // Wrap R inputs
  const mat LogEmit(log_emit.begin(), log_emit.nrow(), log_emit.ncol(), false);
  const mat LogCcp(log_ccp.begin(), S, log_ccp.ncol(), false);
  const vec LogInit(log_init.begin(), S, false);

  // DP tables
  mat delta(S, T, fill::value(NEG_INF));    // delta(s, t) = best log-prob
  Mat<int> psi(S, T, fill::zeros);           // back-pointer

  // Initialise: t = 0
  {
    int y0 = obs_seq[0], a0 = act_seq[0];
    for (int s = 0; s < S; ++s)
      delta(s, 0) = LogInit(s) + LogEmit(s, y0) + LogCcp(s, a0);
  }

  // Recursion: t = 1 ... T-1
  for (int t = 1; t < T; ++t) {
    maybe_check_interrupt(t);
    int a_prev = act_seq[t - 1];
    int yt     = obs_seq[t];
    int at     = act_seq[t];

    for (int s2 = 0; s2 < S; ++s2) {
      double best_val = NEG_INF;
      int    best_s   = 0;
      for (int s1 = 0; s1 < S; ++s1) {
        double v = delta(s1, t - 1) + logP[a_prev](s1, s2);
        if (v > best_val) { best_val = v; best_s = s1; }
      }
      delta(s2, t) = best_val + LogEmit(s2, yt) + LogCcp(s2, at);
      psi(s2, t)   = best_s;
    }
  }

  // Backtrack
  IntegerVector path(T);
  double logp = delta.col(T - 1).max();
  path[T - 1]  = delta.col(T - 1).index_max();
  for (int t = T - 2; t >= 0; --t)
    path[t] = psi(path[t + 1], t + 1);

  return List::create(_["path"] = path, _["logp"] = logp);
}
