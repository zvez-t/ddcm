// Stan model: finite-horizon DDC with EV1 errors (Extension 8, method="hmc").
//
// The finite-horizon Bellman system has NO fixed point: it is a backward
// induction from period T down to period 1. There is therefore no need for
// algebra_solver(); gradients flow through the unrolled backward recursion
// automatically.
//
// Priors have the same parameterisation as ddcm_infinite.stan.

functions {
#include "functions/bellman.stan"
}

data {
  int<lower=1> S;
  int<lower=1> K;
  int<lower=1> p;
  int<lower=1> N;
  int<lower=1> T_horiz;      // number of periods (horizon)

  real<lower=0, upper=1> beta;

  array[S, K, p] real X;
  array[S, K, S] real<lower=0, upper=1> P_flat;

  array[N] int<lower=1, upper=S> obs_s;
  array[N] int<lower=1, upper=K> obs_a;

  // Which period each observation belongs to (1 = first, T_horiz = last)
  array[N] int<lower=1, upper=T_horiz> obs_t;

  // Per-parameter prior specs (same structure as infinite model)
  array[p] int<lower=1, upper=4> prior_type;
  vector[p] prior_mean;
  vector<lower=0>[p] prior_sd;
  vector<lower=0>[p] prior_df;
  vector[p] prior_lower;
  vector[p] prior_upper;
}

parameters {
  vector[p] theta;
}

transformed parameters {
  // Backward induction: V_period[t, s] = value at period t in state s.
  // Terminal value V_period[T_horiz] = emax of period-T payoffs (no continuation).
  array[T_horiz, S] real V_period;

  // ── Terminal period ──────────────────────────────────────────────────────
  {
    vector[K] q_T;
    for (s in 1:S) {
      for (k in 1:K) {
        real u = 0.0;
        for (j in 1:p) u += X[s, k, j] * theta[j];
        q_T[k] = u;   // no continuation value at T
      }
      V_period[T_horiz, s] = log_sum_exp(q_T) + 0.5772156649015329;
    }
  }

  // ── Backward induction, t = T-1 down to 1 ───────────────────────────────
  for (tt in 1:(T_horiz - 1)) {
    int t = T_horiz - tt;   // current period

    vector[K] q_t;
    vector[S] V_next;
    for (s in 1:S) V_next[s] = V_period[t + 1, s];

    for (s in 1:S) {
      for (k in 1:K) {
        real u = 0.0;
        for (j in 1:p) u += X[s, k, j] * theta[j];
        // EV continuation: sum_{s'} P(s'|s,k) * V_{t+1}(s')
        real cont = 0.0;
        for (sp in 1:S) cont += P_flat[s, k, sp] * V_next[sp];
        q_t[k] = u + beta * cont;
      }
      V_period[t, s] = log_sum_exp(q_t) + 0.5772156649015329;
    }
  }

  // ── CCP per period ───────────────────────────────────────────────────────
  // ccp_period[t, s, k]
  array[T_horiz, S, K] real log_ccp;
  for (t in 1:T_horiz) {
    vector[K] q_t;
    for (s in 1:S) {
      for (k in 1:K) {
        real u = 0.0;
        for (j in 1:p) u += X[s, k, j] * theta[j];
        real cont = 0.0;
        if (t < T_horiz) {
          for (sp in 1:S) cont += P_flat[s, k, sp] * V_period[t + 1, sp];
        }
        q_t[k] = u + beta * cont;
      }
      // log softmax
      real lse = log_sum_exp(q_t);
      for (k in 1:K) log_ccp[t, s, k] = q_t[k] - lse;
    }
  }
}

model {
  // ── Priors ────────────────────────────────────────────────────────────────
  for (j in 1:p) {
    if (prior_type[j] == 1) {
      theta[j] ~ normal(prior_mean[j], prior_sd[j]);
    } else if (prior_type[j] == 2) {
      theta[j] ~ student_t(prior_df[j], prior_mean[j], prior_sd[j]);
    } else if (prior_type[j] == 3) {
      theta[j] ~ cauchy(prior_mean[j], prior_sd[j]);
    }
  }

  // ── Likelihood ────────────────────────────────────────────────────────────
  for (n in 1:N) {
    target += log_ccp[obs_t[n], obs_s[n], obs_a[n]];
  }
}
