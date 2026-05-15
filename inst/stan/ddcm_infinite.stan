// ddcm_infinite.stan
//
// Infinite-horizon discrete dynamic choice model with EV1 (logit) errors.
//
// The value function V is computed by iterating the Bellman operator
// bellman_iter times starting from V_init (warm-started from NFXP).  For beta
// close to one, users should check posterior diagnostics carefully because an
// insufficient iteration budget may leave non-negligible Bellman residuals.
//
// Compatible with RStan >= 2.21 (uses classic array/loop syntax).
//
// Data layout
// -----------
//   X[s, k, j]     : design matrix entry for state s, action k, param j.
//                    Utility u(s,k;theta) = sum_j X[s,k,j] * theta[j].
//   P_flat[s, k, s']: transition probability P(s'|s, a=k).
//   obs_s[n], obs_a[n]: observed (state, action) pairs.
//   prior_type[j]: 1=Normal, 2=Student-t, 3=Cauchy, 4=Uniform, 5=flat.

data {
  int<lower=1> S;                          // number of states
  int<lower=1> K;                          // number of actions
  int<lower=1> p;                          // number of parameters
  int<lower=1> N;                          // number of observations
  real<lower=0, upper=1> beta;             // discount factor
  int<lower=1> bellman_iter;               // Bellman fixed-point iterations
  real X[S, K, p];                         // design matrix
  real P_flat[S, K, S];                    // transition probabilities
  int<lower=1, upper=S> obs_s[N];          // observed states (1-indexed)
  int<lower=1, upper=K> obs_a[N];          // observed actions (1-indexed)
  vector[S] V_init;                        // warm-start value function
  int<lower=1, upper=5> prior_type[p];     // prior family per parameter
  vector[p] prior_mean;                    // prior location (Normal/t/Cauchy)
  vector<lower=0>[p] prior_sd;             // prior scale
  vector<lower=0>[p] prior_df;             // prior degrees of freedom (t only)
  vector[p] prior_lower;                   // uniform lower bound
  vector[p] prior_upper;                   // uniform upper bound
}

parameters {
  vector[p] theta;
}

transformed parameters {
  matrix[S, K] u;       // utility matrix (output)
  vector[S] V;          // value function fixed point (output)

  // ── Utility matrix ──────────────────────────────────────────────────────
  for (s in 1:S)
    for (k in 1:K) {
      u[s, k] = 0;
      for (j in 1:p)
        u[s, k] += X[s, k, j] * theta[j];
    }

  // ── Bellman iteration: bellman_iter steps from V_init ───────────────────
  // Local variables declared inside a nested block to keep them off the
  // output and reduce the AD tape footprint.
  {
    vector[S] V_cur;
    vector[S] V_next;
    vector[K] q;
    real ev;
    V_cur = V_init;
    for (iter in 1:bellman_iter) {
      for (s in 1:S) {
        for (k in 1:K) {
          ev = 0;
          for (sp in 1:S)
            ev += P_flat[s, k, sp] * V_cur[sp];
          q[k] = u[s, k] + beta * ev;
        }
        V_next[s] = log_sum_exp(q);
      }
      V_cur = V_next;
    }
    V = V_cur;
  }
}

model {
  // ── Priors ────────────────────────────────────────────────────────────
  for (j in 1:p) {
    if (prior_type[j] == 1)
      theta[j] ~ normal(prior_mean[j], prior_sd[j]);
    else if (prior_type[j] == 2)
      theta[j] ~ student_t(prior_df[j], prior_mean[j], prior_sd[j]);
    else if (prior_type[j] == 3)
      theta[j] ~ cauchy(prior_mean[j], prior_sd[j]);
    else if (prior_type[j] == 4) {
      if (theta[j] < prior_lower[j] || theta[j] > prior_upper[j])
        target += negative_infinity();
      else
        target += -log(prior_upper[j] - prior_lower[j]);
    }
    // prior_type == 5: flat improper prior, no target contribution
  }

  // ── Log-likelihood (EV1 / logit CCPs) ────────────────────────────────
  {
    vector[K] lq;
    real lev;
    for (n in 1:N) {
      int s = obs_s[n];
      int a = obs_a[n];
      for (k in 1:K) {
        lev = 0;
        for (sp in 1:S)
          lev += P_flat[s, k, sp] * V[sp];
        lq[k] = u[s, k] + beta * lev;
      }
      target += lq[a] - log_sum_exp(lq);
    }
  }
}
