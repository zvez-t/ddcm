// Stan model: infinite-horizon DDC with EV1 errors (Extension 8, method="hmc").
//
// Embeds the Bellman fixed point via algebra_solver() so HMC gradients
// propagate exactly through the value function — matching the implicit
// differentiation approach used in MPEC (Extension 3).
//
// Priors are passed as data (not hard-coded) so the model does not need
// to be recompiled when priors change.

functions {
#include "functions/bellman.stan"
}

data {
  int<lower=1> S;          // number of states
  int<lower=1> K;          // number of actions
  int<lower=1> p;          // number of utility parameters
  int<lower=1> N;          // number of observations

  real<lower=0, upper=1> beta;           // discount factor

  // Design matrix: X[s, k, j] — utility contribution of theta[j] to (s, k)
  array[S, K, p] real X;

  // Transition matrices: P_flat[s, a, s'] = P(s' | s, a)
  array[S, K, S] real<lower=0, upper=1> P_flat;

  // Observations (1-indexed)
  array[N] int<lower=1, upper=S> obs_s;
  array[N] int<lower=1, upper=K> obs_a;

  // Warm-start value function from NFXP pre-solve
  vector[S] V_init;

  // Per-parameter prior specifications (length p each)
  // prior_type: 1=normal, 2=student_t, 3=cauchy, 4=uniform
  array[p] int<lower=1, upper=4> prior_type;
  vector[p] prior_mean;
  vector<lower=0>[p] prior_sd;
  vector<lower=0>[p] prior_df;     // only used for student_t
  vector[p] prior_lower;
  vector[p] prior_upper;
}

transformed data {
  // Pack real data for algebra_solver: [beta, X_flat, P_flat]
  int n_x_r = 1 + S * K * p + S * K * S;
  array[n_x_r] real x_r;
  array[3] int x_i;

  x_r[1] = beta;

  // Pack X in column-major order: X[s,k,j] → x_r[1 + (j-1)*S*K + (k-1)*S + s]
  for (j in 1:p) {
    for (k in 1:K) {
      for (s in 1:S) {
        x_r[1 + (j - 1) * S * K + (k - 1) * S + s] = X[s, k, j];
      }
    }
  }

  // Pack P_flat: P[a][s,s'] → x_r[offset + (a-1)*S*S + (sp-1)*S + s]
  int P_offset = 1 + S * K * p;
  for (k in 1:K) {
    for (sp in 1:S) {
      for (s in 1:S) {
        x_r[P_offset + (k - 1) * S * S + (sp - 1) * S + s] = P_flat[s, k, sp];
      }
    }
  }

  x_i[1] = S;
  x_i[2] = K;
  x_i[3] = p;
}

parameters {
  vector[p] theta;
}

transformed parameters {
  // Solve Bellman fixed point V = T(V; theta) via algebra_solver.
  // Uses the warm-start V_init from NFXP for faster convergence.
  vector[S] V = algebra_solver(bellman_residual, V_init, theta, x_r, x_i);

  // Choice-specific value matrix
  matrix[S, K] v_sa;
  for (s in 1:S) {
    for (k in 1:K) {
      real u = 0.0;
      for (j in 1:p) u += X[s, k, j] * theta[j];
      v_sa[s, k] = u + beta * dot_product(to_vector(P_flat[s, k, ]), V);
    }
  }

  // CCP matrix
  matrix[S, K] ccp = ccp_from_v(v_sa);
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
    // prior_type == 4 (uniform) → implicit flat prior within bounds; no statement needed
  }

  // ── Likelihood ────────────────────────────────────────────────────────────
  for (n in 1:N) {
    target += log(ccp[obs_s[n], obs_a[n]]);
  }
}
