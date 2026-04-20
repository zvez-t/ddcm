// Shared Stan functions for ddcm Bayesian estimation (Extension 8).
//
// Implements: emax_ev1(), bellman_residual() for algebra_solver(),
// and ccp_from_v() matching the R counterparts in solver_bellman.R
// and src/ddcm_internal.h.
//
// Included via #include "functions/bellman.stan" in the Stan model files.


// Log-sum-exp over a vector + Euler-Mascheroni constant.
// Matches emax_logsum() in R/solver_bellman.R and emax_ev1() in
// src/ddcm_internal.h.
real emax_ev1(vector v) {
  return log_sum_exp(v) + 0.5772156649015329;
}

// Row-wise softmax for an S x K matrix stored as a 2D array.
// Returns an S x K matrix of conditional choice probabilities (CCPs).
matrix ccp_from_v(matrix v) {
  int S = rows(v);
  int K = cols(v);
  matrix[S, K] ccp;
  for (s in 1:S) {
    ccp[s, ] = to_row_vector(softmax(to_vector(v[s, ])));
  }
  return ccp;
}

// One step of the Bellman operator for EV1 errors, infinite horizon.
// Used inside algebra_solver() as the zero-residual system V - T(V; theta).
//
// Arguments (packed to match algebra_solver signature):
//   y        : current value function V (length S)
//   theta    : utility parameters (length p)
//   x_r      : real data: [beta, X_flat (S*K*p), P_flat (S*K*S)]
//   x_i      : integer data: [S, K, p]
//
// Returns V - T(V; theta) — the Bellman residual (length S).
vector bellman_residual(vector y, vector theta,
                         array[] real x_r, array[] int x_i) {
  int S = x_i[1];
  int K = x_i[2];
  int p = x_i[3];

  real beta = x_r[1];

  // Unpack design matrix X[s, k, j] from x_r[2 .. 1 + S*K*p]
  // Stored as column-major: X[s,k,j] = x_r[1 + (j-1)*S*K + (k-1)*S + s]
  matrix[S, K] util;
  for (s in 1:S) {
    for (k in 1:K) {
      real u = 0.0;
      for (j in 1:p) {
        int idx = 1 + (j - 1) * S * K + (k - 1) * S + s;
        u += x_r[idx] * theta[j];
      }
      util[s, k] = u;
    }
  }

  // Unpack transition matrices P[[a]] from x_r[2 + S*K*p .. end]
  // P_flat[s, a, s'] stored as P[a][s,s']: x_r[offset + (a-1)*S*S + (s_prime-1)*S + s]
  int P_offset = 1 + S * K * p;
  // EV[s, a] = sum_{s'} P[a][s, s'] * V[s']
  matrix[S, K] EV;
  for (s in 1:S) {
    for (k in 1:K) {
      real ev = 0.0;
      for (sp in 1:S) {
        int pidx = P_offset + (k - 1) * S * S + (sp - 1) * S + s;
        ev += x_r[pidx] * y[sp];
      }
      EV[s, k] = ev;
    }
  }

  // Choice-specific value matrix: v[s,k] = util[s,k] + beta * EV[s,k]
  matrix[S, K] v = util + beta * EV;

  // Bellman update: T(V)[s] = emax_ev1(v[s, ])
  vector[S] TV;
  for (s in 1:S) {
    TV[s] = emax_ev1(to_vector(v[s, ]));
  }

  return y - TV;
}
