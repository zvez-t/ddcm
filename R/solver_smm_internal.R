# Internal helpers for SMM/GMM estimators.


# ── Internal helpers ──────────────────────────────────────────────────────────

# Fast vectorised multinomial row sampler.
# For each agent i (row i of the prob_cum matrix indexed by states[i]),
# draw one integer in 1..ncol(prob_cum) using the inverse-CDF trick.
# prob_cum: S x K matrix of CUMULATIVE probabilities (rows need not sum to 1
# exactly, but each row's last element should be >= 1).
# Returns integer vector of length n_agents.
.smm_draw_from_rows <- function(states, prob_cum) {
  u  <- stats::runif(length(states))
  # For each agent, count how many cumulative thresholds are < u => category
  rowSums(prob_cum[states, , drop = FALSE] < u) + 1L
}

# Simulate ergodic (state, action) moments by forward simulation.
# ccp      : S x K matrix of conditional choice probabilities.
# P        : ddcm_transitions object (list of K S x S transition matrices).
# S, K     : integers.
# n_agents : number of parallel simulation paths.
# n_periods: number of periods to record (after burn-in).
# burn_in  : number of initial periods discarded.
# seed     : random seed (integer).
# Returns a named numeric vector of length S * K.
.smm_forward_moments_r <- function(ccp, P, S, K,
                                   n_agents  = 200L,
                                   n_periods = 200L,
                                   burn_in   = 50L,
                                   P_cum     = NULL) {

  # Pre-build dense cumulative matrices for O(1) inverse-CDF sampling.
  # Each row of ccp_cum / P_cum is the cumulative probability vector.
  ccp_r <- ccp / rowSums(ccp)                       # normalise rows
  ccp_cum <- t(apply(ccp_r, 1L, cumsum))            # S x K cumulative

  P_dense <- P_cum %||% .as_cum_P(P)

  # Random starting states
  states <- sample.int(S, n_agents, replace = TRUE)

  # Burn-in: advance without recording
  for (t in seq_len(burn_in)) {
    acts <- .smm_draw_from_rows(states, ccp_cum)
    new_st <- integer(n_agents)
    for (k in seq_len(K)) {
      idx <- which(acts == k)
      if (length(idx) > 0L) {
        new_st[idx] <- .smm_draw_from_rows(states[idx], P_dense[[k]])
      }
    }
    states <- new_st
  }

  # Recording phase
  total <- n_agents * n_periods
  s_rec <- integer(total)
  a_rec <- integer(total)
  pos   <- 0L

  for (t in seq_len(n_periods)) {
    acts <- .smm_draw_from_rows(states, ccp_cum)

    s_rec[pos + seq_len(n_agents)] <- states
    a_rec[pos + seq_len(n_agents)] <- acts
    pos <- pos + n_agents

    new_st <- integer(n_agents)
    for (k in seq_len(K)) {
      idx <- which(acts == k)
      if (length(idx) > 0L) {
        new_st[idx] <- .smm_draw_from_rows(states[idx], P_dense[[k]])
      }
    }
    states <- new_st
  }

  # Joint (state, action) frequencies
  m  <- tabulate(s_rec + S * (a_rec - 1L), nbins = S * K) / total
  nm <- paste0("s", rep(seq_len(S), K), "_a", rep(seq_len(K), each = S))
  stats::setNames(m, nm)
}

.smm_forward_moments <- function(ccp, P, S, K,
                                 n_agents  = 200L,
                                 n_periods = 200L,
                                 burn_in   = 50L,
                                 seed      = 42L,
                                 P_cum     = NULL) {
  .ddcm_restore_seed <- .ddcm_seed_guard(seed)
  on.exit(.ddcm_restore_seed(), add = TRUE)

  P_cum <- P_cum %||% .as_cum_P(P)
  if (.ddcm_rcpp_loaded()) {
    return(smm_forward_moments_cpp(
      ccp = ccp,
      P_cum_list = P_cum,
      n_agents = as.integer(n_agents),
      n_periods = as.integer(n_periods),
      burn_in = as.integer(burn_in)
    ))
  }

  .smm_forward_moments_r(
    ccp = ccp,
    P = P,
    S = S,
    K = K,
    n_agents = n_agents,
    n_periods = n_periods,
    burn_in = burn_in,
    P_cum = P_cum
  )
}

# Compute the ergodic (stationary-distribution) model moments analytically.
# ccp : S x K CCP matrix.
# P   : ddcm_transitions object.
# Returns named numeric vector of length S * K (joint frequencies under π).
.gmm_ergodic_moments <- function(ccp, P, S, K) {
  # Aggregate transition matrix under the policy ccp:
  #   Q[s, s'] = sum_a CCP(a|s) * P_a(s, s')
  P_raw <- .as_dense_P(P)
  Q <- matrix(0.0, S, S)
  for (k in seq_len(K)) Q <- Q + ccp[, k] * P_raw[[k]]

  # Stationary distribution π satisfies π = Q' π, sum(π) = 1.
  # Solve (I - Q') π = 0 with normalization: replace last row of
  # (I - Q') with all-ones and set RHS = [0, ..., 0, 1].
  A      <- diag(S) - t(Q)
  A[S, ] <- 1.0
  b      <- c(rep(0.0, S - 1L), 1.0)

  pi_vec <- tryCatch(
    solve(A, b),
    error = function(e) rep(1.0 / S, S)
  )
  pi_vec <- pmax(pi_vec, 0.0)
  pi_vec <- pi_vec / sum(pi_vec)

  # Joint frequencies: m[s, a] = pi[s] * CCP(a|s)
  m_mat <- pi_vec * ccp          # S x K (row-wise scaling)
  m     <- as.vector(m_mat)      # column-major: s=1..S, then k=1..K
  nm    <- paste0("s", rep(seq_len(S), K), "_a", rep(seq_len(K), each = S))
  stats::setNames(m, nm)
}

# Weighted quadratic distance between two moment vectors.
.smm_objective <- function(m_model, m_hat, W) {
  d <- m_model - m_hat
  as.numeric(t(d) %*% W %*% d)
}