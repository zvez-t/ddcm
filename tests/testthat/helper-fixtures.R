# tests/testthat/helper-fixtures.R
#
# Shared test fixtures for the ddcm test suite.
# Automatically sourced by testthat before any test file.
#
# Contents:
#   make_P2()           – 2-state / 2-action transition matrices
#   make_util2()        – 2-state / 2-action utility matrix
#   make_P20()          – 20-state / 2-action transition matrices (Rust-style)
#   make_util20()       – 20-state utility matrix
#   util_fn_rust()      – parametric utility factory for the Rust bus model
#   make_rust_fixture() – full Rust (1987) DDC model fixture (parametrised)
#   make_bus_fixture()  – bus-style panel data (test-ddc.R geometry)
#   make_bus_small()    – smaller bus-style fixture (test-error-dist.R geometry)
#   util_fn_bus()       – bus utility function
#   skip_if_no_cpp()    – skip helper for tests requiring compiled Rcpp

library(Matrix)

# ── 2-state / 2-action fixtures ───────────────────────────────────────────────
#
# Action 0: stay in current state with probability 1.
# Action 1: move to the *other* state with probability 1.

make_P2 <- function() {
  P0 <- Matrix::sparseMatrix(
    i = c(1L, 2L), j = c(1L, 2L), x = c(1.0, 1.0), dims = c(2L, 2L)
  )
  P1 <- Matrix::sparseMatrix(
    i = c(1L, 2L), j = c(2L, 1L), x = c(1.0, 1.0), dims = c(2L, 2L)
  )
  structure(
    list("0" = P0, "1" = P1),
    class         = c("ddcm_transitions", "list"),
    n_states      = 2L,
    n_actions     = 2L,
    action_levels = c(0L, 1L)
  )
}

# Utility: u(s=1,a=0)=0, u(s=1,a=1)=-1, u(s=2,a=0)=0, u(s=2,a=1)=-1
# (symmetric: the optimal policy is "stay")
make_util2 <- function() matrix(c(0, 0, -1, -1), nrow = 2L, ncol = 2L)

# ── 20-state / 2-action fixtures (Rust-style mileage problem) ─────────────────

make_P20 <- function() {
  S  <- 20L
  p  <- 0.7
  P0 <- Matrix::sparseMatrix(
    i = c(seq_len(S - 1L), seq_len(S - 1L), S),
    j = c(seq_len(S - 1L), 2L:S, S),
    x = c(rep(1 - p, S - 1L), rep(p, S - 1L), 1.0),
    dims = c(S, S)
  )
  P1 <- Matrix::sparseMatrix(
    i = seq_len(S), j = rep(1L, S), x = rep(1.0, S), dims = c(S, S)
  )
  structure(
    list("0" = P0, "1" = P1),
    class         = c("ddcm_transitions", "list"),
    n_states      = S,
    n_actions     = 2L,
    action_levels = c(0L, 1L)
  )
}

make_util20 <- function() {
  S <- 20L
  matrix(c(-0.05 * seq_len(S), rep(-1.05, S)), nrow = S, ncol = 2L)
}

# ── Rust (1987) bus engine model ──────────────────────────────────────────────
#
# Parametric utility factory:
#   u(s, 0; theta) = -theta[1] * s           (maintenance cost)
#   u(s, 1; theta) = -theta[2] - theta[1]*1  (replacement cost + cost at s=1)

util_fn_rust <- function(theta, S, K) {
  u        <- matrix(0.0, nrow = S, ncol = K)
  u[, 1L] <- -theta[1L] * seq_len(S)
  u[, 2L] <- -theta[2L] - theta[1L] * 1L
  u
}

# Factory for the full Rust (1987) fixture used by test-solvers.R,
# test-mpec.R, and test-smm.R.  All fields from all three callers are
# included so the same object works for any of them.
make_rust_fixture <- function(seed      = 2787L,
                               S        = 10L,
                               n_bus    = 200L,
                               n_periods = 50L,
                               beta     = 0.9,
                               theta1   = 0.05,
                               RC       = 1.0,
                               p_inc    = 0.7) {
  K <- 2L

  # ── Transition matrices (deterministic) ──────────────────────────────────
  rows0 <- integer(0); cols0 <- integer(0); vals0 <- numeric(0)
  for (s in seq_len(S)) {
    sn <- min(s + 1L, S)
    if (sn == s) {
      rows0 <- c(rows0, s);    cols0 <- c(cols0, s);    vals0 <- c(vals0, 1.0)
    } else {
      rows0 <- c(rows0, s, s); cols0 <- c(cols0, s, sn)
      vals0 <- c(vals0, 1 - p_inc, p_inc)
    }
  }
  P0 <- Matrix::sparseMatrix(i = rows0, j = cols0, x = vals0, dims = c(S, S))
  P1 <- Matrix::sparseMatrix(
    i = seq_len(S), j = rep(1L, S), x = rep(1.0, S), dims = c(S, S)
  )
  P <- structure(
    list("0" = P0, "1" = P1),
    class         = c("ddcm_transitions", "list"),
    n_states      = S, n_actions = 2L, action_levels = c(0L, 1L)
  )

  # ── True CCPs (deterministic) ────────────────────────────────────────────
  util_mat <- util_fn_rust(c(theta1, RC), S, K)
  bel_true <- bellman_operator(util_mat, P, beta = beta, engine = "r")
  ccp_true <- bel_true$ccp

  # ── Simulate panel ───────────────────────────────────────────────────────
  set.seed(seed)
  sim <- vector("list", n_bus)
  for (i in seq_len(n_bus)) {
    s_cur   <- 1L
    states  <- integer(n_periods)
    actions <- integer(n_periods)
    for (t in seq_len(n_periods)) {
      states[t]  <- s_cur
      a          <- if (stats::runif(1L) < ccp_true[s_cur, 2L]) 1L else 0L
      actions[t] <- a
      if (a == 1L) {
        s_cur <- 1L
      } else {
        s_cur <- if (stats::runif(1L) < p_inc) min(s_cur + 1L, S) else s_cur
      }
    }
    sim[[i]] <- data.table::data.table(
      id       = i,
      t        = seq_len(n_periods),
      state_id = states,
      action   = actions
    )
  }
  dt <- data.table::rbindlist(sim)

  list(
    S          = S,
    K          = K,
    beta       = beta,
    theta_true = c(theta1 = theta1, RC = RC),
    theta1     = theta1,                        # direct access: rust_model$theta1
    RC         = RC,                            # direct access: rust_model$RC
    theta_init = c(theta1 = 0.10, RC = 0.50),
    P          = P,
    dt         = dt,
    util_fn    = util_fn_rust,
    lower      = c(1e-4, 1e-4)
  )
}

# ── Bus-style panel data fixtures ─────────────────────────────────────────────

# Standard bus fixture used in test-ddc.R (double-loop generation).
make_bus_fixture <- function(n_bus = 50L, n_t = 30L, S = 8L, seed = 42L) {
  set.seed(seed)
  id  <- rep(seq_len(n_bus), each = n_t)
  t   <- rep(seq_len(n_t), times = n_bus)

  # First pass: advance RNG through a plausible state trajectory
  state_seq <- integer(n_bus * n_t)
  s         <- sample.int(S, n_bus, replace = TRUE)
  for (tt in seq_len(n_t)) {
    idx           <- (tt - 1L) * n_bus + seq_len(n_bus)
    state_seq[idx] <- s
    p_replace     <- pmin(s / S, 0.9)
    choice_tt     <- ifelse(stats::runif(n_bus) < p_replace, 2L, 1L)
    s             <- ifelse(choice_tt == 2L, 1L, pmin(s + 1L, S))
  }

  # Re-derive choices from a fresh state trajectory
  choice <- integer(n_bus * n_t)
  s2     <- sample.int(S, n_bus, replace = TRUE)
  for (tt in seq_len(n_t)) {
    idx2           <- (tt - 1L) * n_bus + seq_len(n_bus)
    choice_tt2     <- ifelse(stats::runif(n_bus) < pmin(s2 / S, 0.9), 2L, 1L)
    state_seq[idx2] <- s2
    choice[idx2]   <- choice_tt2
    s2             <- ifelse(choice_tt2 == 2L, 1L, pmin(s2 + 1L, S))
  }

  data.table::data.table(
    bus_id      = id,
    t           = t,
    mileage_bin = state_seq,
    choice      = choice
  )
}

# Smaller bus fixture used in test-error-dist.R (single-loop, p_replace=0.85).
make_bus_small <- function(n_bus = 30L, n_t = 20L, S = 5L, seed = 7L) {
  set.seed(seed)
  n     <- n_bus * n_t
  id    <- rep(seq_len(n_bus), each = n_t)
  t_var <- rep(seq_len(n_t), times = n_bus)
  state  <- integer(n)
  choice <- integer(n)
  s <- sample.int(S, n_bus, replace = TRUE)
  for (tt in seq_len(n_t)) {
    idx         <- (tt - 1L) * n_bus + seq_len(n_bus)
    state[idx]  <- s
    ch          <- ifelse(stats::runif(n_bus) < pmin(s / S, 0.85), 2L, 1L)
    choice[idx] <- ch
    s           <- ifelse(ch == 2L, 1L, pmin(s + 1L, S))
  }
  data.table::data.table(
    bus_id      = id,
    t           = t_var,
    mileage_bin = state,
    choice      = choice
  )
}

util_fn_bus <- function(theta, S, K) {
  # theta[1] = mileage cost (<0), theta[2] = replacement cost (<0)
  states <- seq_len(S)
  cbind(
    theta[1] * states,               # maintain: linear mileage cost
    rep(theta[1] + theta[2], S)      # replace: reset cost + RC
  )
}

# ── Rcpp availability guard ───────────────────────────────────────────────────

skip_if_no_cpp <- function() {
  skip_if_not(
    exists("bellman_iterate_cpp", where = asNamespace("ddcm")),
    message = "Rcpp symbols not available — skipping C++ tests"
  )
}
