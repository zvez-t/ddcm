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
#   expect_silent_plot() – plot-test helper with a temporary graphics device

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

skip_if_no_slow_tests <- function() {
  testthat::skip_if(
    !nzchar(Sys.getenv("DDCM_RUN_SLOW_TESTS")),
    message = "Slow test skipped (set DDCM_RUN_SLOW_TESTS=1 to enable)"
  )
}

expect_silent_plot <- function(code) {
  path <- tempfile(fileext = ".pdf")
  grDevices::pdf(path)
  on.exit({
    grDevices::dev.off()
    unlink(path)
  }, add = TRUE)

  testthat::expect_silent(force(code))
}

# ──────────────────────────────────────────────────────────────────────────────
# Alternative-domain fixtures (cross-domain showcase)
# ──────────────────────────────────────────────────────────────────────────────

# ── Labor economics: McCall (1970) job search ─────────────────────────────────
#
# States: discrete wage offer bins 1..S (unemployed workers are in state 1,
#         the lowest-wage / no-offer state).
# Actions: 0 = reject (remain unemployed next period with a new draw), or
#          1 = accept (lock in the current offer and exit the model).
# Utility: accepting offer s pays log(s) each period; rejecting pays b
#          (unemployment benefit), normalized so b < log(1).
# Transition (reject): uniform draw over all S wage bins (i.i.d. offer shock).
# Transition (accept): absorbing at current state (employment is permanent
#                      in the stylised version).
#
# CPS-calibration note: the S = 8 wage bins map onto the 8 earnings bins in
# cps_transitions_raw (< $300/wk through $1,800+/wk).

make_job_search_fixture <- function(S         = 8L,
                                    n_workers = 300L,
                                    n_periods = 24L,
                                    beta      = 0.95,
                                    b         = 0.3,   # log-scale unemployment benefit
                                    kappa     = 0.5,   # search cost (per-period)
                                    seed      = 42L) {
  K <- 2L   # reject = 1, accept = 2

  # Transition: reject → uniform re-draw over S bins
  #             accept → absorbing at current state
  P_rej <- Matrix::sparseMatrix(
    i    = rep(seq_len(S), each = S),
    j    = rep(seq_len(S), times = S),
    x    = rep(1.0 / S, S * S),
    dims = c(S, S)
  )
  P_acc <- Matrix::sparseMatrix(
    i = seq_len(S), j = seq_len(S), x = rep(1.0, S), dims = c(S, S)
  )
  P <- structure(
    list("reject" = P_rej, "accept" = P_acc),
    class         = c("ddcm_transitions", "list"),
    n_states      = S,
    n_actions     = K,
    action_levels = c("reject", "accept")
  )

  # Utility: u(s, reject) = b - kappa; u(s, accept) = log(s) per period
  util_fn_job <- function(theta, S, K) {
    cbind(
      rep(theta["b"] - theta["kappa"], S),   # reject: benefit − cost
      log(seq_len(S))                         # accept: log-wage
    )
  }

  theta_true <- c(b = b, kappa = kappa)
  util_mat   <- util_fn_job(theta_true, S, K)
  bel_true   <- bellman_operator(util_mat, P, beta = beta, engine = "r")
  ccp_true   <- bel_true$ccp

  set.seed(seed)
  sim <- vector("list", n_workers)
  for (i in seq_len(n_workers)) {
    s_cur   <- sample.int(S, 1L)
    states  <- integer(n_periods)
    actions <- integer(n_periods)
    for (tt in seq_len(n_periods)) {
      states[tt]  <- s_cur
      a           <- if (stats::runif(1L) < ccp_true[s_cur, 2L]) 2L else 1L
      actions[tt] <- a
      if (a == 2L) {
        s_cur <- s_cur   # absorbing on accept
      } else {
        s_cur <- sample.int(S, 1L)   # new uniform wage draw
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
    theta_true = theta_true,
    theta_init = c(b = 0.5, kappa = 0.3),
    P          = P,
    dt         = dt,
    util_fn    = util_fn_job,
    lower      = c(-Inf, 0),
    domain     = "labor"
  )
}

# ── Industrial organisation: Bresnahan-Reiss (1991) entry/exit ────────────────
#
# States: local market demand bin 1..S (binned from CBP establishment counts).
# Actions: 0 = exit / stay out,  1 = operate / enter.
# Utility: operating in market s earns pi(s) = delta * log(s) − FC if entering
#          anew, or delta * log(s) − SC if already in;  the state transitions
#          follow a mean-reverting AR(1) on log-demand.
#
# CBP-calibration note: S = 10 bins correspond to the deciles of the
# food-service (NAICS 722) establishment count distribution in cbp_entry_exit_raw.

make_entry_exit_fixture <- function(S        = 10L,
                                    n_markets = 200L,
                                    n_periods = 20L,
                                    beta     = 0.9,
                                    FC       = 1.5,    # fixed operating cost
                                    SC       = 0.3,    # sunk cost of entry
                                    delta    = 1.0,    # demand sensitivity
                                    seed     = 42L) {
  K <- 2L   # exit = 1, operate = 2

  # Transition: mean-reverting on log demand (tridiagonal)
  p_up   <- 0.3; p_stay <- 0.5; p_down <- 0.2
  rows0  <- integer(0); cols0 <- integer(0); vals0 <- numeric(0)
  for (s in seq_len(S)) {
    if (s == 1L) {
      rows0 <- c(rows0, s, s)
      cols0 <- c(cols0, s, s + 1L)
      vals0 <- c(vals0, p_stay + p_down, p_up)
    } else if (s == S) {
      rows0 <- c(rows0, s, s)
      cols0 <- c(cols0, s - 1L, s)
      vals0 <- c(vals0, p_down, p_stay + p_up)
    } else {
      rows0 <- c(rows0, s, s, s)
      cols0 <- c(cols0, s - 1L, s, s + 1L)
      vals0 <- c(vals0, p_down, p_stay, p_up)
    }
  }
  # Both actions share the same demand transition (exogenous demand shock)
  P_mkt  <- Matrix::sparseMatrix(i = rows0, j = cols0, x = vals0, dims = c(S, S))
  P <- structure(
    list("exit" = P_mkt, "operate" = P_mkt),
    class         = c("ddcm_transitions", "list"),
    n_states      = S,
    n_actions     = K,
    action_levels = c("exit", "operate")
  )

  util_fn_io <- function(theta, S, K) {
    profit <- theta["delta"] * log(seq_len(S)) - theta["FC"]
    cbind(
      rep(0.0, S),           # exit: normalised to zero
      profit                 # operate: variable profit minus fixed cost
    )
  }

  theta_true <- c(delta = delta, FC = FC)
  util_mat   <- util_fn_io(theta_true, S, K)
  bel_true   <- bellman_operator(util_mat, P, beta = beta, engine = "r")
  ccp_true   <- bel_true$ccp

  set.seed(seed)
  sim <- vector("list", n_markets)
  for (i in seq_len(n_markets)) {
    s_cur   <- sample.int(S, 1L)
    states  <- integer(n_periods)
    actions <- integer(n_periods)
    for (tt in seq_len(n_periods)) {
      states[tt]  <- s_cur
      a           <- if (stats::runif(1L) < ccp_true[s_cur, 2L]) 2L else 1L
      actions[tt] <- a
      # Demand transition
      probs <- as.numeric(P_mkt[s_cur, ])
      s_cur <- sample.int(S, 1L, prob = probs)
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
    theta_true = theta_true,
    theta_init = c(delta = 0.8, FC = 1.0),
    P          = P,
    dt         = dt,
    util_fn    = util_fn_io,
    lower      = c(0, 0),
    domain     = "io"
  )
}

# ── Household finance: Campbell-Cocco (2003) mortgage refinancing ─────────────
#
# States: (rate_spread_bin × seasoning_bin) — a 2-D grid flattened to 1-D.
#         rate_spread_bin: 1..n_spread discretised rate spread above APOR.
#         seasoning_bin: 1..n_season loan age group (new / mid / seasoned).
# Actions: 0 = keep current mortgage,  1 = refinance.
# Utility: u(s, keep) = 0; u(s, refi) = -cost + rate_spread_value(s).
# Transition: rate spread follows independent AR(1), seasoning advances.
#
# HMDA-calibration note: n_spread = 12 corresponds to the 12-bin discretisation
# of rate_spread in hmda_refi_raw (tenths of a percent, 0..-4.5pp+ above APOR).

make_refi_fixture <- function(n_spread  = 12L,
                              n_season  = 3L,
                              n_agents  = 500L,
                              n_months  = 36L,
                              beta      = 0.997,
                              cost      = 1.2,    # refinancing transaction cost
                              seed      = 42L) {
  S <- n_spread * n_season
  K <- 2L   # keep = 1, refi = 2

  # Helper: (spread_bin, season_bin) ↔ state index
  to_state <- function(sp, sn) (sn - 1L) * n_spread + sp

  # Rate-spread AR(1): rho = 0.8, gaussian innovations discretised to n_spread bins
  rho  <- 0.8
  p_up <- (1 - rho) / 2; p_stay_sp <- rho; p_dn <- (1 - rho) / 2

  build_P_action <- function() {
    rows <- integer(0); cols <- integer(0); vals <- numeric(0)
    for (sn in seq_len(n_season)) {
      for (sp in seq_len(n_spread)) {
        from <- to_state(sp, sn)
        sn_next <- min(sn + 1L, n_season)
        # Rate spread transitions
        for (sp_next in seq_len(n_spread)) {
          w <- if (sp_next == sp - 1L && sp > 1L)         p_dn
               else if (sp_next == sp)                    p_stay_sp
               else if (sp_next == sp + 1L && sp < n_spread) p_up
               else 0.0
          if (w > 0) {
            rows <- c(rows, from)
            cols <- c(cols, to_state(sp_next, sn_next))
            vals <- c(vals, w)
          }
        }
        # Edge corrections: absorb probability at boundaries
        if (sp == 1L) {
          to_idx <- to_state(1L, sn_next)
          rows <- c(rows, from); cols <- c(cols, to_idx)
          vals <- c(vals, p_dn)
        }
        if (sp == n_spread) {
          to_idx <- to_state(n_spread, sn_next)
          rows <- c(rows, from); cols <- c(cols, to_idx)
          vals <- c(vals, p_up)
        }
      }
    }
    # Collapse duplicate (i,j) pairs by summing
    df <- data.frame(i = rows, j = cols, x = vals)
    df <- stats::aggregate(x ~ i + j, df, sum)
    Matrix::sparseMatrix(i = df$i, j = df$j, x = df$x, dims = c(S, S))
  }

  # Refi resets seasoning to 1, spread to current best quote (bin n_spread)
  build_P_refi <- function() {
    Matrix::sparseMatrix(
      i    = seq_len(S),
      j    = rep(to_state(n_spread, 1L), S),
      x    = rep(1.0, S),
      dims = c(S, S)
    )
  }

  P_keep <- build_P_action()
  P_refi <- build_P_refi()
  P <- structure(
    list("keep" = P_keep, "refi" = P_refi),
    class         = c("ddcm_transitions", "list"),
    n_states      = S,
    n_actions     = K,
    action_levels = c("keep", "refi")
  )

  util_fn_refi <- function(theta, S, K) {
    spread_val <- rep(seq_len(n_spread) * 0.1, times = n_season)  # 0.1..n_spread*0.1
    cbind(
      rep(0.0, S),
      spread_val - theta["cost"]
    )
  }

  theta_true <- c(cost = cost)
  util_mat   <- util_fn_refi(theta_true, S, K)
  bel_true   <- bellman_operator(util_mat, P, beta = beta, engine = "r")
  ccp_true   <- bel_true$ccp

  set.seed(seed)
  sim <- vector("list", n_agents)
  for (i in seq_len(n_agents)) {
    sp0   <- sample.int(n_spread, 1L); sn0 <- 1L
    s_cur <- to_state(sp0, sn0)
    states  <- integer(n_months)
    actions <- integer(n_months)
    for (tt in seq_len(n_months)) {
      states[tt]  <- s_cur
      a           <- if (stats::runif(1L) < ccp_true[s_cur, 2L]) 2L else 1L
      actions[tt] <- a
      if (a == 2L) {
        s_cur <- to_state(n_spread, 1L)    # refi: reset to best-rate, new loan
      } else {
        probs <- as.numeric(P_keep[s_cur, ])
        s_cur <- sample.int(S, 1L, prob = probs / sum(probs))
      }
    }
    sim[[i]] <- data.table::data.table(
      id       = i,
      t        = seq_len(n_months),
      state_id = states,
      action   = actions
    )
  }
  dt <- data.table::rbindlist(sim)

  list(
    S          = S,
    K          = K,
    n_spread   = n_spread,
    n_season   = n_season,
    beta       = beta,
    theta_true = theta_true,
    theta_init = c(cost = 0.8),
    P          = P,
    dt         = dt,
    util_fn    = util_fn_refi,
    lower      = c(0),
    domain     = "finance"
  )
}

# ── Banking: liquidity-tier model ────────────────────────────────────────────
#
# States: discrete liquidity ratio bins 1..S  (securities-to-assets quintiles
#         from fdic_banks_raw, S = 5 tiers from illiquid to highly liquid).
# Actions: 1 = reduce liquidity buffer (lend more), 2 = maintain, 3 = build.
# Utility: each action has a linear flow payoff in the current liquidity tier.
# Transition: ordered logit-style mean-reversion in liquidity tier.
#
# FDIC-calibration: S = 5 maps onto quintiles of securities/assets in panel.

make_bank_liquidity_fixture <- function(S        = 5L,
                                        n_banks  = 120L,
                                        n_quarters = 28L,
                                        beta     = 0.97,
                                        seed     = 42L) {
  K <- 3L   # reduce, maintain, build

  # Transition: tridiagonal, action shifts the drift
  make_bank_P <- function(drift) {
    rows <- integer(0); cols <- integer(0); vals <- numeric(0)
    p_up <- 0.25 + drift; p_dn <- 0.25 - drift; p_st <- 0.5
    for (s in seq_len(S)) {
      if (s == 1L) {
        rows <- c(rows, s, s)
        cols <- c(cols, 1L, 2L)
        vals <- c(vals, p_st + p_dn, p_up)
      } else if (s == S) {
        rows <- c(rows, s, s)
        cols <- c(cols, S - 1L, S)
        vals <- c(vals, p_dn, p_st + p_up)
      } else {
        rows <- c(rows, s, s, s)
        cols <- c(cols, s - 1L, s, s + 1L)
        vals <- c(vals, p_dn, p_st, p_up)
      }
    }
    Matrix::sparseMatrix(i = rows, j = cols, x = vals, dims = c(S, S))
  }

  P_reduce   <- make_bank_P(drift = -0.10)   # drift down (lend out)
  P_maintain <- make_bank_P(drift =  0.00)
  P_build    <- make_bank_P(drift =  0.10)   # drift up (hoard liquidity)

  P <- structure(
    list("reduce" = P_reduce, "maintain" = P_maintain, "build" = P_build),
    class         = c("ddcm_transitions", "list"),
    n_states      = S,
    n_actions     = K,
    action_levels = c("reduce", "maintain", "build")
  )

  # Utility: lending (reduce) earns spread − reg penalty if low;
  #          building earns regulatory buffer premium at high s.
  util_fn_bank <- function(theta, S, K) {
    s_idx <- seq_len(S)
    cbind(
      theta["spread"] * s_idx - theta["reg"] * (S + 1L - s_idx),  # reduce
      rep(0.0, S),                                                  # maintain (baseline)
      theta["buf_prem"] * s_idx                                     # build
    )
  }

  theta_true <- c(spread = 0.5, reg = 0.8, buf_prem = 0.2)
  util_mat   <- util_fn_bank(theta_true, S, K)
  bel_true   <- bellman_operator(util_mat, P, beta = beta, engine = "r")
  ccp_true   <- bel_true$ccp

  set.seed(seed)
  sim <- vector("list", n_banks)
  P_list <- list(P_reduce, P_maintain, P_build)
  for (i in seq_len(n_banks)) {
    s_cur <- sample.int(S, 1L)
    states  <- integer(n_quarters)
    actions <- integer(n_quarters)
    for (tt in seq_len(n_quarters)) {
      states[tt] <- s_cur
      a <- sample.int(K, 1L, prob = ccp_true[s_cur, ])
      actions[tt] <- a
      probs <- as.numeric(P_list[[a]][s_cur, ])
      s_cur <- sample.int(S, 1L, prob = probs)
    }
    sim[[i]] <- data.table::data.table(
      id       = i,
      t        = seq_len(n_quarters),
      state_id = states,
      action   = actions
    )
  }
  dt <- data.table::rbindlist(sim)

  list(
    S          = S,
    K          = K,
    beta       = beta,
    theta_true = theta_true,
    theta_init = c(spread = 0.3, reg = 0.5, buf_prem = 0.1),
    P          = P,
    dt         = dt,
    util_fn    = util_fn_bank,
    lower      = c(-Inf, 0, 0),
    domain     = "banking"
  )
}

# ── Energy: equipment-upgrade DDC ────────────────────────────────────────────
#
# States: heating equipment age bin × fuel type → flattened state 1..(S_age × S_fuel).
#         Simplified to 1-D with S = 9 vintage bins (matching RECS YEARMADERANGE).
# Actions: 1 = keep current equipment,  2 = upgrade (sunk cost, energy savings).
# Utility: keeping pays - depreciation_rate * age_bin;
#          upgrading pays - capex + future_savings * (S - 1).
#
# RECS-calibration: S = 9 bins map to the nine YEARMADERANGE categories in
# recs_energy_raw (pre-1950 through 2010+).

make_energy_fixture <- function(S         = 9L,
                                n_hh      = 400L,
                                n_periods = 30L,
                                beta      = 0.96,
                                capex     = 2.0,    # upfront equipment cost
                                savings   = 0.4,    # annual energy savings coeff
                                seed      = 42L) {
  K <- 2L   # keep = 1, upgrade = 2

  # Transition: keep → age by 1 (absorbing at oldest bin)
  #             upgrade → reset to newest (bin 1)
  P_keep <- Matrix::sparseMatrix(
    i    = c(seq_len(S - 1L), S),
    j    = c(2L:S, S),
    x    = rep(1.0, S),
    dims = c(S, S)
  )
  P_upg  <- Matrix::sparseMatrix(
    i = seq_len(S), j = rep(1L, S), x = rep(1.0, S), dims = c(S, S)
  )
  P <- structure(
    list("keep" = P_keep, "upgrade" = P_upg),
    class         = c("ddcm_transitions", "list"),
    n_states      = S,
    n_actions     = K,
    action_levels = c("keep", "upgrade")
  )

  util_fn_energy <- function(theta, S, K) {
    age_cost <- -seq_len(S) * 0.1          # linearly rising maintenance cost
    cbind(
      age_cost,                             # keep: rising depreciation cost
      rep(-theta["capex"] + theta["savings"] * (S - 1L) * 0.1, S)  # upgrade
    )
  }

  theta_true <- c(capex = capex, savings = savings)
  util_mat   <- util_fn_energy(theta_true, S, K)
  bel_true   <- bellman_operator(util_mat, P, beta = beta, engine = "r")
  ccp_true   <- bel_true$ccp

  set.seed(seed)
  sim <- vector("list", n_hh)
  for (i in seq_len(n_hh)) {
    s_cur <- sample.int(S, 1L)
    states  <- integer(n_periods)
    actions <- integer(n_periods)
    for (tt in seq_len(n_periods)) {
      states[tt]  <- s_cur
      a           <- if (stats::runif(1L) < ccp_true[s_cur, 2L]) 2L else 1L
      actions[tt] <- a
      s_cur <- if (a == 2L) 1L else min(s_cur + 1L, S)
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
    theta_true = theta_true,
    theta_init = c(capex = 1.5, savings = 0.3),
    P          = P,
    dt         = dt,
    util_fn    = util_fn_energy,
    lower      = c(0, 0),
    domain     = "energy"
  )
}
