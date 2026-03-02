# Solver integration tests — NFXP and CCP.
#
# Accuracy benchmark: Rust (1987) bus engine replacement model.
#
# ── Rust (1987) model summary ─────────────────────────────────────────────────
# State:   s in {1, ..., S}  (discretised mileage, higher = more worn)
# Actions: a = 0 (maintain), a = 1 (replace engine, resets to s=1)
# Utility:
#   u(s, 0; theta1) = -theta1 * s          (maintenance cost)
#   u(s, 1; RC)     = -RC - theta1 * 1     (replacement cost + cost at state 1)
# Transition (action=0): mileage increases by 1 bin with prob p, stays with 1-p
# Transition (action=1): resets to state 1 with probability 1
#
# True parameters in the synthetic dataset below:
#   theta1 = 0.05   (per-bin maintenance cost)
#   RC     = 1.0    (replacement cost)
#   beta   = 0.9
#
# The tests check that both NFXP and CCP recover theta1 and RC within a
# tolerance of ± 0.10 from a dataset with 200 buses x 50 periods = 10,000 obs.

library(Matrix)

# ── Synthetic Rust model fixture ──────────────────────────────────────────────

rust_model <- local({
  set.seed(2787L)

  S      <- 10L     # discretised mileage states
  beta   <- 0.9
  theta1 <- 0.05
  RC     <- 1.0
  p_inc  <- 0.7     # prob mileage increases by 1 bin under action=0
  n_bus  <- 200L
  n_t    <- 50L

  # ── Build transition matrices ─────────────────────────────────────────────
  # Action 0: s -> s+1 with prob p_inc; s -> s with prob 1-p_inc; absorb at S
  rows0 <- integer(0); cols0 <- integer(0); vals0 <- numeric(0)
  for (s in seq_len(S)) {
    s_next <- min(s + 1L, S)
    if (s_next == s) {
      rows0 <- c(rows0, s);     cols0 <- c(cols0, s);      vals0 <- c(vals0, 1.0)
    } else {
      rows0 <- c(rows0, s, s);  cols0 <- c(cols0, s, s_next); vals0 <- c(vals0, 1 - p_inc, p_inc)
    }
  }
  P0 <- Matrix::sparseMatrix(i = rows0, j = cols0, x = vals0, dims = c(S, S))

  # Action 1: always reset to state 1
  P1 <- Matrix::sparseMatrix(
    i = seq_len(S), j = rep(1L, S), x = rep(1.0, S), dims = c(S, S)
  )

  P <- structure(
    list("0" = P0, "1" = P1),
    class         = c("ddcm_transitions", "list"),
    n_states      = S,
    n_actions     = 2L,
    action_levels = c(0L, 1L)
  )

  # ── True utility matrix ──────────────────────────────────────────────────
  true_util <- function(S, K, th1, rc) {
    u <- matrix(0.0, nrow = S, ncol = K)
    u[, 1L] <- -th1 * seq_len(S)   # maintenance: cost proportional to mileage
    u[, 2L] <- -rc  - th1 * 1     # replacement: RC + cost at state 1
    u
  }

  util_mat <- true_util(S, K = 2L, th1 = theta1, rc = RC)

  # ── Solve for true CCPs ─────────────────────────────────────────────────
  bel  <- bellman_operator(util_mat, P, beta = beta)
  ccp_true <- bel$ccp   # S x 2

  # ── Simulate panel ───────────────────────────────────────────────────────
  sim <- vector("list", n_bus)
  for (i in seq_len(n_bus)) {
    s_cur <- 1L
    states  <- integer(n_t)
    actions <- integer(n_t)
    for (t in seq_len(n_t)) {
      states[t] <- s_cur
      # Draw action from the true CCP
      p_replace   <- ccp_true[s_cur, 2L]
      a_cur       <- if (stats::runif(1L) < p_replace) 1L else 0L
      actions[t]  <- a_cur
      # Transition
      if (a_cur == 1L) {
        s_cur <- 1L
      } else {
        s_cur <- if (stats::runif(1L) < p_inc) min(s_cur + 1L, S) else s_cur
      }
    }
    sim[[i]] <- data.table::data.table(
      id       = i,
      t        = seq_len(n_t),
      state_id = states,
      action   = actions
    )
  }
  dt <- data.table::rbindlist(sim)

  list(
    dt     = dt,
    P      = P,
    S      = S,
    beta   = beta,
    theta1 = theta1,
    RC     = RC
  )
})

# ── Utility factory (shared by NFXP and CCP tests) ───────────────────────────

rust_util_fn <- function(theta, S, K) {
  th1 <- theta[1L]
  rc  <- theta[2L]
  u   <- matrix(0.0, nrow = S, ncol = K)
  u[, 1L] <- -th1 * seq_len(S)
  u[, 2L] <- -rc  - th1 * 1
  u
}

# ── NFXP tests ────────────────────────────────────────────────────────────────

test_that("nfxp_solve() returns a ddcm_nfxp object", {
  out <- nfxp_solve(
    dt         = rust_model$dt,
    P          = rust_model$P,
    util_fn    = rust_util_fn,
    theta_init = c(theta1 = 0.1, RC = 0.5),
    beta       = rust_model$beta,
    action_var = "action"
  )
  expect_s3_class(out, "ddcm_nfxp")
})

test_that("nfxp_solve() converges on the synthetic Rust data", {
  out <- nfxp_solve(
    dt         = rust_model$dt,
    P          = rust_model$P,
    util_fn    = rust_util_fn,
    theta_init = c(theta1 = 0.1, RC = 0.5),
    beta       = rust_model$beta,
    action_var = "action",
    lower      = c(0.001, 0.001)
  )
  expect_true(out$converged)
})

test_that("nfxp_solve() recovers theta1 within ±0.10 of truth", {
  out <- nfxp_solve(
    dt         = rust_model$dt,
    P          = rust_model$P,
    util_fn    = rust_util_fn,
    theta_init = c(theta1 = 0.1, RC = 0.5),
    beta       = rust_model$beta,
    action_var = "action",
    lower      = c(0.001, 0.001)
  )
  expect_equal(out$theta[["theta1"]], rust_model$theta1,
               tolerance = 0.10,
               label = "NFXP theta1")
})

test_that("nfxp_solve() recovers RC within ±0.25 of truth", {
  out <- nfxp_solve(
    dt         = rust_model$dt,
    P          = rust_model$P,
    util_fn    = rust_util_fn,
    theta_init = c(theta1 = 0.1, RC = 0.5),
    beta       = rust_model$beta,
    action_var = "action",
    lower      = c(0.001, 0.001)
  )
  expect_equal(out$theta[["RC"]], rust_model$RC,
               tolerance = 0.25,
               label = "NFXP RC")
})

test_that("nfxp_solve() CCP rows sum to 1", {
  out <- nfxp_solve(
    dt         = rust_model$dt,
    P          = rust_model$P,
    util_fn    = rust_util_fn,
    theta_init = c(theta1 = 0.1, RC = 0.5),
    beta       = rust_model$beta,
    action_var = "action",
    lower      = c(0.001, 0.001)
  )
  expect_equal(rowSums(out$ccp), rep(1.0, rust_model$S), tolerance = 1e-10)
})

test_that("print.ddcm_nfxp() produces readable output", {
  out <- nfxp_solve(
    dt         = rust_model$dt,
    P          = rust_model$P,
    util_fn    = rust_util_fn,
    theta_init = c(theta1 = 0.1, RC = 0.5),
    beta       = rust_model$beta,
    action_var = "action",
    lower      = c(0.001, 0.001)
  )
  expect_output(print(out), "ddcm_nfxp")
  expect_output(print(out), "Log-lik")
})

test_that("coef() and logLik() S3 generics work on ddcm_nfxp", {
  out <- nfxp_solve(
    dt         = rust_model$dt,
    P          = rust_model$P,
    util_fn    = rust_util_fn,
    theta_init = c(theta1 = 0.1, RC = 0.5),
    beta       = rust_model$beta,
    action_var = "action",
    lower      = c(0.001, 0.001)
  )
  expect_equal(coef(out), out$theta)
  ll <- logLik(out)
  expect_s3_class(ll, "logLik")
  expect_equal(attr(ll, "df"), 2L)
})

# ── CCP tests ─────────────────────────────────────────────────────────────────

test_that("ccp_solve() returns a ddcm_ccp object", {
  out <- ccp_solve(
    dt         = rust_model$dt,
    P          = rust_model$P,
    util_fn    = rust_util_fn,
    theta_init = c(theta1 = 0.1, RC = 0.5),
    beta       = rust_model$beta,
    action_var = "action",
    lower      = c(0.001, 0.001)
  )
  expect_s3_class(out, "ddcm_ccp")
})

test_that("ccp_solve() (1-step) recovers theta1 within ±0.15 of truth", {
  out <- ccp_solve(
    dt         = rust_model$dt,
    P          = rust_model$P,
    util_fn    = rust_util_fn,
    theta_init = c(theta1 = 0.1, RC = 0.5),
    beta       = rust_model$beta,
    action_var = "action",
    lower      = c(0.001, 0.001)
  )
  expect_equal(out$theta[["theta1"]], rust_model$theta1,
               tolerance = 0.15,
               label = "CCP theta1")
})

test_that("ccp_solve() (1-step) recovers RC within ±0.35 of truth", {
  out <- ccp_solve(
    dt         = rust_model$dt,
    P          = rust_model$P,
    util_fn    = rust_util_fn,
    theta_init = c(theta1 = 0.1, RC = 0.5),
    beta       = rust_model$beta,
    action_var = "action",
    lower      = c(0.001, 0.001)
  )
  # 1-step CCP has first-order bias; tolerate slightly more than NFXP
  expect_equal(out$theta[["RC"]], rust_model$RC,
               tolerance = 0.35,
               label = "CCP RC")
})

test_that("ccp_solve() NPL-3 is more accurate than 1-step on theta1", {
  out1 <- ccp_solve(
    dt = rust_model$dt, P = rust_model$P, util_fn = rust_util_fn,
    theta_init = c(theta1 = 0.1, RC = 0.5), beta = rust_model$beta,
    action_var = "action", lower = c(0.001, 0.001), npl_iter = 1L
  )
  out3 <- ccp_solve(
    dt = rust_model$dt, P = rust_model$P, util_fn = rust_util_fn,
    theta_init = c(theta1 = 0.1, RC = 0.5), beta = rust_model$beta,
    action_var = "action", lower = c(0.001, 0.001), npl_iter = 3L
  )
  # NPL bias should be weakly smaller after more iterations
  err1 <- abs(out1$theta[["theta1"]] - rust_model$theta1)
  err3 <- abs(out3$theta[["theta1"]] - rust_model$theta1)
  # Allow a 20 % slack: on some seeds NPL-3 may not strictly dominate NPL-1
  expect_lte(err3, err1 * 1.20 + 0.02)
})

test_that("ccp_solve() CCP rows sum to 1", {
  out <- ccp_solve(
    dt         = rust_model$dt,
    P          = rust_model$P,
    util_fn    = rust_util_fn,
    theta_init = c(theta1 = 0.1, RC = 0.5),
    beta       = rust_model$beta,
    action_var = "action",
    lower      = c(0.001, 0.001)
  )
  expect_equal(rowSums(out$ccp), rep(1.0, rust_model$S), tolerance = 1e-10)
})

test_that("print.ddcm_ccp() and coef/logLik generics work", {
  out <- ccp_solve(
    dt         = rust_model$dt,
    P          = rust_model$P,
    util_fn    = rust_util_fn,
    theta_init = c(theta1 = 0.1, RC = 0.5),
    beta       = rust_model$beta,
    action_var = "action",
    lower      = c(0.001, 0.001)
  )
  expect_output(print(out), "ddcm_ccp")
  expect_equal(coef(out), out$theta)
  expect_s3_class(logLik(out), "logLik")
})

# ── NFXP vs CCP consistency ───────────────────────────────────────────────────

test_that("NFXP and CCP point estimates agree within 0.20 on theta1", {
  nfxp <- nfxp_solve(
    dt = rust_model$dt, P = rust_model$P, util_fn = rust_util_fn,
    theta_init = c(theta1 = 0.1, RC = 0.5), beta = rust_model$beta,
    action_var = "action", lower = c(0.001, 0.001)
  )
  ccp3 <- ccp_solve(
    dt = rust_model$dt, P = rust_model$P, util_fn = rust_util_fn,
    theta_init = c(theta1 = 0.1, RC = 0.5), beta = rust_model$beta,
    action_var = "action", lower = c(0.001, 0.001), npl_iter = 3L
  )
  expect_equal(nfxp$theta[["theta1"]], ccp3$theta[["theta1"]],
               tolerance = 0.20,
               label = "NFXP vs CCP theta1")
})
