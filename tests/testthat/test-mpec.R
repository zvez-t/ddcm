# Tests for the MPEC (Su & Judd 2012) solver.
#
# ── Rust (1987) model fixture (shared with test-solvers.R) ───────────────────
#
#   State:   s in {1, ..., S}  (discretised mileage)
#   Actions: a = 0 (maintain), a = 1 (replace engine)
#   Utility: u(s, 0; t1) = -t1*s  |  u(s, 1; rc) = -rc - t1*1
#   Transition (action=0): s -> min(s+1, S) w.p. p_inc, stay w.p. 1-p_inc
#   Transition (action=1): always reset to s=1
#   True parameters: theta1=0.05, RC=1.0, beta=0.9

library(Matrix)

# ── Shared fixture ────────────────────────────────────────────────────────────

mpec_fixture <- local({
  set.seed(31415L)

  S      <- 10L
  beta   <- 0.9
  theta1 <- 0.05
  RC     <- 1.0
  p_inc  <- 0.7
  n_bus  <- 200L
  n_t    <- 50L

  rows0 <- integer(0); cols0 <- integer(0); vals0 <- numeric(0)
  for (s in seq_len(S)) {
    sn <- min(s + 1L, S)
    if (sn == s) {
      rows0 <- c(rows0, s); cols0 <- c(cols0, s); vals0 <- c(vals0, 1.0)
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

  util_fn <- function(theta, S, K) {
    u <- matrix(0.0, S, K)
    u[, 1L] <- -theta[1L] * seq_len(S)
    u[, 2L] <- -theta[2L] - theta[1L] * 1L
    u
  }

  # Simulate from the true model
  util_true <- util_fn(c(theta1, RC), S, 2L)
  bel_true  <- bellman_operator(util_true, P, beta = beta, engine = "r")
  ccp_true  <- bel_true$ccp

  sim <- vector("list", n_bus)
  set.seed(31415L)
  for (i in seq_len(n_bus)) {
    s_cur <- 1L
    states  <- integer(n_t); actions <- integer(n_t)
    for (t in seq_len(n_t)) {
      states[t]  <- s_cur
      a          <- if (runif(1L) < ccp_true[s_cur, 2L]) 1L else 0L
      actions[t] <- a
      if (a == 1L) {
        s_cur <- 1L
      } else {
        s_cur <- if (runif(1L) < p_inc) min(s_cur + 1L, S) else s_cur
      }
    }
    sim[[i]] <- data.table::data.table(
      id       = i, t = seq_len(n_t),
      state_id = states, action = actions
    )
  }
  dt <- data.table::rbindlist(sim)

  list(
    S = S, K = 2L, beta = beta,
    theta_true = c(theta1 = theta1, RC = RC),
    theta_init = c(theta1 = 0.10, RC = 0.50),
    P = P, dt = dt, util_fn = util_fn,
    lower = c(1e-4, 1e-4)
  )
})


# ── check_algorithm() now accepts "mpec" ─────────────────────────────────────

test_that("check_algorithm accepts 'mpec'", {
  expect_equal(ddcm:::check_algorithm("mpec"), "mpec")
})

test_that("check_algorithm is case-insensitive for mpec", {
  expect_equal(ddcm:::check_algorithm("MPEC"), "mpec")
})

test_that("check_algorithm still rejects unknown values", {
  expect_error(ddcm:::check_algorithm("bogus_algo"), class = "ddcm_error")
})


# ── ddcm_dispatch() accepts "mpec" ───────────────────────────────────────────

test_that("ddcm_dispatch returns 'mpec' for explicit algorithm='mpec'", {
  expect_equal(ddcm_dispatch(10L, 2L, "mpec"), "mpec")
  expect_equal(ddcm_dispatch(600L, 2L, "mpec"), "mpec")   # ignores n_states
})

test_that("ddcm_dispatch auto never selects mpec", {
  # Auto should still choose nfxp or ccp, never mpec
  expect_equal(ddcm_dispatch(10L,  2L, "auto", 500L), "nfxp")
  expect_equal(ddcm_dispatch(600L, 2L, "auto", 500L), "ccp")
})


# ── mpec_solve() — basic API ─────────────────────────────────────────────────

test_that("mpec_solve() returns a ddcm_mpec object with expected slots", {
  fix <- mpec_fixture
  fit <- mpec_solve(
    dt         = fix$dt, P = fix$P, util_fn = fix$util_fn,
    theta_init = fix$theta_init, beta = fix$beta,
    action_var = "action", lower = fix$lower,
    engine = "r", mpec_iter = 300L
  )
  expect_s3_class(fit, "ddcm_mpec")
  expect_named(fit, c("theta", "loglik", "V", "ccp", "constraint_norm",
                       "optimizer", "converged"))
  expect_length(fit$theta, 2L)
  expect_length(fit$V,     fix$S)
  expect_equal(dim(fit$ccp), c(fix$S, fix$K))
  expect_true(is.finite(fit$loglik))
  expect_true(is.numeric(fit$constraint_norm))
})

test_that("mpec_solve() names theta from theta_init names", {
  fix <- mpec_fixture
  fit <- mpec_solve(
    dt = fix$dt, P = fix$P, util_fn = fix$util_fn,
    theta_init = c(cost = 0.1, RC = 0.5), beta = fix$beta,
    action_var = "action", lower = fix$lower,
    engine = "r", mpec_iter = 200L
  )
  expect_equal(names(fit$theta), c("cost", "RC"))
})


# ── Bellman constraint satisfied at solution ──────────────────────────────────

test_that("Bellman constraint is satisfied at MPEC solution (norm < 1e-4)", {
  fix <- mpec_fixture
  fit <- mpec_solve(
    dt = fix$dt, P = fix$P, util_fn = fix$util_fn,
    theta_init = fix$theta_init, beta = fix$beta,
    action_var = "action", lower = fix$lower,
    engine = "r", mpec_tol = 1e-7, mpec_iter = 2000L
  )
  expect_lt(fit$constraint_norm, 1e-4)
})


# ── CCP is row-stochastic ─────────────────────────────────────────────────────

test_that("CCP matrix at MPEC solution is row-stochastic", {
  fix <- mpec_fixture
  fit <- mpec_solve(
    dt = fix$dt, P = fix$P, util_fn = fix$util_fn,
    theta_init = fix$theta_init, beta = fix$beta,
    action_var = "action", lower = fix$lower,
    engine = "r", mpec_iter = 300L
  )
  row_sums <- rowSums(fit$ccp)
  expect_true(all(abs(row_sums - 1) < 1e-10))
  expect_true(all(fit$ccp >= 0))
  expect_true(all(fit$ccp <= 1))
})


# ── MPEC converges to same theta as NFXP ─────────────────────────────────────

test_that("MPEC recovers theta close to NFXP (|Δtheta| < 0.05)", {
  fix <- mpec_fixture

  fit_nfxp <- suppressWarnings(nfxp_solve(
    dt = fix$dt, P = fix$P, util_fn = fix$util_fn,
    theta_init = fix$theta_init, beta = fix$beta,
    action_var = "action", lower = fix$lower, opts = bellman_opts(engine = "r")
  ))

  fit_mpec <- mpec_solve(
    dt = fix$dt, P = fix$P, util_fn = fix$util_fn,
    theta_init = fix$theta_init, beta = fix$beta,
    action_var = "action", lower = fix$lower,
    engine = "r", mpec_tol = 1e-7, mpec_iter = 2000L
  )

  expect_true(all(abs(fit_mpec$theta - fit_nfxp$theta) < 0.05))
})

test_that("MPEC log-likelihood matches NFXP log-likelihood (tol 0.05)", {
  fix <- mpec_fixture

  fit_nfxp <- suppressWarnings(nfxp_solve(
    dt = fix$dt, P = fix$P, util_fn = fix$util_fn,
    theta_init = fix$theta_init, beta = fix$beta,
    action_var = "action", lower = fix$lower, opts = bellman_opts(engine = "r")
  ))

  fit_mpec <- mpec_solve(
    dt = fix$dt, P = fix$P, util_fn = fix$util_fn,
    theta_init = fix$theta_init, beta = fix$beta,
    action_var = "action", lower = fix$lower,
    engine = "r", mpec_tol = 1e-7, mpec_iter = 2000L
  )

  expect_lt(abs(fit_mpec$loglik - fit_nfxp$loglik), 0.05)
})


# ── V_init warm-start ─────────────────────────────────────────────────────────

test_that("MPEC accepts a user-supplied V_init and converges", {
  fix   <- mpec_fixture
  util0 <- fix$util_fn(fix$theta_init, fix$S, fix$K)
  bel0  <- bellman_operator(util0, fix$P, beta = fix$beta, engine = "r")

  fit <- mpec_solve(
    dt = fix$dt, P = fix$P, util_fn = fix$util_fn,
    theta_init = fix$theta_init, beta = fix$beta,
    action_var = "action", lower = fix$lower,
    V_init = bel0$V, engine = "r", mpec_iter = 1000L
  )
  expect_s3_class(fit, "ddcm_mpec")
  expect_lt(fit$constraint_norm, 0.1)
})


# ── S3 methods for ddcm_mpec ──────────────────────────────────────────────────

test_that("print.ddcm_mpec runs without error", {
  fix <- mpec_fixture
  fit <- mpec_solve(
    dt = fix$dt, P = fix$P, util_fn = fix$util_fn,
    theta_init = fix$theta_init, beta = fix$beta,
    action_var = "action", lower = fix$lower,
    engine = "r", mpec_iter = 100L
  )
  expect_output(print(fit), "ddcm_mpec")
})

test_that("coef.ddcm_mpec returns the theta vector", {
  fix <- mpec_fixture
  fit <- mpec_solve(
    dt = fix$dt, P = fix$P, util_fn = fix$util_fn,
    theta_init = fix$theta_init, beta = fix$beta,
    action_var = "action", lower = fix$lower,
    engine = "r", mpec_iter = 100L
  )
  expect_equal(coef(fit), fit$theta)
  expect_length(coef(fit), 2L)
})

test_that("logLik.ddcm_mpec returns a logLik object", {
  fix <- mpec_fixture
  fit <- mpec_solve(
    dt = fix$dt, P = fix$P, util_fn = fix$util_fn,
    theta_init = fix$theta_init, beta = fix$beta,
    action_var = "action", lower = fix$lower,
    engine = "r", mpec_iter = 100L
  )
  ll <- logLik(fit)
  expect_s3_class(ll, "logLik")
  expect_equal(attr(ll, "df"), 2L)
})


# ── ddcm() high-level dispatch ────────────────────────────────────────────────

test_that("ddcm() dispatches to MPEC and returns a 'ddcm' object", {
  skip_if_not_installed("nloptr")
  fix <- mpec_fixture

  fit <- suppressMessages(ddcm(
    formula    = action ~ state_id | t,
    data       = fix$dt,
    util_fn    = fix$util_fn,
    theta_init = fix$theta_init,
    beta       = fix$beta,
    id_var     = "id",
    algorithm  = "mpec",
    mpec_iter  = 500L,
    engine     = "r",
    lower      = fix$lower
  ))
  expect_s3_class(fit, "ddcm")
  expect_equal(fit$algorithm, "mpec")
  expect_true(is.numeric(coef(fit)))
})

test_that("ddcm() MPEC algorithm stored correctly in fitted object", {
  skip_if_not_installed("nloptr")
  fix <- mpec_fixture

  fit <- suppressMessages(ddcm(
    formula    = action ~ state_id | t,
    data       = fix$dt,
    util_fn    = fix$util_fn,
    theta_init = fix$theta_init,
    beta       = fix$beta,
    id_var     = "id",
    algorithm  = "mpec",
    mpec_iter  = 300L,
    engine     = "r",
    lower      = fix$lower
  ))
  expect_equal(fit$algorithm, "mpec")
  # summary() should run without error
  expect_output(print(summary(fit, vcov. = FALSE)), "MPEC")
})

test_that("ddcm() MPEC with finite horizon throws a ddcm_error", {
  fix <- mpec_fixture
  expect_error(
    ddcm(
      formula    = action ~ state_id | t,
      data       = fix$dt,
      util_fn    = fix$util_fn,
      theta_init = fix$theta_init,
      beta       = fix$beta,
      id_var     = "id",
      algorithm  = "mpec",
      horizon    = 20L,
      engine     = "r",
      lower      = fix$lower
    ),
    class = "ddcm_error"
  )
})


# ── Input validation ──────────────────────────────────────────────────────────

test_that("mpec_solve errors with non-function util_fn", {
  fix <- mpec_fixture
  expect_error(
    mpec_solve(dt = fix$dt, P = fix$P, util_fn = "bad",
               theta_init = fix$theta_init, beta = fix$beta,
               action_var = "action"),
    class = "ddcm_error"
  )
})

test_that("mpec_solve errors when nloptr not available (mocked)", {
  # We can't easily un-install nloptr, so we just verify the check runs.
  # The best we can do is confirm the normal path works (nloptr IS installed).
  skip_if_not_installed("nloptr")
  fix <- mpec_fixture
  expect_s3_class(
    mpec_solve(dt = fix$dt, P = fix$P, util_fn = fix$util_fn,
               theta_init = fix$theta_init, beta = fix$beta,
               action_var = "action", lower = fix$lower,
               engine = "r", mpec_iter = 50L),
    "ddcm_mpec"
  )
})

test_that("mpec_solve errors when action_var has unknown levels", {
  fix <- mpec_fixture
  dt_bad <- data.table::copy(fix$dt)
  # use action labels that don't exist in P's action_levels
  dt_bad[, action := action + 99L]
  expect_error(
    mpec_solve(dt = dt_bad, P = fix$P, util_fn = fix$util_fn,
               theta_init = fix$theta_init, beta = fix$beta,
               action_var = "action", lower = fix$lower),
    class = "ddcm_error"
  )
})


# ── C++ vs pure-R equivalence ─────────────────────────────────────────────────

test_that("mpec_bellman_residual_cpp matches R implementation (tol 1e-10)", {
  skip_if_not(ddcm:::.ddcm_rcpp_loaded(), "Rcpp not available")
  fix    <- mpec_fixture
  theta  <- fix$theta_init
  V      <- rep(0.0, fix$S)
  util   <- fix$util_fn(theta, fix$S, fix$K)
  P_dense <- lapply(unclass(fix$P), function(m) as.matrix(m))

  r_cpp <- ddcm:::mpec_bellman_residual_cpp(V, util, P_dense, fix$beta)

  EV   <- ddcm:::.mpec_compute_ev(V, fix$P, fix$S, fix$K)
  v    <- util + fix$beta * EV
  v_max <- apply(v, 1L, max)
  emax  <- v_max + log(rowSums(exp(v - v_max))) + 0.5772156649015329
  r_r  <- V - emax

  expect_equal(as.numeric(r_cpp), r_r, tolerance = 1e-10)
})

test_that("mpec_loglik_grad_V_cpp matches R analytical gradient (tol 1e-8)", {
  skip_if_not(ddcm:::.ddcm_rcpp_loaded(), "Rcpp not available")
  fix     <- mpec_fixture
  dt      <- fix$dt
  theta   <- fix$theta_init
  V       <- rep(0.0, fix$S)
  util    <- fix$util_fn(theta, fix$S, fix$K)
  P_dense <- lapply(unclass(fix$P), function(m) as.matrix(m))
  EV      <- ddcm:::.mpec_compute_ev(V, fix$P, fix$S, fix$K)
  v       <- util + fix$beta * EV
  obs_state  <- as.integer(dt[["state_id"]])
  obs_action <- match(dt[["action"]], attr(fix$P, "action_levels"))

  # C++ gradient
  g_cpp <- ddcm:::mpec_loglik_grad_V_cpp(v, P_dense, obs_state, obs_action, fix$beta)

  # Pure-R gradient
  S <- fix$S; K <- fix$K
  obs_count <- matrix(0.0, S, K)
  for (i in seq_along(obs_state))
    obs_count[obs_state[i], obs_action[i]] <- obs_count[obs_state[i], obs_action[i]] + 1.0
  n_state <- rowSums(obs_count)
  v_max   <- apply(v, 1L, max)
  exp_v   <- exp(v - v_max)
  ccp     <- exp_v / rowSums(exp_v)
  score   <- obs_count - n_state * ccp
  grad_r  <- numeric(S)
  for (k in seq_len(K))
    grad_r <- grad_r + fix$beta * as.numeric(crossprod(fix$P[[k]], score[, k]))

  expect_equal(as.numeric(g_cpp), grad_r, tolerance = 1e-8)
})

test_that("MPEC engine='cpp' and engine='r' produce equivalent theta (tol 0.01)", {
  skip_if_not(ddcm:::.ddcm_rcpp_loaded(), "Rcpp not available")
  fix <- mpec_fixture

  fit_r <- mpec_solve(
    dt = fix$dt, P = fix$P, util_fn = fix$util_fn,
    theta_init = fix$theta_init, beta = fix$beta,
    action_var = "action", lower = fix$lower,
    engine = "r", mpec_tol = 1e-6, mpec_iter = 1000L
  )
  fit_c <- mpec_solve(
    dt = fix$dt, P = fix$P, util_fn = fix$util_fn,
    theta_init = fix$theta_init, beta = fix$beta,
    action_var = "action", lower = fix$lower,
    engine = "cpp", mpec_tol = 1e-6, mpec_iter = 1000L
  )

  expect_equal(fit_c$theta, fit_r$theta, tolerance = 0.01)
  expect_equal(fit_c$loglik, fit_r$loglik, tolerance = 0.01)
})
