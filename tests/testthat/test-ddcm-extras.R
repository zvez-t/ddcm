# tests/testthat/test-ddcm-extras.R
#
# Additional tests for ddcm.R, solver_smm.R, and dispatch.R branches that
# supplement the main test-ddc.R and test-smm.R suites.

library(Matrix)
library(data.table)

# Fixtures provided by tests/testthat/helper-fixtures.R

test_that("control constructors produce composable ddcm_control objects", {
  ctrl <- ddcm_control(
    ccp_threshold = 25L,
    optimizer = list(eval.max = 10L),
    bellman = bellman_opts(tol = 1e-6, max_iter = 20L, engine = "r"),
    mpec = mpec_control(tol = 1e-5),
    smm = smm_control(n_sim = 50L, seed = 7L),
    hmm = hmm_control(init_dist = "uniform"),
    approx_vf = approx_vf_control(method = "linear", n_grid = 10L)
  )

  expect_s3_class(ctrl, "ddcm_control")
  expect_equal(ctrl$ccp_threshold, 25L)
  expect_s3_class(ctrl$mpec, "mpec_control")
  expect_s3_class(ctrl$smm, "smm_control")
  expect_s3_class(ctrl$hmm, "hmm_control")
  expect_s3_class(ctrl$approx_vf, "approx_vf_control")
})


# ── ddcm() — breaks (discretisation) argument ────────────────────────────────

test_that("ddcm() with breaks discretises a continuous state variable", {
  # Make a fixture with a continuous 'miles' column plus a binary choice
  set.seed(1234L)
  n <- 200L
  dt <- data.table(
    id     = rep(1:10, each = n / 10L),
    t      = rep(1:(n / 10L), 10L),
    miles  = sample(0:99, n, replace = TRUE),
    choice = sample(0:1, n, replace = TRUE)
  )

  fit <- suppressMessages(ddcm(
    formula    = choice ~ miles | t,
    data       = dt,
    util_fn    = function(theta, S, K) {
      cbind(-theta[1] * seq_len(S), rep(theta[2], S))
    },
    theta_init = c(cost = 0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "id",
    breaks     = list(miles = 5L),
    algorithm  = "nfxp",
    control    = list(eval.max = 80L, iter.max = 60L)
  ))

  expect_s3_class(fit, "ddcm")
  expect_equal(fit$state_space$n_states, 5L)
})


# ── ddcm() — min_obs filtering ───────────────────────────────────────────────

test_that("ddcm() with min_obs > 0 filters sparse states", {
  dt  <- make_bus_fixture()
  fit <- suppressMessages(ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    min_obs    = 2L,
    control    = list(eval.max = 150L, iter.max = 100L)
  ))
  expect_s3_class(fit, "ddcm")
  expect_true(fit$state_space$n_states <= attr(fit$P, "n_states"))
})


# ── ddcm() — error validation ────────────────────────────────────────────────

test_that("ddcm() errors when error_sep = FALSE with algorithm = 'ccp'", {
  dt <- make_bus_fixture()
  expect_error(
    ddcm(
      formula    = choice ~ mileage_bin | t,
      data       = dt,
      util_fn    = util_fn_bus,
      theta_init = c(cost = -0.05, RC = -1.0),
      beta       = 0.9,
      id_var     = "bus_id",
      algorithm  = "ccp",
      error_sep  = FALSE
    ),
    class = "ddcm_error"
  )
})

test_that("ddcm() errors when approx_vf is used with algorithm = 'mpec'", {
  dt <- make_bus_fixture()
  expect_error(
    ddcm(
      formula    = choice ~ mileage_bin | t,
      data       = dt,
      util_fn    = util_fn_bus,
      theta_init = c(cost = -0.05, RC = -1.0),
      beta       = 0.9,
      id_var     = "bus_id",
      algorithm  = "mpec",
      approx_vf  = list(method = "linear")
    ),
    class = "ddcm_error"
  )
})


# ── dispatch.R — ddcm_solve_infinite() edge cases ────────────────────────────

test_that("dispatch errors when approx_vf + mpec are combined", {
  dt <- make_bus_fixture()
  fits <- make_rust_fixture(seed = 7001L)

  expect_error(
    ddcm_solve_infinite(
      dt            = fits$dt,
      P             = fits$P,
      util_fn       = util_fn_rust,
      theta_init    = c(theta1 = 0.1, RC = 0.5),
      beta          = fits$beta,
      algorithm     = "mpec",
      state_var     = "state_id",
      action_var    = "action",
      npl_iter      = 1L,
      lower         = -Inf,
      upper         = Inf,
      control       = list(),
      approx_vf     = list(method = "linear", n_grid = 5L)
    ),
    class = "ddcm_error"
  )
})


# ── smm_solve() — input validation ────────────────────────────────────────────

test_that("smm_solve() errors when beta is invalid", {
  f <- make_rust_fixture(seed = 7002L)
  expect_error(
    smm_solve(
      dt         = f$dt,
      P          = f$P,
      util_fn    = f$util_fn,
      theta_init = f$theta_init,
      beta       = 1.0,
      state_var  = "state_id",
      action_var = "action",
      opts       = bellman_opts(engine = "r")
    ),
    class = "ddcm_error"
  )
})

test_that("smm_solve() errors when P is not a ddcm_transitions object", {
  f <- make_rust_fixture(seed = 7003L)
  expect_error(
    smm_solve(
      dt         = f$dt,
      P          = list(x = 1),
      util_fn    = f$util_fn,
      theta_init = f$theta_init,
      beta       = f$beta,
      state_var  = "state_id",
      action_var = "action",
      opts       = bellman_opts(engine = "r")
    ),
    class = "ddcm_error"
  )
})


# ── optimal_weight() ──────────────────────────────────────────────────────────

test_that("optimal_weight() returns the same result as hac_weight()", {
  f  <- make_rust_fixture(seed = 7004L)
  W1 <- optimal_weight(f$dt, f$P, state_var = "state_id", action_var = "action")
  W2 <- hac_weight(f$dt, f$P, state_var = "state_id", action_var = "action")
  expect_equal(W1, W2)
})

test_that("optimal_weight() with time_var runs without error", {
  f <- make_rust_fixture(seed = 7005L)
  W <- optimal_weight(f$dt, f$P, state_var = "state_id", action_var = "action",
                      time_var = "t")
  expect_true(is.matrix(W))
  expect_equal(nrow(W), f$S * f$K)
})
