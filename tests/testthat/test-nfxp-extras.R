# tests/testthat/test-nfxp-extras.R
#
# Additional tests for nfxp_solve() branches not covered by test-solvers.R:
#   - Input validation errors
#   - nfxp_solve() with pure-R engine opts
#   - nfxp_solve() with approx_vf (linear)

library(Matrix)

# Fixtures provided by tests/testthat/helper-fixtures.R

rust_model   <- make_rust_fixture(seed = 6001L)
rust_util_fn <- util_fn_rust


# ── nfxp_solve() — input validation ──────────────────────────────────────────

test_that("nfxp_solve() errors when P is not a ddcm_transitions object", {
  expect_error(
    nfxp_solve(
      dt         = rust_model$dt,
      P          = list(x = 1),
      util_fn    = rust_util_fn,
      theta_init = c(theta1 = 0.1, RC = 0.5),
      beta       = rust_model$beta,
      action_var = "action"
    ),
    class = "ddcm_error"
  )
})

test_that("nfxp_solve() errors when util_fn is not a function", {
  expect_error(
    nfxp_solve(
      dt         = rust_model$dt,
      P          = rust_model$P,
      util_fn    = "not_a_function",
      theta_init = c(theta1 = 0.1, RC = 0.5),
      beta       = rust_model$beta,
      action_var = "action"
    ),
    class = "ddcm_error"
  )
})

test_that("nfxp_solve() errors when theta_init is empty", {
  expect_error(
    nfxp_solve(
      dt         = rust_model$dt,
      P          = rust_model$P,
      util_fn    = rust_util_fn,
      theta_init = numeric(0),
      beta       = rust_model$beta,
      action_var = "action"
    ),
    class = "ddcm_error"
  )
})

test_that("nfxp_solve() errors when action levels mismatch", {
  # Create data with an action level not in P
  bad_dt <- data.table::copy(rust_model$dt)
  bad_dt[1L, action := 99]   # invalid action

  expect_error(
    nfxp_solve(
      dt         = bad_dt,
      P          = rust_model$P,
      util_fn    = rust_util_fn,
      theta_init = c(theta1 = 0.1, RC = 0.5),
      beta       = rust_model$beta,
      action_var = "action"
    ),
    class = "ddcm_error"
  )
})


# ── nfxp_solve() with opts argument ──────────────────────────────────────────

test_that("nfxp_solve() respects explicit opts with engine = 'r'", {
  opts <- bellman_opts(engine = "r", tol = 1e-6, max_iter = 500L)
  fit <- nfxp_solve(
    dt         = rust_model$dt,
    P          = rust_model$P,
    util_fn    = rust_util_fn,
    theta_init = c(theta1 = 0.1, RC = 0.5),
    beta       = rust_model$beta,
    action_var = "action",
    lower      = c(0.001, 0.001),
    opts       = opts
  )
  expect_s3_class(fit, "ddcm_nfxp")
  expect_length(fit$theta, 2L)
})


# ── nfxp_solve() with approx_vf (linear) ────────────────────────────────────

test_that("nfxp_solve() with approx_vf = linear runs without error", {
  S    <- rust_model$S
  feat <- data.frame(s = seq_len(S))

  fit <- nfxp_solve(
    dt             = rust_model$dt,
    P              = rust_model$P,
    util_fn        = rust_util_fn,
    theta_init     = c(theta1 = 0.1, RC = 0.5),
    beta           = rust_model$beta,
    action_var     = "action",
    lower          = c(0.001, 0.001),
    control        = list(eval.max = 150L, iter.max = 300L),
    approx_vf      = list(method = "linear", n_grid = S, tol = 1e-3,
                          max_iter = 150L),
    state_features = feat,
    opts           = bellman_opts(engine = "r")
  )
  expect_s3_class(fit, "ddcm_nfxp")
  expect_length(fit$V, S)
})
