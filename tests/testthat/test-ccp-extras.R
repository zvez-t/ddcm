# tests/testthat/test-ccp-extras.R
#
# Additional tests for solver_ccp.R functions that are not exercised by the
# main test-solvers.R suite:
#   ccp_emax_hm()             — Hotz-Miller Emax computation
#   ccp_policy_value()        — policy-evaluation linear system (direct + iterative)
#   vcov.ddcm_ccp()           — S3 variance-covariance
#   summary.ddcm_ccp()        — S3 summary + print
#   ccp_solve() validations   — error_dist, opts handling

library(Matrix)

# Fixtures provided by tests/testthat/helper-fixtures.R

rust_model   <- make_rust_fixture(seed = 5001L)
rust_util_fn <- util_fn_rust


# ── ccp_emax_hm() ─────────────────────────────────────────────────────────────

test_that("ccp_emax_hm() returns a numeric vector of the same length as inputs", {
  S     <- 5L
  v_ref <- seq(-2, 2, length.out = S)
  p_ref <- rep(0.4, S)

  emax <- ccp_emax_hm(v_ref, p_ref)
  expect_type(emax, "double")
  expect_length(emax, S)
})

test_that("ccp_emax_hm() equals v_ref - log(p_ref) + Euler-Mascheroni constant", {
  v_ref <- c(-1.0, 0.0, 1.0)
  p_ref <- c(0.2, 0.5, 0.8)

  emax     <- ccp_emax_hm(v_ref, p_ref)
  expected <- v_ref - log(p_ref) + 0.5772156649015329
  expect_equal(emax, expected, tolerance = 1e-12)
})

test_that("ccp_emax_hm() is vectorised correctly (length 1 inputs)", {
  expect_length(ccp_emax_hm(0.0, 0.5), 1L)
})


# ── ccp_policy_value() ────────────────────────────────────────────────────────

test_that("ccp_policy_value() returns a numeric vector of length S (direct)", {
  P    <- make_P20()
  S    <- attr(P, "n_states")
  K    <- attr(P, "n_actions")
  util <- make_util20()
  ccp  <- matrix(0.5, S, K)  # uniform policy

  V <- ccp_policy_value(util, P, ccp, beta = 0.9, iterative = FALSE)
  expect_type(V, "double")
  expect_length(V, S)
  expect_true(all(is.finite(V)))
})

test_that("ccp_policy_value() iterative path matches direct path (small S)", {
  P    <- make_P20()
  S    <- attr(P, "n_states")
  K    <- attr(P, "n_actions")
  util <- make_util20()
  ccp  <- matrix(0.5, S, K)

  V_direct   <- ccp_policy_value(util, P, ccp, beta = 0.9, iterative = FALSE)
  V_iterative <- ccp_policy_value(util, P, ccp, beta = 0.9, iterative = TRUE,
                                   tol = 1e-10, max_iter = 5000L)
  expect_equal(V_direct, V_iterative, tolerance = 1e-6)
})

test_that("ccp_policy_value() row-stochastic CCP produces finite output", {
  P    <- make_P2()
  S    <- attr(P, "n_states")
  K    <- attr(P, "n_actions")
  util <- make_util2()
  ccp  <- matrix(c(0.8, 0.3, 0.2, 0.7), nrow = S, ncol = K)  # row-stochastic

  V <- ccp_policy_value(util, P, ccp, beta = 0.95)
  expect_length(V, S)
  expect_true(all(is.finite(V)))
})


# ── vcov.ddcm_ccp() ───────────────────────────────────────────────────────────

test_that("vcov.ddcm_ccp() returns a p x p symmetric matrix (fast path)", {
  fit <- ccp_solve(
    dt         = rust_model$dt,
    P          = rust_model$P,
    util_fn    = rust_util_fn,
    theta_init = c(theta1 = 0.1, RC = 0.5),
    beta       = rust_model$beta,
    action_var = "action",
    lower      = c(0.001, 0.001)
  )

  vc <- vcov(fit)
  p  <- length(fit$theta)
  expect_true(is.matrix(vc))
  expect_equal(dim(vc), c(p, p))
  expect_equal(vc, t(vc), tolerance = 1e-10)
  expect_equal(rownames(vc), names(fit$theta))
})

test_that("vcov.ddcm_ccp() diagonal entries are positive", {
  fit <- ccp_solve(
    dt         = rust_model$dt,
    P          = rust_model$P,
    util_fn    = rust_util_fn,
    theta_init = c(theta1 = 0.1, RC = 0.5),
    beta       = rust_model$beta,
    action_var = "action",
    lower      = c(0.001, 0.001)
  )
  expect_true(all(diag(vcov(fit)) > 0))
})


# ── summary.ddcm_ccp() ────────────────────────────────────────────────────────

test_that("summary.ddcm_ccp() returns a summary.ddcm_ccp object", {
  fit <- ccp_solve(
    dt         = rust_model$dt,
    P          = rust_model$P,
    util_fn    = rust_util_fn,
    theta_init = c(theta1 = 0.1, RC = 0.5),
    beta       = rust_model$beta,
    action_var = "action",
    lower      = c(0.001, 0.001)
  )
  s <- suppressWarnings(summary(fit))
  expect_s3_class(s, "summary.ddcm_ccp")
  expect_true(is.data.frame(s$coef_tbl))
  expect_equal(nrow(s$coef_tbl), 2L)
  expect_true(is.numeric(s$loglik))
  expect_true(is.logical(s$converged))
})

test_that("print.summary.ddcm_ccp() produces expected output", {
  fit <- ccp_solve(
    dt         = rust_model$dt,
    P          = rust_model$P,
    util_fn    = rust_util_fn,
    theta_init = c(theta1 = 0.1, RC = 0.5),
    beta       = rust_model$beta,
    action_var = "action",
    lower      = c(0.001, 0.001)
  )
  out <- capture.output(suppressWarnings(summary(fit)))
  expect_true(any(grepl("CCP", out, ignore.case = TRUE)))
  expect_true(any(grepl("Coefficients", out, ignore.case = TRUE)))
})


# ── ccp_solve() — validation ──────────────────────────────────────────────────

test_that("ccp_solve() errors when error_dist is not 'ev1'", {
  expect_error(
    ccp_solve(
      dt         = rust_model$dt,
      P          = rust_model$P,
      util_fn    = rust_util_fn,
      theta_init = c(theta1 = 0.1, RC = 0.5),
      beta       = rust_model$beta,
      action_var = "action",
      error_dist = "normal"
    ),
    class = "ddcm_error"
  )
})

test_that("ccp_solve() with explicit opts object works", {
  opts <- bellman_opts(engine = "r", tol = 1e-6)
  fit <- ccp_solve(
    dt         = rust_model$dt,
    P          = rust_model$P,
    util_fn    = rust_util_fn,
    theta_init = c(theta1 = 0.1, RC = 0.5),
    beta       = rust_model$beta,
    action_var = "action",
    lower      = c(0.001, 0.001),
    opts       = opts
  )
  expect_s3_class(fit, "ddcm_ccp")
})

test_that("ccp_solve() errors when P is not a ddcm_transitions object", {
  expect_error(
    ccp_solve(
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

test_that("ccp_solve() errors when util_fn is not a function", {
  expect_error(
    ccp_solve(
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
