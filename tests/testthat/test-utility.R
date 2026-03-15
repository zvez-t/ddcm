# Tests for Extension 2 — Custom Utility Specification
# Covers: make_util_fn(), check_util_spec(), and end-to-end ddcm() integration
# with formula and list utility specs.

library(data.table)

# ── Shared fixture ─────────────────────────────────────────────────────────────

# Minimal state space: 5 mileage bins, 2 actions
make_toy_ss <- function(S = 5L) {
  state_tbl <- data.table(
    miles_bin = seq_len(S),
    n_obs     = rep(10L, S),
    state_id  = seq_len(S)
  )
  list(states = state_tbl, n_states = S)
}

# Reference function spec: theta[1] * state + theta[2] (maintain), theta[3] (replace)
# We use a form where all three specs are exactly equivalent.
# Function:       maintain(s) = theta["cost"] * s,   replace(s) = theta["RC_const"]
# Per-action list: maintain ~ 0 + miles_bin,           replace ~ 1
# Single formula:  ~ 0 + miles_bin:maintain + replace  (same column structure)
make_ref_util_fn <- function() {
  function(theta, S, K) {
    s <- seq_len(S)
    cbind(
      maintain = theta["cost"] * s,
      replace  = rep(theta["RC_const"], S)
    )
  }
}

# Reference theta for the function spec (cost and RC_const)
theta_ref <- c(cost = -0.5, RC_const = -5.5)

S_toy <- 5L
K_toy <- 2L
ss_toy        <- make_toy_ss(S_toy)
action_levels <- c("maintain", "replace")


# ── check_util_spec() ─────────────────────────────────────────────────────────

test_that("check_util_spec() returns 'function' for a function", {
  expect_equal(ddcm:::check_util_spec(function(theta, S, K) NULL), "function")
})

test_that("check_util_spec() returns 'formula' for a formula", {
  expect_equal(ddcm:::check_util_spec(~ 0 + miles_bin), "formula")
})

test_that("check_util_spec() returns 'list' for a named list of formulas", {
  spec <- list(maintain = ~ 0 + miles_bin, replace = ~ 1)
  expect_equal(ddcm:::check_util_spec(spec), "list")
})

test_that("check_util_spec() errors on a character string", {
  expect_error(ddcm:::check_util_spec("miles_bin * cost"), class = "ddcm_error")
})

test_that("check_util_spec() errors on an unnamed list of formulas", {
  expect_error(ddcm:::check_util_spec(list(~ 0 + miles_bin, ~ 1)),
               class = "ddcm_error")
})

test_that("check_util_spec() errors on a list containing non-formulas", {
  expect_error(ddcm:::check_util_spec(list(maintain = "~ 0 + x", replace = ~ 1)),
               class = "ddcm_error")
})


# ── make_util_fn() — function passthrough ─────────────────────────────────────

test_that("make_util_fn() returns function spec unchanged", {
  fn <- make_ref_util_fn()
  out <- make_util_fn(fn, ss_toy, names(theta_ref), action_levels)
  expect_true(is.function(out))
  expect_identical(attr(out, "util_spec_type"), "function")
  # Output matrix matches direct call
  expect_equal(out(theta_ref, S_toy, K_toy), fn(theta_ref, S_toy, K_toy))
})


# ── make_util_fn() — formula spec ─────────────────────────────────────────────

test_that("formula spec produces same utility matrix as equivalent function spec", {
  # Single formula: ~ 0 + miles_bin:maintain + replace
  # theta["miles_bin:maintain"] maps to maintain utility
  # theta["replace"] maps to replace utility (constant, via the indicator)
  theta_f <- c("miles_bin:maintain" = -0.5, replace = -5.5)

  fn_formula <- make_util_fn(
    util_spec     = ~ 0 + miles_bin:maintain + replace,
    state_space   = ss_toy,
    theta_names   = names(theta_f),
    action_levels = action_levels
  )

  expect_identical(attr(fn_formula, "util_spec_type"), "formula")

  U_formula <- fn_formula(theta_f, S_toy, K_toy)

  # Reference utility from function spec
  U_ref <- make_ref_util_fn()(theta_ref, S_toy, K_toy)

  expect_true(is.matrix(U_formula))
  expect_equal(dim(U_formula), c(S_toy, K_toy))
  expect_equal(U_formula, U_ref, ignore_attr = TRUE, tolerance = 1e-12)
})


# ── make_util_fn() — per-action list spec ─────────────────────────────────────

test_that("per-action list spec produces same utility matrix as function spec", {
  theta_l <- c(miles_bin = -0.5, intercept = -5.5)

  fn_list <- make_util_fn(
    util_spec     = list(maintain = ~ 0 + miles_bin, replace = ~ 1),
    state_space   = ss_toy,
    theta_names   = names(theta_l),
    action_levels = action_levels
  )

  expect_identical(attr(fn_list, "util_spec_type"), "list")

  U_list <- fn_list(theta_l, S_toy, K_toy)
  U_ref  <- make_ref_util_fn()(theta_ref, S_toy, K_toy)

  expect_true(is.matrix(U_list))
  expect_equal(dim(U_list), c(S_toy, K_toy))
  expect_equal(U_list, U_ref, ignore_attr = TRUE, tolerance = 1e-12)
})

test_that("per-action list spec handles different regressors per action", {
  # Action A: utility depends on miles_bin (linear in state)
  # Action B: utility depends on both miles_bin and a separate constant term
  state_tbl2 <- data.table(
    miles_bin = 1:4L,
    n_obs     = rep(5L, 4L),
    state_id  = 1:4L
  )
  ss2  <- list(states = state_tbl2, n_states = 4L)
  acts <- c("A", "B")

  theta2 <- c(miles_bin = -1.0, intercept = 2.0)

  fn2 <- make_util_fn(
    util_spec     = list(
      A = ~ 0 + miles_bin,
      B = ~ 0 + miles_bin + 1     # model matrix: miles_bin + intercept column
    ),
    state_space   = ss2,
    theta_names   = names(theta2),
    action_levels = acts
  )

  U2 <- fn2(theta2, S = 4L, K = 2L)
  expect_equal(dim(U2), c(4L, 2L))
  # Column A: -1 * (1:4) = -1, -2, -3, -4
  expect_equal(U2[, 1L], c(-1.0, -2.0, -3.0, -4.0), tolerance = 1e-12)
  # Column B: -1*(1:4) + 2*1 = 1, 0, -1, -2
  expect_equal(U2[, 2L], c(1.0, 0.0, -1.0, -2.0), tolerance = 1e-12)
})


# ── make_util_fn() — error cases ─────────────────────────────────────────────

test_that("make_util_fn() errors when formula column name is not in theta_names", {
  theta_bad <- c(wrong_name = -0.5, intercept = -5.5)

  expect_error(
    make_util_fn(
      util_spec     = ~ 0 + miles_bin:maintain + replace,
      state_space   = ss_toy,
      theta_names   = names(theta_bad),
      action_levels = action_levels
    ),
    class = "ddcm_error"
  )
})

test_that("make_util_fn() errors when list spec names don't match action levels", {
  theta_l <- c(miles_bin = -0.5, intercept = -5.5)

  expect_error(
    make_util_fn(
      util_spec     = list(maintain = ~ 0 + miles_bin, WRONG = ~ 1),
      state_space   = ss_toy,
      theta_names   = names(theta_l),
      action_levels = action_levels
    ),
    class = "ddcm_error"
  )
})

test_that("make_util_fn() errors when theta_names is NULL for a formula spec", {
  expect_error(
    make_util_fn(
      util_spec     = ~ 0 + miles_bin:maintain + replace,
      state_space   = ss_toy,
      theta_names   = NULL,
      action_levels = action_levels
    ),
    class = "ddcm_error"
  )
})

test_that("make_util_fn() errors when theta_names is NULL for a list spec", {
  expect_error(
    make_util_fn(
      util_spec     = list(maintain = ~ 0 + miles_bin, replace = ~ 1),
      state_space   = ss_toy,
      theta_names   = NULL,
      action_levels = action_levels
    ),
    class = "ddcm_error"
  )
})

test_that("make_util_fn() errors on unknown column name in list formula", {
  theta_l <- c(miles_bin = -0.5, intercept = -5.5)

  expect_error(
    make_util_fn(
      util_spec = list(
        maintain = ~ 0 + unknown_col,   # unknown_col not in state space
        replace  = ~ 1
      ),
      state_space   = ss_toy,
      theta_names   = names(theta_l),
      action_levels = action_levels
    )
  )
})


# ── Gradient correctness (finite differences) ─────────────────────────────────

test_that("gradient of make_util_fn() w.r.t. theta is correct (finite differences)", {
  # For a linear-in-theta utility, the Jacobian dU/dtheta_k equals the k-th
  # column of the design matrix X.  We verify this numerically.
  theta_f <- c("miles_bin:maintain" = -0.5, replace = -5.5)
  h       <- 1e-6

  fn_formula <- make_util_fn(
    util_spec     = ~ 0 + miles_bin:maintain + replace,
    state_space   = ss_toy,
    theta_names   = names(theta_f),
    action_levels = action_levels
  )

  U0 <- fn_formula(theta_f, S_toy, K_toy)

  for (k in seq_along(theta_f)) {
    theta_k     <- theta_f
    theta_k[k]  <- theta_k[k] + h
    dU_numeric  <- (fn_formula(theta_k, S_toy, K_toy) - U0) / h

    # Extract the expected analytic partial: since U = X %*% theta, dU/d_theta_k
    # is just the k-th column of X, reshaped to S x K.
    # Verify the pattern: changing theta[k] by h shifts U by h * X[:,k].
    # The column sum across all states should be a constant times h.
    # Sufficient check: the numeric derivative is non-zero for the right
    # (state, action) cells and zero elsewhere.

    # For "miles_bin:maintain": affects column 1 (maintain) proportionally to
    # state index, column 2 (replace) = 0.
    if (names(theta_f)[k] == "miles_bin:maintain") {
      expect_true(all(abs(dU_numeric[, 2L]) < 1e-8),
                  info = "replace column unaffected by miles_bin:maintain")
      expect_equal(dU_numeric[, 1L], seq_len(S_toy) * 1.0,
                   tolerance = 1e-5,
                   info = "maintain column scales with state index")
    }

    # For "replace": affects only column 2 (replace), all states equally.
    if (names(theta_f)[k] == "replace") {
      expect_true(all(abs(dU_numeric[, 1L]) < 1e-8),
                  info = "maintain column unaffected by replace param")
      expect_equal(dU_numeric[, 2L], rep(1.0, S_toy),
                   tolerance = 1e-5,
                   info = "replace column is constant across states")
    }
  }
})


# ── End-to-end: ddcm() with formula and list specs ───────────────────────────

make_bus_data <- function(n_bus = 40L, n_t = 25L, S = 5L, seed = 99L) {
  set.seed(seed)
  id  <- rep(seq_len(n_bus), each = n_t)
  t   <- rep(seq_len(n_t),   times = n_bus)
  s   <- sample.int(S, n_bus, replace = TRUE)
  state_seq <- integer(n_bus * n_t)
  choice    <- integer(n_bus * n_t)

  for (tt in seq_len(n_t)) {
    idx <- (tt - 1L) * n_bus + seq_len(n_bus)
    p_rep <- pmin(s / S, 0.85)
    act   <- ifelse(stats::runif(n_bus) < p_rep, 2L, 1L)
    state_seq[idx] <- s
    choice[idx]    <- act
    s <- ifelse(act == 2L, 1L, pmin(s + 1L, S))
  }

  data.table::data.table(
    bus_id      = id,
    t           = t,
    mileage_bin = state_seq,
    choice      = factor(choice, levels = 1:2, labels = c("maintain", "replace"))
  )
}

test_that("ddcm() runs end-to-end with per-action list util spec", {
  dt <- make_bus_data()

  # theta: mileage_bin maps to mileage cost, intercept maps to constant replace utility
  theta_l <- c(mileage_bin = -0.5, intercept = -5.5)

  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = list(maintain = ~ 0 + mileage_bin, replace = ~ 1),
    theta_init = theta_l,
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    upper      = c(0, 0),
    engine     = "r",
    control    = list(eval.max = 300L, iter.max = 200L)
  )

  expect_s3_class(fit, "ddcm")
  expect_true(fit$converged)
  expect_true(is.numeric(coef(fit)))
  expect_equal(length(coef(fit)), 2L)
  expect_true(as.numeric(logLik(fit)) < 0)
})

test_that("ddcm() runs end-to-end with single-formula util spec", {
  dt <- make_bus_data()

  # Action indicators "maintain" and "replace" are auto-appended to the
  # state-action table.  The formula uses mileage_bin:maintain (state-dependent
  # maintain cost) and replace (constant replace utility).
  theta_f <- c("mileage_bin:maintain" = -0.5, replace = -5.5)

  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = ~ 0 + mileage_bin:maintain + replace,
    theta_init = theta_f,
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    upper      = c(0, 0),
    engine     = "r",
    control    = list(eval.max = 300L, iter.max = 200L)
  )

  expect_s3_class(fit, "ddcm")
  expect_true(fit$converged)
  expect_equal(length(coef(fit)), 2L)
  expect_true(as.numeric(logLik(fit)) < 0)
})

test_that("function, list, and formula specs yield the same log-likelihood", {
  dt <- make_bus_data(seed = 7L)

  # Function spec: maintain(s) = theta[1]*s, replace(s) = theta[2]
  fn_spec <- function(theta, S, K) {
    cbind(
      maintain = theta[1] * seq_len(S),
      replace  = rep(theta[2], S)
    )
  }
  theta_fn <- c(cost = -0.5, RC = -5.5)

  fit_fn <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = fn_spec,
    theta_init = theta_fn,
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    upper      = c(0, 0),
    engine     = "r",
    control    = list(eval.max = 400L, iter.max = 300L)
  )

  # Per-action list: same utility structure, different theta names
  theta_list <- c(mileage_bin = -0.5, intercept = -5.5)

  fit_list <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = list(maintain = ~ 0 + mileage_bin, replace = ~ 1),
    theta_init = theta_list,
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    upper      = c(0, 0),
    engine     = "r",
    control    = list(eval.max = 400L, iter.max = 300L)
  )

  # Single formula: same utility structure again
  theta_formula <- c("mileage_bin:maintain" = -0.5, replace = -5.5)

  fit_formula <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = ~ 0 + mileage_bin:maintain + replace,
    theta_init = theta_formula,
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    upper      = c(0, 0),
    engine     = "r",
    control    = list(eval.max = 400L, iter.max = 300L)
  )

  ll_fn      <- as.numeric(logLik(fit_fn))
  ll_list    <- as.numeric(logLik(fit_list))
  ll_formula <- as.numeric(logLik(fit_formula))

  # All three log-likelihoods must agree within numerical optimisation tolerance
  expect_equal(ll_fn,      ll_list,    tolerance = 1e-4,
               info = "log-likelihood: function vs list spec")
  expect_equal(ll_fn,      ll_formula, tolerance = 1e-4,
               info = "log-likelihood: function vs formula spec")

  # CCP predictions must also be identical
  p_fn      <- predict(fit_fn)
  p_list    <- predict(fit_list)
  p_formula <- predict(fit_formula)

  expect_equal(p_fn, p_list,    tolerance = 1e-4,
               info = "CCP predictions: function vs list spec")
  expect_equal(p_fn, p_formula, tolerance = 1e-4,
               info = "CCP predictions: function vs formula spec")
})

test_that("ddcm() errors informatively when formula columns are not in theta_init", {
  dt <- make_bus_data()

  # The formula produces a column "mileage_bin:maintain" but theta has "wrong_name"
  expect_error(
    ddcm(
      formula    = choice ~ mileage_bin | t,
      data       = dt,
      util_fn    = ~ 0 + mileage_bin:maintain + replace,
      theta_init = c(wrong_name = -0.5, replace = -5.5),
      beta       = 0.9,
      id_var     = "bus_id",
      algorithm  = "nfxp",
      upper      = c(0, 0),
      engine     = "r"
    ),
    class = "ddcm_error"
  )
})
