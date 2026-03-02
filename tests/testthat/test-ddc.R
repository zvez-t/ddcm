test_that("ddc_dispatch returns 'nfxp' for small state spaces under auto", {
  expect_equal(ddc_dispatch(10L, 2L, "auto", 500L), "nfxp")
  expect_equal(ddc_dispatch(500L, 2L, "auto", 500L), "nfxp")  # boundary: <= threshold
})

test_that("ddc_dispatch returns 'ccp' for large state spaces under auto", {
  expect_equal(ddc_dispatch(501L, 2L, "auto", 500L), "ccp")
  expect_equal(ddc_dispatch(1000L, 3L, "auto", 500L), "ccp")
})

test_that("ddc_dispatch respects explicit algorithm choice", {
  expect_equal(ddc_dispatch(10L, 2L, "nfxp"), "nfxp")
  expect_equal(ddc_dispatch(10L, 2L, "ccp"), "ccp")
  # explicit choice ignores n_states
  expect_equal(ddc_dispatch(5000L, 5L, "nfxp"), "nfxp")
  expect_equal(ddc_dispatch(2L, 2L, "ccp"), "ccp")
})

test_that("ddc_dispatch rejects mpec", {
  expect_error(ddc_dispatch(10L, 2L, "mpec"), "MPEC")
})

test_that("ddc_dispatch validates algorithm string", {
  expect_error(ddc_dispatch(10L, 2L, "bogus"), class = "ddcm_error")
})

# ── Shared fixture ─────────────────────────────────────────────────────────────

make_bus_fixture <- function(n_bus = 50L, n_t = 30L, S = 8L, seed = 42L) {
  set.seed(seed)
  # Buses transition between mileage states; action 1 = maintain, 2 = replace
  id  <- rep(seq_len(n_bus), each = n_t)
  t   <- rep(seq_len(n_t), times = n_bus)

  # Simple stationary mileage-bin process
  state_seq <- integer(n_bus * n_t)
  s         <- sample.int(S, n_bus, replace = TRUE)
  for (tt in seq_len(n_t)) {
    idx          <- (tt - 1L) * n_bus + seq_len(n_bus)
    state_seq[idx] <- s
    # Replace action (choice == 2) with prob inversely related to mileage
    p_replace     <- pmin(s / S, 0.9)
    choice_tt     <- ifelse(stats::runif(n_bus) < p_replace, 2L, 1L)
    # Mileage increases for maintain, resets to 1 for replace
    s <- ifelse(choice_tt == 2L, 1L, pmin(s + 1L, S))
  }

  # Re-derive choices
  choice <- integer(n_bus * n_t)
  s2     <- sample.int(S, n_bus, replace = TRUE)
  for (tt in seq_len(n_t)) {
    idx2          <- (tt - 1L) * n_bus + seq_len(n_bus)
    choice_tt2    <- ifelse(stats::runif(n_bus) < pmin(s2 / S, 0.9), 2L, 1L)
    state_seq[idx2] <- s2
    choice[idx2]  <- choice_tt2
    s2 <- ifelse(choice_tt2 == 2L, 1L, pmin(s2 + 1L, S))
  }

  data.table::data.table(
    bus_id       = id,
    t            = t,
    mileage_bin  = state_seq,
    choice       = choice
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

# ── parse_ddc_formula ──────────────────────────────────────────────────────────

test_that("parse_ddc_formula extracts choice, state_vars, time_var", {
  dt     <- data.table::data.table(y = 1L, x1 = 1L, x2 = 1L, t = 1L)
  parsed <- ddc:::parse_ddc_formula(y ~ x1 + x2 | t, dt)
  expect_equal(parsed$choice,     "y")
  expect_equal(parsed$state_vars, c("x1", "x2"))
  expect_equal(parsed$time_var,   "t")
})

test_that("parse_ddc_formula handles formula without time variable", {
  dt     <- data.table::data.table(y = 1L, x1 = 1L)
  parsed <- ddc:::parse_ddc_formula(y ~ x1, dt)
  expect_null(parsed$time_var)
})

test_that("parse_ddc_formula errors on missing columns", {
  dt <- data.table::data.table(y = 1L, x1 = 1L)
  expect_error(ddc:::parse_ddc_formula(y ~ x1 + x_missing | t, dt),
               class = "ddcm_error")
})

# ── ddc() end-to-end — NFXP infinite ──────────────────────────────────────────

test_that("ddc() runs end-to-end with NFXP and returns a 'ddc' object", {
  dt  <- make_bus_fixture()
  fit <- ddc(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  expect_s3_class(fit, "ddc")
  expect_equal(fit$algorithm, "nfxp")
  expect_identical(fit$horizon, "infinite")
  expect_length(fit$theta, 2L)
  expect_true(is.finite(fit$loglik))
})

test_that("ddc() runs end-to-end with CCP and returns a 'ddc' object", {
  dt  <- make_bus_fixture()
  fit <- ddc(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "ccp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  expect_s3_class(fit, "ddc")
  expect_equal(fit$algorithm, "ccp")
  expect_true(is.finite(fit$loglik))
})

test_that("ddc() auto-dispatch emits a message", {
  dt <- make_bus_fixture()
  expect_message(
    ddc(
      formula    = choice ~ mileage_bin | t,
      data       = dt,
      util_fn    = util_fn_bus,
      theta_init = c(cost = -0.05, RC = -1.0),
      beta       = 0.9,
      id_var     = "bus_id",
      algorithm  = "auto"
    ),
    regexp = "selected"
  )
})

test_that("ddc() errors without a time variable in the formula", {
  dt <- make_bus_fixture()
  expect_error(
    ddc(choice ~ mileage_bin, data = dt,
        util_fn = util_fn_bus, theta_init = c(-0.05, -1.0), beta = 0.9),
    class = "ddcm_error"
  )
})

test_that("ddc() errors on invalid beta", {
  dt <- make_bus_fixture()
  expect_error(
    ddc(choice ~ mileage_bin | t, data = dt,
        util_fn = util_fn_bus, theta_init = c(-0.05, -1.0), beta = 1.0),
    class = "ddcm_error"
  )
})

test_that("ddc() errors when util_fn is not a function", {
  dt <- make_bus_fixture()
  expect_error(
    ddc(choice ~ mileage_bin | t, data = dt,
        util_fn = "not_a_function", theta_init = c(-0.05, -1.0), beta = 0.9),
    class = "ddcm_error"
  )
})

# ── ddc() finite horizon ───────────────────────────────────────────────────────

test_that("ddc() runs with finite horizon and returns correct structure", {
  dt  <- make_bus_fixture()
  fit <- ddc(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    horizon    = 10L,
    control    = list(eval.max = 100L, iter.max = 80L)
  )
  expect_s3_class(fit, "ddc")
  expect_equal(fit$algorithm, "nfxp_finite")
  expect_equal(fit$horizon,   10L)
  expect_true(is.matrix(fit$V))
  expect_equal(ncol(fit$V), 10L)
  expect_length(fit$ccp, 10L)
})

# ── ddc() "ddc" object fields ──────────────────────────────────────────────────

test_that("ddc() object contains expected fields", {
  dt  <- make_bus_fixture()
  fit <- ddc(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  expect_true(!is.null(fit$call))
  expect_true(!is.null(fit$state_space))
  expect_s3_class(fit$P, "ddcm_transitions")
  expect_type(fit$state_ids, "integer")
  expect_type(fit$action_ids, "integer")
  expect_equal(length(fit$state_ids), fit$n_obs)
  expect_equal(length(fit$action_ids), fit$n_obs)
})

# ── summary() ─────────────────────────────────────────────────────────────────

test_that("summary.ddc returns a summary.ddc object with correct fields", {
  dt  <- make_bus_fixture()
  fit <- ddc(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  s <- summary(fit)
  expect_s3_class(s, "summary.ddc")
  expect_true(!is.null(s$coef_tbl))
  expect_equal(nrow(s$coef_tbl), length(fit$theta))
  expect_equal(s$n_obs, fit$n_obs)
  expect_equal(s$n_states, fit$state_space$n_states)
  expect_true(is.logical(s$converged))
})

test_that("print.summary.ddc produces output without error", {
  dt  <- make_bus_fixture()
  fit <- ddc(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  expect_output(print(summary(fit)), regexp = "Coefficients")
  expect_output(print(summary(fit)), regexp = "Log-lik")
})

# ── coef() / logLik() ─────────────────────────────────────────────────────────

test_that("coef.ddc returns named numeric vector", {
  dt  <- make_bus_fixture()
  fit <- ddc(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  theta <- coef(fit)
  expect_type(theta, "double")
  expect_length(theta, 2L)
  expect_equal(names(theta), c("cost", "RC"))
})

test_that("logLik.ddc returns a logLik object", {
  dt  <- make_bus_fixture()
  fit <- ddc(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  ll <- logLik(fit)
  expect_s3_class(ll, "logLik")
  expect_equal(attr(ll, "df"),   2L)
  expect_equal(attr(ll, "nobs"), fit$n_obs)
  expect_true(is.finite(as.numeric(ll)))
})

# ── predict() ─────────────────────────────────────────────────────────────────

test_that("predict.ddc returns an n x K probability matrix (in-sample)", {
  dt  <- make_bus_fixture()
  fit <- ddc(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  probs <- predict(fit)
  expect_true(is.matrix(probs))
  expect_equal(nrow(probs), fit$n_obs)
  expect_equal(ncol(probs), 2L)     # K = 2 actions
  # Rows must sum to 1
  expect_true(all(abs(rowSums(probs) - 1) < 1e-9))
  # All values in [0, 1]
  expect_true(all(probs >= 0 & probs <= 1))
})

test_that("predict.ddc type='value' returns a numeric vector", {
  dt  <- make_bus_fixture()
  fit <- ddc(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  vals <- predict(fit, type = "value")
  expect_type(vals, "double")
  expect_length(vals, fit$n_obs)
  expect_true(all(is.finite(vals)))
})

test_that("predict.ddc with newdata returns correct dimensions", {
  dt  <- make_bus_fixture()
  fit <- ddc(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  newdt  <- data.table::data.table(mileage_bin = c(1L, 4L, 8L))
  probs2 <- predict(fit, newdata = newdt)
  expect_true(is.matrix(probs2))
  expect_equal(nrow(probs2), 3L)
  expect_equal(ncol(probs2), 2L)
  expect_true(all(abs(rowSums(probs2) - 1) < 1e-9))
})

test_that("predict.ddc warns and returns NA for unseen states", {
  dt  <- make_bus_fixture()
  fit <- ddc(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  # State 999 was never in training data
  newdt <- data.table::data.table(mileage_bin = c(1L, 999L))
  expect_warning(
    probs3 <- predict(fit, newdata = newdt),
    regexp = "unseen"
  )
  expect_true(is.na(probs3[2L, 1L]))
})

# ── simulate() ────────────────────────────────────────────────────────────────

test_that("simulate.ddc returns a data.table with correct structure", {
  dt  <- make_bus_fixture()
  fit <- ddc(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  sim <- simulate(fit, nsim = 20L, n_periods = 15L, seed = 1L)
  expect_s3_class(sim, "data.table")
  expect_equal(nrow(sim), 20L * 15L)
  expect_true(all(c("sim_id", "period", "state_id", "action") %in% names(sim)))
})

test_that("simulate.ddc sim_id and period ranges are correct", {
  dt  <- make_bus_fixture()
  fit <- ddc(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  sim <- simulate(fit, nsim = 10L, n_periods = 5L, seed = 2L)
  expect_equal(sort(unique(sim$sim_id)),  seq_len(10L))
  expect_equal(sort(unique(sim$period)),  seq_len(5L))
  expect_true(all(sim$state_id >= 1L & sim$state_id <= fit$state_space$n_states))
})

test_that("simulate.ddc seed produces reproducible results", {
  dt  <- make_bus_fixture()
  fit <- ddc(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  s1 <- simulate(fit, nsim = 5L, n_periods = 3L, seed = 99L)
  s2 <- simulate(fit, nsim = 5L, n_periods = 3L, seed = 99L)
  expect_equal(s1$state_id, s2$state_id)
  expect_equal(s1$action,   s2$action)
})

test_that("simulate.ddc errors on wrong start_state length", {
  dt  <- make_bus_fixture()
  fit <- ddc(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  expect_error(
    simulate(fit, nsim = 5L, start_state = c(1L, 2L)),
    class = "ddcm_error"
  )
})

test_that("simulate.ddc finite-horizon caps n_periods at horizon", {
  dt  <- make_bus_fixture()
  fit <- ddc(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    horizon    = 5L,
    control    = list(eval.max = 100L, iter.max = 80L)
  )
  # Requesting 20 periods but horizon = 5 → should be capped at 5
  sim <- simulate(fit, nsim = 3L, n_periods = 20L, seed = 7L)
  expect_equal(max(sim$period), 5L)
})
