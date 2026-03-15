test_that("ddcm_dispatch returns 'nfxp' for small state spaces under auto", {
  expect_equal(ddcm_dispatch(10L, 2L, "auto", 500L), "nfxp")
  expect_equal(ddcm_dispatch(500L, 2L, "auto", 500L), "nfxp")  # boundary: <= threshold
})

test_that("ddcm_dispatch returns 'ccp' for large state spaces under auto", {
  expect_equal(ddcm_dispatch(501L, 2L, "auto", 500L), "ccp")
  expect_equal(ddcm_dispatch(1000L, 3L, "auto", 500L), "ccp")
})

test_that("ddcm_dispatch respects explicit algorithm choice", {
  expect_equal(ddcm_dispatch(10L, 2L, "nfxp"), "nfxp")
  expect_equal(ddcm_dispatch(10L, 2L, "ccp"), "ccp")
  # explicit choice ignores n_states
  expect_equal(ddcm_dispatch(5000L, 5L, "nfxp"), "nfxp")
  expect_equal(ddcm_dispatch(2L, 2L, "ccp"), "ccp")
})

test_that("ddcm_dispatch accepts 'mpec' and returns 'mpec'", {
  expect_equal(ddcm_dispatch(10L, 2L, "mpec"), "mpec")
  expect_equal(ddcm_dispatch(600L, 2L, "mpec"), "mpec")   # ignores n_states
})

test_that("ddcm_dispatch validates algorithm string", {
  expect_error(ddcm_dispatch(10L, 2L, "bogus"), class = "ddcm_error")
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

# ── parse_ddcm_formula ──────────────────────────────────────────────────────────

test_that("parse_ddcm_formula extracts choice, state_vars, time_var", {
  dt     <- data.table::data.table(y = 1L, x1 = 1L, x2 = 1L, t = 1L)
  parsed <- ddcm:::parse_ddcm_formula(y ~ x1 + x2 | t, dt)
  expect_equal(parsed$choice,     "y")
  expect_equal(parsed$state_vars, c("x1", "x2"))
  expect_equal(parsed$time_var,   "t")
})

test_that("parse_ddcm_formula handles formula without time variable", {
  dt     <- data.table::data.table(y = 1L, x1 = 1L)
  parsed <- ddcm:::parse_ddcm_formula(y ~ x1, dt)
  expect_null(parsed$time_var)
})

test_that("parse_ddcm_formula errors on missing columns", {
  dt <- data.table::data.table(y = 1L, x1 = 1L)
  expect_error(ddcm:::parse_ddcm_formula(y ~ x1 + x_missing | t, dt),
               class = "ddcm_error")
})

# ── ddcm() end-to-end — NFXP infinite ──────────────────────────────────────────

test_that("ddcm() runs end-to-end with NFXP and returns a 'ddcm' object", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  expect_s3_class(fit, "ddcm")
  expect_equal(fit$algorithm, "nfxp")
  expect_identical(fit$horizon, "infinite")
  expect_length(fit$theta, 2L)
  expect_true(is.finite(fit$loglik))
})

test_that("ddcm() runs end-to-end with CCP and returns a 'ddcm' object", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "ccp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  expect_s3_class(fit, "ddcm")
  expect_equal(fit$algorithm, "ccp")
  expect_true(is.finite(fit$loglik))
})

test_that("ddcm() auto-dispatch emits a message", {
  dt <- make_bus_fixture()
  expect_message(
    ddcm(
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

test_that("ddcm() errors without a time variable in the formula", {
  dt <- make_bus_fixture()
  expect_error(
    ddcm(choice ~ mileage_bin, data = dt,
        util_fn = util_fn_bus, theta_init = c(-0.05, -1.0), beta = 0.9),
    class = "ddcm_error"
  )
})

test_that("ddcm() errors on invalid beta", {
  dt <- make_bus_fixture()
  expect_error(
    ddcm(choice ~ mileage_bin | t, data = dt,
        util_fn = util_fn_bus, theta_init = c(-0.05, -1.0), beta = 1.0),
    class = "ddcm_error"
  )
})

test_that("ddcm() errors when util_fn is not a function", {
  dt <- make_bus_fixture()
  expect_error(
    ddcm(choice ~ mileage_bin | t, data = dt,
        util_fn = "not_a_function", theta_init = c(-0.05, -1.0), beta = 0.9),
    class = "ddcm_error"
  )
})

# ── ddcm() finite horizon ───────────────────────────────────────────────────────

test_that("ddcm() runs with finite horizon and returns correct structure", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    horizon    = 10L,
    control    = list(eval.max = 100L, iter.max = 80L)
  )
  expect_s3_class(fit, "ddcm")
  expect_equal(fit$algorithm, "nfxp_finite")
  expect_equal(fit$horizon,   10L)
  expect_true(is.matrix(fit$V))
  expect_equal(ncol(fit$V), 10L)
  expect_length(fit$ccp, 10L)
})

# ── ddcm() "ddcm" object fields ──────────────────────────────────────────────────

test_that("ddcm() object contains expected fields", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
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

test_that("summary.ddcm returns a summary.ddcm object with correct fields", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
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
  expect_s3_class(s, "summary.ddcm")
  expect_true(!is.null(s$coef_tbl))
  expect_equal(nrow(s$coef_tbl), length(fit$theta))
  expect_equal(s$n_obs, fit$n_obs)
  expect_equal(s$n_states, fit$state_space$n_states)
  expect_true(is.logical(s$converged))
})

test_that("print.summary.ddcm produces output without error", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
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

test_that("coef.ddcm returns named numeric vector", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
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

test_that("logLik.ddcm returns a logLik object", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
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

test_that("predict.ddcm returns an n x K probability matrix (in-sample)", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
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

test_that("predict.ddcm type='value' returns a numeric vector", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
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

test_that("predict.ddcm with newdata returns correct dimensions", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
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

test_that("predict.ddcm warns and returns NA for unseen states", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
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

test_that("finite-horizon predict.ddcm uses training time origin for newdata", {
  dt  <- make_bus_fixture(n_bus = 20L, n_t = 8L, S = 5L)
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    horizon    = 8L,
    control    = list(eval.max = 100L, iter.max = 80L)
  )

  bus1_idx <- dt[, which(bus_id == 1L)]
  late_idx <- dt[, which(bus_id == 1L & t >= 5L)]

  full_probs <- predict(fit, newdata = dt[bus_id == 1L], type = "prob")
  late_probs <- predict(fit, newdata = dt[bus_id == 1L & t >= 5L], type = "prob")
  expect_equal(late_probs, full_probs[match(late_idx, bus1_idx), , drop = FALSE])

  full_vals <- predict(fit, newdata = dt[bus_id == 1L], type = "value")
  late_vals <- predict(fit, newdata = dt[bus_id == 1L & t >= 5L], type = "value")
  expect_equal(late_vals, full_vals[match(late_idx, bus1_idx)])
})

# ── simulate() ────────────────────────────────────────────────────────────────

test_that("simulate.ddcm returns a data.table with correct structure", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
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

test_that("simulate.ddcm sim_id and period ranges are correct", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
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

test_that("simulate.ddcm seed produces reproducible results", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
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

test_that("simulate.ddcm errors on wrong start_state length", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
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

test_that("simulate.ddcm finite-horizon caps n_periods at horizon", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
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
# ── ddcm_space class ───────────────────────────────────────────────────────────

test_that("build_state_space returns a ddcm_space object", {
  dt <- data.table::data.table(x = c(1L, 1L, 2L, 2L), y = c(1L, 2L, 1L, 2L))
  ss <- build_state_space(dt, state_vars = c("x", "y"))
  expect_s3_class(ss, "ddcm_space")
  expect_output(print(ss), "ddcm_space")
})

test_that("ddcm() state_space is a ddcm_space object", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  expect_s3_class(fit$state_space, "ddcm_space")
})

# ── ddcm_transitions class ────────────────────────────────────────────────────

test_that("estimate_transitions returns a ddcm_transitions object", {
  dt <- data.table::data.table(
    id       = rep(1:5, each = 4L),
    t        = rep(1:4, 5L),
    state_id = sample(1:3, 20L, replace = TRUE),
    action   = sample(0:1, 20L, replace = TRUE)
  )
  P <- estimate_transitions(dt, action_var = "action",
                            id_var = "id", time_var = "t")
  expect_s3_class(P, "ddcm_transitions")
  expect_s3_class(P, "ddcm_transition")
  expect_output(print(P), "ddcm_transitions")
})

test_that("ddcm() P field inherits ddcm_transitions", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  expect_s3_class(fit$P, "ddcm_transitions")
  expect_s3_class(fit$P, "ddcm_transition")   # backward compat
})

# ── simulate() returns ddcm_sim ────────────────────────────────────────────────

test_that("simulate.ddcm returns a ddcm_sim object", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  sim <- simulate(fit, nsim = 5L, n_periods = 3L, seed = 1L)
  expect_s3_class(sim, "ddcm_sim")
  expect_s3_class(sim, "data.table")   # still usable as data.table
  expect_equal(attr(sim, "n_agents"),  5L)
  expect_equal(attr(sim, "n_periods"), 3L)
})

# ── ddcm_sim methods ───────────────────────────────────────────────────────────

test_that("print.ddcm_sim produces output mentioning ddcm_sim", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  sim <- simulate(fit, nsim = 5L, n_periods = 3L)
  expect_output(print(sim), "ddcm_sim")
})

test_that("summary.ddcm_sim produces output with Action frequencies", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  sim <- simulate(fit, nsim = 10L, n_periods = 5L)
  expect_output(summary(sim), "Action")
})

# ── nobs() ────────────────────────────────────────────────────────────────────

test_that("nobs.ddcm returns n_obs integer", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  expect_equal(nobs(fit), fit$n_obs)
})

# ── residuals() ───────────────────────────────────────────────────────────────

test_that("residuals.ddcm returns n x K matrix for type='response'", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  r <- residuals(fit)
  expect_true(is.matrix(r))
  expect_equal(nrow(r), fit$n_obs)
  expect_equal(ncol(r), 2L)
  # Each row is 1[a=k] - P(k|s): the non-chosen action has non-positive residual
  expect_true(all(r >= -1.0 & r <= 1.0))
})

test_that("residuals.ddcm type='pearson' returns standardised values", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  r_p <- residuals(fit, type = "pearson")
  expect_true(is.matrix(r_p))
  expect_equal(dim(r_p), c(fit$n_obs, 2L))
})

# ── vcov() ────────────────────────────────────────────────────────────────────

test_that("vcov.ddcm returns a p x p named symmetric matrix", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  vc <- vcov(fit)
  expect_true(is.matrix(vc))
  expect_equal(nrow(vc), 2L)
  expect_equal(ncol(vc), 2L)
  expect_equal(rownames(vc), c("cost", "RC"))
  expect_equal(colnames(vc), c("cost", "RC"))
  expect_equal(vc[1L, 2L], vc[2L, 1L])
})

test_that("vcov.ddcm diagonal entries are positive for well-identified model", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  vc <- vcov(fit)
  expect_true(all(diag(vc) > 0))
})

# ── summary() SE / AIC / BIC ─────────────────────────────────────────────────

test_that("summary.ddcm with vcov. = FALSE returns summary without SE", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  s <- summary(fit, vcov. = FALSE)
  expect_false("Std. Error" %in% names(s$coef_tbl))
  expect_true(is.finite(s$aic))
  expect_true(is.finite(s$bic))
  expect_true(s$bic > s$aic)   # p > 0, n > e^2
})

test_that("summary.ddcm AIC and BIC have correct formulae", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  s    <- summary(fit, vcov. = FALSE)
  np   <- length(fit$theta)
  expect_equal(s$aic, -2 * fit$loglik + 2 * np,       tolerance = 1e-9)
  expect_equal(s$bic, -2 * fit$loglik + np * log(fit$n_obs), tolerance = 1e-9)
})

# ── plot() ────────────────────────────────────────────────────────────────────

expect_silent_plot <- function(code) {
  path <- tempfile(fileext = ".pdf")
  grDevices::pdf(path)
  on.exit({
    grDevices::dev.off()
    unlink(path)
  }, add = TRUE)

  testthat::expect_silent(force(code))
}

test_that("plot.ddcm type=value runs silently", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  expect_silent_plot(plot(fit, type = "value"))
})

test_that("plot.ddcm type=policy runs silently", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  expect_silent_plot(plot(fit, type = "policy"))
})

test_that("plot.ddcm type=transitions runs silently", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  expect_silent_plot(plot(fit, type = "transitions"))
})

# ── value_function() ──────────────────────────────────────────────────────────

test_that("value_function ex_ante returns the V vector (infinite horizon)", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  V <- value_function(fit)
  expect_equal(V, fit$V)
  expect_length(V, fit$state_space$n_states)
  expect_true(all(is.finite(V)))
})

test_that("value_function conditional returns an S x K matrix", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  Vc <- value_function(fit, which = "conditional")
  expect_true(is.matrix(Vc))
  expect_equal(nrow(Vc), fit$state_space$n_states)
  expect_equal(ncol(Vc), 2L)
  expect_equal(colnames(Vc), as.character(attr(fit$P, "action_levels")))
})

test_that("value_function conditional finite returns a list of T matrices", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    horizon    = 5L,
    control    = list(eval.max = 100L, iter.max = 80L)
  )
  Vc <- value_function(fit, which = "conditional")
  expect_type(Vc, "list")
  expect_length(Vc, 5L)
  expect_equal(dim(Vc[[1L]]), c(fit$state_space$n_states, 2L))
})

# ── policy_function() ─────────────────────────────────────────────────────────

test_that("policy_function stochastic returns CCP matrix (infinite)", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  pol <- policy_function(fit)
  expect_true(is.matrix(pol))
  expect_equal(nrow(pol), fit$state_space$n_states)
  expect_equal(ncol(pol), 2L)
  expect_true(all(abs(rowSums(pol) - 1) < 1e-9))
})

test_that("policy_function deterministic returns action-label character vector", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  pol <- policy_function(fit, type = "deterministic")
  expect_type(pol, "character")
  expect_length(pol, fit$state_space$n_states)
  al <- as.character(attr(fit$P, "action_levels"))
  expect_true(all(pol %in% al))
})

# ── update() ──────────────────────────────────────────────────────────────────

test_that("update.ddcm re-estimates with a new algorithm", {
  dt <- make_bus_fixture()
  fit_nfxp <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  fit_ccp <- update(fit_nfxp, algorithm = "ccp")
  expect_s3_class(fit_ccp, "ddcm")
  expect_equal(fit_ccp$algorithm, "ccp")
  expect_true(is.finite(fit_ccp$loglik))
})

test_that("update.ddcm evaluate=FALSE returns an unevaluated call", {
  dt <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  cl <- update(fit, beta = 0.95, evaluate = FALSE)
  expect_type(cl, "language")
  expect_equal(cl$beta, 0.95)
})

# ── time_ids stored in finite-horizon models ──────────────────────────────────

test_that("finite-horizon ddcm object stores time_ids", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    horizon    = 5L,
    control    = list(eval.max = 100L, iter.max = 80L)
  )
  expect_false(is.null(fit$time_ids))
  expect_length(fit$time_ids, fit$n_obs)
  expect_true(all(fit$time_ids >= 1L & fit$time_ids <= 5L))
})

test_that("infinite-horizon ddcm object has NULL time_ids", {
  dt  <- make_bus_fixture()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 200L, iter.max = 150L)
  )
  expect_null(fit$time_ids)
})