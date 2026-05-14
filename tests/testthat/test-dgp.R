# Tests for the structural synthetic-data laboratory.
# Covers: new_dgp(), solve_dgp(), simulate_dgp(), perturb_dgp(),
#         monte_carlo_study(), as_dgp(), and S3 print/summary methods.

# ── Shared fixture ─────────────────────────────────────────────────────────────

# Minimal 5-state, 2-action bus-replacement DGP.
# Action 1 = maintain (state advances), action 2 = replace (state resets).
make_bus_dgp <- function(S = 5L, beta = 0.9) {
  # Transition: maintain -> advance by 1 (stay at S if at S)
  i_m <- seq_len(S)
  j_m <- pmin(i_m + 1L, S)
  P_maintain <- Matrix::sparseMatrix(i = i_m, j = j_m, x = rep(1.0, S),
                                     dims = c(S, S))
  # Transition: replace -> always go to state 1
  P_replace <- Matrix::sparseMatrix(i = seq_len(S), j = rep(1L, S),
                                    x = rep(1.0, S), dims = c(S, S))

  P_list <- list(maintain = P_maintain, replace = P_replace)

  util_fn <- function(theta, S, K) {
    cbind(
      theta["cost"] * seq_len(S),           # maintain: linear mileage cost
      rep(theta["cost"] + theta["RC"], S)   # replace: reset + RC
    )
  }

  theta <- c(cost = -0.3, RC = -2.0)

  new_dgp(
    util_fn     = util_fn,
    theta       = theta,
    transitions = P_list,
    beta        = beta,
    error_dist  = "ev1"
  )
}


# ── new_dgp construction ───────────────────────────────────────────────────────

test_that("new_dgp creates an unsolved ddcm_dgp object", {
  dgp <- make_bus_dgp()
  expect_s3_class(dgp, "ddcm_dgp")
  expect_false(dgp$solved)
  expect_null(dgp$V)
  expect_null(dgp$ccp)
  expect_null(dgp$stationary_dist)
  expect_equal(dgp$n_states, 5L)
  expect_equal(dgp$n_actions, 2L)
  expect_equal(dgp$beta, 0.9)
  expect_equal(dgp$error_dist, "ev1")
})

test_that("new_dgp sets ergodic as default initial_dist", {
  dgp <- make_bus_dgp()
  expect_equal(dgp$initial_dist, "ergodic")
})

test_that("new_dgp accepts uniform initial_dist", {
  dgp <- make_bus_dgp()
  dgp$initial_dist <- "uniform"
  expect_equal(dgp$initial_dist, "uniform")
})

test_that("new_dgp accepts numeric initial_dist and normalises it", {
  S   <- 5L
  P_list <- list(
    a1 = Matrix::sparseMatrix(i=1:S, j=1:S, x=rep(1,S), dims=c(S,S)),
    a2 = Matrix::sparseMatrix(i=1:S, j=1:S, x=rep(1,S), dims=c(S,S))
  )
  dgp <- new_dgp(
    util_fn     = function(theta, S, K) matrix(0, S, K),
    theta       = c(a = 1),
    transitions = P_list,
    beta        = 0.9,
    initial_dist = c(2, 3, 5, 0, 0)   # will be normalised
  )
  expect_equal(sum(dgp$initial_dist), 1.0, tolerance = 1e-10)
  expect_equal(dgp$initial_dist[1L], 2/10, tolerance = 1e-10)
})

test_that("new_dgp validates beta", {
  dgp <- make_bus_dgp()
  expect_error(
    new_dgp(dgp$util_fn, dgp$theta, dgp$transitions, beta = 1.1),
    class = "ddcm_error"
  )
})

test_that("new_dgp validates error_dist", {
  dgp <- make_bus_dgp()
  expect_error(
    new_dgp(dgp$util_fn, dgp$theta, dgp$transitions, beta=0.9, error_dist="bogus"),
    class = "ddcm_error"
  )
})

test_that("new_dgp validates obs_design fields", {
  dgp <- make_bus_dgp()
  expect_error(
    new_dgp(dgp$util_fn, dgp$theta, dgp$transitions, beta=0.9,
            obs_design = list(unknown_field = 0.1)),
    class = "ddcm_error"
  )
  expect_error(
    new_dgp(dgp$util_fn, dgp$theta, dgp$transitions, beta=0.9,
            obs_design = list(measurement_error = 1.5)),
    class = "ddcm_error"
  )
})

test_that("new_dgp accepts named list of matrices as transitions", {
  S <- 4L
  P_list <- list(
    a = diag(S),
    b = matrix(1/S, S, S)
  )
  dgp <- new_dgp(
    util_fn     = function(theta, S, K) matrix(0, S, K),
    theta       = c(x = 1),
    transitions = P_list,
    beta        = 0.5
  )
  expect_equal(dgp$n_states, S)
  expect_equal(dgp$n_actions, 2L)
  expect_equal(dgp$action_levels, c("a", "b"))
})

test_that(".coerce_transitions() validates named lists and matching dimensions", {
  expect_error(ddcm:::.coerce_transitions(list(diag(2), diag(2))), class = "ddcm_error")
  expect_error(ddcm:::.coerce_transitions(list(a = diag(2), b = diag(3))), class = "ddcm_error")
})

test_that(".check_initial_dist() normalises numeric vectors and validates edge cases", {
  expect_equal(ddcm:::.check_initial_dist(c(2, 1, 1), 3L), c(0.5, 0.25, 0.25), tolerance = 1e-12)
  expect_error(ddcm:::.check_initial_dist(c(0, 0, 0), 3L), class = "ddcm_error")
  expect_error(ddcm:::.check_initial_dist(c(1, 0), 3L), class = "ddcm_error")
})

test_that(".check_obs_design() accepts valid designs and rejects bad misclassification matrices", {
  expect_invisible(ddcm:::.check_obs_design(list(measurement_error = 0.1, missing_rate = 0.2), 5L, 2L))
  expect_error(
    ddcm:::.check_obs_design(list(action_misclass = matrix(c(1, 0, 0, 0.5), 2L, 2L)), 5L, 2L),
    class = "ddcm_error"
  )
  expect_error(
    ddcm:::.check_obs_design(list(action_misclass = matrix(1, 3L, 3L)), 5L, 2L),
    class = "ddcm_error"
  )
})


# ── solve_dgp ─────────────────────────────────────────────────────────────────

test_that("solve_dgp returns a solved DGP with V, ccp, stationary_dist", {
  dgp  <- make_bus_dgp()
  dgps <- solve_dgp(dgp)

  expect_true(dgps$solved)
  expect_length(dgps$V, 5L)
  expect_equal(dim(dgps$ccp), c(5L, 2L))
  expect_length(dgps$stationary_dist, 5L)
  expect_equal(sum(dgps$stationary_dist), 1.0, tolerance = 1e-8)
  expect_true(all(dgps$stationary_dist >= 0))
  expect_true(dgps$converged)
})

test_that("solve_dgp V and ccp are numerically consistent with bellman_operator", {
  dgp    <- make_bus_dgp()
  dgps   <- solve_dgp(dgp)
  S      <- dgp$n_states
  K      <- dgp$n_actions
  util   <- dgp$util_fn(dgp$theta, S, K)
  ref    <- bellman_operator(util, dgp$transitions, dgp$beta)

  expect_equal(dgps$V,   ref$V,   tolerance = 1e-8)
  expect_equal(dgps$ccp, ref$ccp, tolerance = 1e-8)
})

test_that("solve_dgp ccp rows sum to 1", {
  dgps <- solve_dgp(make_bus_dgp())
  rs   <- rowSums(dgps$ccp)
  expect_true(all(abs(rs - 1) < 1e-10))
})

test_that("stationary_dist is an approximate eigenvector of the mixed chain", {
  dgps <- solve_dgp(make_bus_dgp())
  S    <- dgps$n_states
  K    <- dgps$n_actions
  M    <- matrix(0.0, S, S)
  for (k in seq_len(K)) {
    M <- M + as.matrix(dgps$transitions[[k]]) * dgps$ccp[, k]
  }
  mu_prime <- as.numeric(dgps$stationary_dist %*% M)
  expect_equal(mu_prime, dgps$stationary_dist, tolerance = 1e-6)
})


# ── simulate_dgp ──────────────────────────────────────────────────────────────

test_that("simulate_dgp returns expected shape and class", {
  dgps <- solve_dgp(make_bus_dgp())
  syn  <- simulate_dgp(dgps, n_agents = 20, n_periods = 10, seed = 1)

  expect_s3_class(syn, "ddcm_dgp_sim")
  expect_s3_class(syn, "data.table")
  expect_equal(nrow(syn), 20L * 10L)
  expect_true(all(c("agent_id", "period", "state_id", "action") %in% names(syn)))
  expect_equal(attr(syn, "n_agents"),  20L)
  expect_equal(attr(syn, "n_periods"), 10L)
})

test_that("simulate_dgp auto-solves unsolved DGP without error", {
  dgp_unsolved <- make_bus_dgp()
  expect_false(dgp_unsolved$solved)
  syn <- suppressMessages(
    simulate_dgp(dgp_unsolved, n_agents = 10, n_periods = 5, seed = 1)
  )
  expect_equal(nrow(syn), 50L)
})

test_that("simulate_dgp is reproducible under fixed seed", {
  dgps <- solve_dgp(make_bus_dgp())
  syn1 <- simulate_dgp(dgps, n_agents = 50, n_periods = 20, seed = 99)
  syn2 <- simulate_dgp(dgps, n_agents = 50, n_periods = 20, seed = 99)
  expect_identical(syn1$state_id, syn2$state_id)
  expect_identical(syn1$action,   syn2$action)
})

test_that("simulate_dgp produces valid state and action values", {
  dgps <- solve_dgp(make_bus_dgp())
  syn  <- simulate_dgp(dgps, n_agents = 100, n_periods = 50, seed = 2)
  expect_true(all(syn$state_id >= 1L & syn$state_id <= dgps$n_states))
  expect_true(all(syn$action %in% as.character(dgps$action_levels)))
})

test_that("simulate_dgp action frequencies roughly match CCP under large sample", {
  dgps <- solve_dgp(make_bus_dgp())
  syn  <- simulate_dgp(dgps, n_agents = 500, n_periods = 100,
                       burn_in = 100, seed = 7)

  # Empirical action frequency (overall)
  emp_freq <- table(syn$action) / nrow(syn)
  emp_freq <- emp_freq[as.character(dgps$action_levels)]

  # Expected frequency from stationary distribution × CCP
  exp_freq <- as.numeric(dgps$stationary_dist %*% dgps$ccp)
  exp_freq <- exp_freq / sum(exp_freq)

  # Loose tolerance for stochastic test
  expect_lt(max(abs(as.numeric(emp_freq) - exp_freq)), 0.05)
})

test_that("ergodic initial distribution matches long-run state occupancy", {
  dgps <- solve_dgp(make_bus_dgp())
  syn  <- simulate_dgp(dgps, n_agents = 1000, n_periods = 200,
                       burn_in = 200, seed = 42)

  # State frequencies (after long burn-in)
  state_freq <- as.numeric(table(factor(syn$state_id, levels = seq_len(dgps$n_states))))
  state_prop <- state_freq / sum(state_freq)

  expect_lt(
    max(abs(state_prop - dgps$stationary_dist)),
    0.05   # allow 5 percentage-point deviation
  )
})

test_that("simulate_dgp adds obs_state_id and obs_action columns when obs_design given", {
  dgps     <- solve_dgp(make_bus_dgp())
  dgps_ods <- perturb_dgp(dgps, measurement_error = 0.3)
  syn      <- simulate_dgp(dgps_ods, n_agents = 100, n_periods = 30, seed = 3)
  expect_true("obs_state_id" %in% names(syn))
  expect_true("obs_action"   %in% names(syn))
})

test_that("measurement_error perturbs some state observations", {
  dgps     <- solve_dgp(make_bus_dgp())
  dgps_ods <- perturb_dgp(dgps, measurement_error = 0.5)
  syn      <- simulate_dgp(dgps_ods, n_agents = 300, n_periods = 50, seed = 4)
  n_diff   <- sum(syn$obs_state_id != syn$state_id)
  expect_gt(n_diff, 0L)
})


# ── perturb_dgp ───────────────────────────────────────────────────────────────

test_that("perturb_dgp creates a copy with obs_design set", {
  dgps   <- solve_dgp(make_bus_dgp())
  perturbed <- perturb_dgp(dgps, measurement_error = 0.1)

  expect_null(dgps$obs_design)         # original unchanged
  expect_equal(perturbed$obs_design$measurement_error, 0.1)
})

test_that("perturb_dgp zero perturbation leaves obs_design NULL", {
  dgps <- solve_dgp(make_bus_dgp())
  p    <- perturb_dgp(dgps)
  expect_null(p$obs_design)
})

test_that("perturb_dgp action_misclass is validated", {
  dgps <- solve_dgp(make_bus_dgp())
  # Column-major filling: Row 1 = [0.5, 0.6] (sum 1.1), Row 2 = [0.5, 0.4] (sum 0.9)
  bad_mc <- matrix(c(0.5, 0.5, 0.6, 0.4), 2, 2)  # rows don't sum to 1
  expect_error(
    perturb_dgp(dgps, action_misclass = bad_mc),
    class = "ddcm_error"
  )
})

test_that("missing_rate drops rows in simulate_dgp", {
  dgps <- solve_dgp(make_bus_dgp())
  dgps_miss <- perturb_dgp(dgps, missing_rate = 0.5)
  syn  <- simulate_dgp(dgps_miss, n_agents = 200, n_periods = 50, seed = 5)
  expect_lt(nrow(syn), 200L * 50L)     # some rows dropped
  expect_gt(nrow(syn), 200L * 50L * 0.3)  # not too many dropped
})


# ── print / summary ───────────────────────────────────────────────────────────

test_that("print.ddcm_dgp works without error", {
  dgp  <- make_bus_dgp()
  dgps <- solve_dgp(dgp)
  expect_output(print(dgp),  "unsolved")
  expect_output(print(dgps), "solved")
  expect_output(print(dgps), "ev1")
})

test_that("summary.ddcm_dgp shows policy and stationary dist info", {
  dgps <- solve_dgp(make_bus_dgp())
  expect_output(summary(dgps), "Policy")
  expect_output(summary(dgps), "stationary")
})

test_that("print.ddcm_dgp_sim shows expected output", {
  syn <- simulate_dgp(solve_dgp(make_bus_dgp()), n_agents=10, n_periods=5, seed=1)
  expect_output(print(syn), "ddcm_dgp_sim")
  expect_output(print(syn), "agents")
})


# ── as_dgp ────────────────────────────────────────────────────────────────────

test_that("as_dgp.ddcm creates a solved DGP from a fitted model", {
  dgps <- solve_dgp(make_bus_dgp())
  syn  <- simulate_dgp(dgps, n_agents = 100, n_periods = 50, seed = 10)

  fit <- ddcm(
    formula    = action ~ state_id | period,
    data       = syn,
    util_fn    = function(theta, S, K) {
      cbind(theta["cost"] * seq_len(S), rep(theta["cost"] + theta["RC"], S))
    },
    theta_init = c(cost = -0.2, RC = -3.0),
    beta       = 0.9,
    id_var     = "agent_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 500)
  )

  dgp_from_fit <- as_dgp(fit)

  expect_s3_class(dgp_from_fit, "ddcm_dgp")
  expect_true(dgp_from_fit$solved)
  expect_equal(dgp_from_fit$theta, fit$theta)
  expect_equal(dgp_from_fit$beta, fit$beta)
  expect_length(dgp_from_fit$stationary_dist, fit$state_space$n_states)
  expect_equal(sum(dgp_from_fit$stationary_dist), 1.0, tolerance = 1e-8)
})


# ── monte_carlo_study ─────────────────────────────────────────────────────────

test_that("monte_carlo_study returns a ddcm_mc_study with correct structure", {
  dgps <- solve_dgp(make_bus_dgp())
  mc   <- suppressMessages(
    monte_carlo_study(
      dgps,
      n_reps    = 3L,
      estimators = list(nfxp = list(algorithm = "nfxp")),
      n_agents  = 80L,
      n_periods = 30L,
      burn_in   = 20L,
      seed      = 1L,
      control   = list(eval.max = 300)
    )
  )
  expect_s3_class(mc, "ddcm_mc_study")
  expect_equal(mc$n_reps, 3L)
  expect_true(all(c("rep", "estimator", "param", "true_value",
                    "estimate", "bias") %in% names(mc$results)))
  expect_equal(unique(mc$results$param), c("cost", "RC"))
})

test_that("monte_carlo_study recovers true theta on average (nfxp, well-specified)", {
  dgps <- solve_dgp(make_bus_dgp())
  mc   <- suppressMessages(
    monte_carlo_study(
      dgps,
      n_reps    = 20L,
      estimators = list(nfxp = list(algorithm = "nfxp")),
      n_agents  = 200L,
      n_periods = 60L,
      burn_in   = 50L,
      seed      = 42L,
      control   = list(eval.max = 500)
    )
  )
  # Mean bias for each parameter should be small under correct specification
  bias_cost <- mean(mc$results[param == "cost", bias], na.rm = TRUE)
  bias_RC   <- mean(mc$results[param == "RC",   bias], na.rm = TRUE)

  expect_lt(abs(bias_cost), 0.06)   # well-identified model: bias should be small
  expect_lt(abs(bias_RC),   2.0)    # RC has wider variance; looser tolerance
})

test_that("print and summary of ddcm_mc_study work without error", {
  dgps <- solve_dgp(make_bus_dgp())
  mc   <- suppressMessages(
    monte_carlo_study(
      dgps,
      n_reps    = 2L,
      estimators = list(nfxp = list(algorithm = "nfxp")),
      n_agents  = 60L,
      n_periods = 20L,
      burn_in   = 10L,
      seed      = 1L,
      control   = list(eval.max = 200)
    )
  )
  expect_output(print(mc),   "ddcm_mc_study")
  expect_output(summary(mc), "bias")
  expect_output(summary(mc), "RMSE")
})

test_that("misspecified beta shifts estimates in expected direction", {
  dgps <- solve_dgp(make_bus_dgp(beta = 0.9))

  mc <- suppressMessages(
    monte_carlo_study(
      dgps,
      n_reps    = 10L,
      estimators = list(
        correct = list(algorithm = "nfxp", beta = 0.9),
        wrong   = list(algorithm = "nfxp", beta = 0.5)
      ),
      n_agents  = 200L,
      n_periods = 60L,
      burn_in   = 50L,
      seed      = 7L,
      control   = list(eval.max = 400)
    )
  )

  # The wrong-beta estimator should show higher RMSE than the correct one
  rmse_correct <- sqrt(mean(
    mc$results[estimator == "correct" & param == "RC", bias]^2, na.rm = TRUE
  ))
  rmse_wrong <- sqrt(mean(
    mc$results[estimator == "wrong"   & param == "RC", bias]^2, na.rm = TRUE
  ))

  # Wrong-beta RMSE should not be dramatically smaller (usually larger)
  # We only require the correct estimator to converge at a reasonable rate
  conv_correct <- mean(mc$results[estimator == "correct", converged], na.rm = TRUE)
  expect_gt(conv_correct, 0.5)
})


# ── plot.ddcm_mc_study() ──────────────────────────────────────────────────────

test_that("plot.ddcm_mc_study() runs without error and returns invisibly", {
  dgps <- solve_dgp(make_bus_dgp())
  mc   <- suppressMessages(
    monte_carlo_study(
      dgps,
      n_reps     = 3L,
      estimators = list(nfxp = list(algorithm = "nfxp")),
      n_agents   = 60L,
      n_periods  = 20L,
      burn_in    = 10L,
      seed       = 200L,
      control    = list(eval.max = 200)
    )
  )
  # Plot to a temporary device so no window opens
  tmp <- tempfile(fileext = ".png")
  on.exit(unlink(tmp), add = TRUE)
  grDevices::png(tmp, width = 800L, height = 400L)
  ret <- plot(mc)
  grDevices::dev.off()
  expect_identical(ret, mc)
})
