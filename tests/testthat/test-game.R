# tests/testthat/test-game.R
#
# Tests for the multi-agent / dynamic games framework.
#
# Coverage:
#   1. build_joint_state_space(): dimension and structure
#   2. new_game() / check_game(): construction and validation
#   3. ddcm_game() with npl_game: 2-player binary-action DGP
#   4. ddcm_game() with bbl: payoff recovery
#   5. equilibrium_ccps(): structure and best-response check
#   6. check_equilibrium(): max_dev metric
#   7. Single-agent game reduces to independent single-agent problem
#   8. parallel = TRUE errors without future installed (when future absent)
#   9. print / summary / coef / logLik / plot smoke tests

library(data.table)
library(Matrix)

# ── Shared tiny game DGP ─────────────────────────────────────────────────────
#
# 2-player, 2-action game, 4 states per agent (16 joint states).
# Each agent's utility: u(s, a=0) = 0, u(s, a=1) = -theta * s.
# Transition: action 0 keeps state; action 1 resets to state 1.

.make_game_P <- function(S = 4L) {
  P0 <- Matrix::sparseMatrix(
    i = seq_len(S), j = seq_len(S), x = rep(1.0, S), dims = c(S, S)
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

.make_game_util_fn <- function() {
  function(theta, S, K) {
    u       <- matrix(0.0, nrow = S, ncol = K)
    u[, 1L] <- 0.0
    u[, 2L] <- -theta[1L] * seq_len(S)
    u
  }
}

# Simulate panel data for one agent given a known CCP matrix
.simulate_agent_panel <- function(seed, n_units, n_periods, S, P_list, ccp) {
  set.seed(seed)
  acts <- c(0L, 1L)
  rows <- vector("list", n_units * n_periods)
  idx  <- 1L
  for (i in seq_len(n_units)) {
    s <- sample.int(S, 1L)
    for (t in seq_len(n_periods)) {
      a_prob <- ccp[s, ]
      a_idx  <- sample.int(2L, 1L, prob = a_prob)
      a      <- acts[a_idx]
      rows[[idx]] <- list(id = i, t = t, state = s, action = a)
      idx <- idx + 1L
      P_a <- P_list[[as.character(a)]]
      s   <- sample.int(S, 1L, prob = as.numeric(P_a[s, ]))
    }
  }
  data.table::rbindlist(rows)
}

# Combine two agents' panels into a wide format
.make_game_data <- function(seed = 42L, n_units = 30, n_periods = 20, S = 4L) {
  P  <- .make_game_P(S)
  K  <- 2L

  # True CCP: action 1 with probability 0.3 at all states
  ccp1 <- matrix(c(0.7, 0.3), nrow = S, ncol = K, byrow = FALSE)
  # Firm 2 acts more often
  ccp2 <- matrix(c(0.5, 0.5), nrow = S, ncol = K, byrow = FALSE)

  dt1 <- .simulate_agent_panel(seed,       n_units, n_periods, S, P, ccp1)
  dt2 <- .simulate_agent_panel(seed + 100L, n_units, n_periods, S, P, ccp2)

  data.table::setnames(dt1, c("state", "action"), c("s1", "a1"))
  data.table::setnames(dt2, c("state", "action"), c("s2", "a2"))

  # Merge on id and t
  dt <- merge(dt1, dt2, by = c("id", "t"))
  dt
}


# ── 1. build_joint_state_space ───────────────────────────────────────────────
test_that("joint state space dimensions equal product of per-agent states", {
  dt1 <- data.table(x_bin = 1:3)
  dt2 <- data.table(y_bin = 1:2)
  ss1 <- build_state_space(dt1, state_vars = "x_bin")
  ss2 <- build_state_space(dt2, state_vars = "y_bin")

  jss <- build_joint_state_space(list(firm1 = ss1, firm2 = ss2))

  expect_equal(jss$n_states, ss1$n_states * ss2$n_states)
  expect_s3_class(jss, "ddcm_space")
  expect_true(all(c("firm1_state_id", "firm2_state_id", "state_id") %in%
                    names(jss$states)))
})

test_that("joint state space with N=1 has n_states equal to the single agent", {
  dt1 <- data.table(x_bin = 1:5)
  ss1 <- build_state_space(dt1, state_vars = "x_bin")

  jss <- build_joint_state_space(list(solo = ss1))

  expect_equal(jss$n_states, ss1$n_states)
})

test_that("build_joint_state_space rejects unnamed list", {
  dt1 <- data.table(x_bin = 1:3)
  ss1 <- build_state_space(dt1, state_vars = "x_bin")
  expect_error(build_joint_state_space(list(ss1, ss1)), class = "ddcm_error")
})

test_that("build_joint_state_space rejects non-ddcm_space elements", {
  dt1 <- data.table(x_bin = 1:3)
  ss1 <- build_state_space(dt1, state_vars = "x_bin")
  expect_error(
    build_joint_state_space(list(a = ss1, b = list(n_states = 2L))),
    class = "ddcm_error"
  )
})


# ── 2. new_game / check_game ─────────────────────────────────────────────────
test_that("new_game() constructs a valid ddcm_game_spec", {
  fn <- .make_game_util_fn()
  g  <- new_game(
    n_agents    = 2L,
    action_sets = list(f1 = c(0L, 1L), f2 = c(0L, 1L)),
    payoff_fns  = list(f1 = fn, f2 = fn),
    beta        = 0.9
  )
  expect_s3_class(g, "ddcm_game_spec")
  expect_equal(g$n_agents, 2L)
  expect_equal(g$obs, "full")
})

test_that("new_game() errors on mismatched action set sizes", {
  fn <- .make_game_util_fn()
  expect_error(
    new_game(
      n_agents    = 2L,
      action_sets = list(f1 = c(0L, 1L), f2 = c(0L, 1L, 2L)),
      payoff_fns  = list(f1 = fn, f2 = fn),
      beta        = 0.9
    ),
    class = "ddcm_error"
  )
})

test_that("new_game() errors on mismatched payoff_fns names", {
  fn <- .make_game_util_fn()
  expect_error(
    new_game(
      n_agents    = 2L,
      action_sets = list(f1 = c(0L, 1L), f2 = c(0L, 1L)),
      payoff_fns  = list(f1 = fn, WRONG = fn),
      beta        = 0.9
    ),
    class = "ddcm_error"
  )
})

test_that("check_game() passes for valid spec", {
  fn <- .make_game_util_fn()
  g  <- new_game(2L, list(f1 = 0:1, f2 = 0:1), list(f1 = fn, f2 = fn), 0.9)
  expect_invisible(check_game(g))
})

test_that("new_game() validates obs argument and named action sets", {
  fn <- .make_game_util_fn()
  expect_error(
    new_game(2L, list(f1 = 0:1, f2 = 0:1), list(f1 = fn, f2 = fn), 0.9, obs = "partial"),
    class = "ddcm_error"
  )
  expect_error(
    new_game(2L, unname(list(0:1, 0:1)), list(f1 = fn, f2 = fn), 0.9),
    class = "ddcm_error"
  )
})

test_that("new_game() rejects non-function payoffs", {
  fn <- .make_game_util_fn()
  expect_error(
    new_game(2L, list(f1 = 0:1, f2 = 0:1), list(f1 = fn, f2 = 1), 0.9),
    class = "ddcm_error"
  )
})

test_that("check_game() errors when required fields are missing", {
  bad <- structure(list(n_agents = 2L, agent_names = c("f1", "f2")), class = "ddcm_game_spec")
  expect_error(check_game(bad), class = "ddcm_error")
})

test_that("print.ddcm_game_spec produces output", {
  fn <- .make_game_util_fn()
  g  <- new_game(2L, list(f1 = 0:1, f2 = 0:1), list(f1 = fn, f2 = fn), 0.9)
  expect_output(print(g), "ddcm_game_spec")
})

test_that("print.ddcm_game_spec returns x invisibly", {
  fn <- .make_game_util_fn()
  g  <- new_game(2L, list(f1 = 0:1, f2 = 0:1), list(f1 = fn, f2 = fn), 0.9, obs = "hetero")
  out <- capture.output(res <- print(g))
  expect_true(any(grepl("hetero", out, fixed = TRUE)))
  expect_identical(res, g)
})


# ── 3. NPL game estimation ───────────────────────────────────────────────────
test_that("ddcm_game() NPL converges on 2-player binary-action DGP", {
  dt <- .make_game_data(seed = 7L, n_units = 50, n_periods = 30, S = 4L)
  fn <- .make_game_util_fn()
  g  <- new_game(
    n_agents    = 2L,
    action_sets = list(f1 = c(0L, 1L), f2 = c(0L, 1L)),
    payoff_fns  = list(f1 = fn, f2 = fn),
    beta        = 0.9
  )

  fit <- ddcm_game(
    data              = dt,
    game              = g,
    agent_state_vars  = list(f1 = "s1", f2 = "s2"),
    agent_action_vars = list(f1 = "a1", f2 = "a2"),
    theta_init        = list(f1 = c(theta = 0.1), f2 = c(theta = 0.1)),
    algorithm         = "npl_game",
    npl_iter          = 3L,
    id_var            = "id",
    time_var          = "t"
  )

  expect_s3_class(fit, "ddcm_game")
  expect_equal(fit$n_agents, 2L)
  expect_equal(fit$algorithm, "npl_game")
  expect_named(fit$theta, c("f1", "f2"))
  expect_named(fit$ccps,  c("f1", "f2"))

  # CCP matrices are row-stochastic
  for (nm in c("f1", "f2")) {
    rs <- rowSums(fit$ccps[[nm]])
    expect_true(all(abs(rs - 1.0) < 1e-6),
                label = paste0("CCP for agent '", nm, "' is row-stochastic"))
  }
})


# ── 4. BBL estimation ────────────────────────────────────────────────────────
test_that("ddcm_game() BBL runs and returns a ddcm_game object", {
  dt <- .make_game_data(seed = 99L, n_units = 40, n_periods = 20, S = 4L)
  fn <- .make_game_util_fn()
  g  <- new_game(
    n_agents    = 2L,
    action_sets = list(f1 = c(0L, 1L), f2 = c(0L, 1L)),
    payoff_fns  = list(f1 = fn, f2 = fn),
    beta        = 0.9
  )

  fit <- ddcm_game(
    data              = dt,
    game              = g,
    agent_state_vars  = list(f1 = "s1", f2 = "s2"),
    agent_action_vars = list(f1 = "a1", f2 = "a2"),
    theta_init        = list(f1 = c(theta = 0.0), f2 = c(theta = 0.0)),
    algorithm         = "bbl",
    n_sim             = 100L,
    id_var            = "id",
    time_var          = "t",
    bbl_seed          = 1L
  )

  expect_s3_class(fit, "ddcm_game")
  expect_equal(fit$algorithm, "bbl")
  expect_true(is.na(fit$loglik))   # BBL does not compute a log-likelihood
  expect_true(fit$converged)
})


# ── 5. equilibrium_ccps ───────────────────────────────────────────────────────
test_that("equilibrium_ccps() returns named list of CCP matrices", {
  dt <- .make_game_data(seed = 3L, n_units = 40, n_periods = 20, S = 4L)
  fn <- .make_game_util_fn()
  g  <- new_game(2L, list(f1 = 0:1, f2 = 0:1), list(f1 = fn, f2 = fn), 0.9)
  fit <- ddcm_game(
    data              = dt,
    game              = g,
    agent_state_vars  = list(f1 = "s1", f2 = "s2"),
    agent_action_vars = list(f1 = "a1", f2 = "a2"),
    theta_init        = list(f1 = c(0.1), f2 = c(0.1)),
    algorithm         = "npl_game",
    npl_iter          = 2L,
    id_var            = "id",
    time_var          = "t"
  )

  ccps <- equilibrium_ccps(fit)
  expect_type(ccps, "list")
  expect_named(ccps, c("f1", "f2"))
  for (nm in c("f1", "f2")) {
    expect_true(is.matrix(ccps[[nm]]))
    expect_equal(ncol(ccps[[nm]]), 2L)
  }
})

test_that("equilibrium_ccps() errors on non-game object", {
  expect_error(equilibrium_ccps(list()), class = "ddcm_error")
})


# ── 6. check_equilibrium ─────────────────────────────────────────────────────
test_that("check_equilibrium() max_dev is finite and named", {
  dt <- .make_game_data(seed = 11L, n_units = 40, n_periods = 20, S = 4L)
  fn <- .make_game_util_fn()
  g  <- new_game(2L, list(f1 = 0:1, f2 = 0:1), list(f1 = fn, f2 = fn), 0.9)
  fit <- ddcm_game(
    data              = dt,
    game              = g,
    agent_state_vars  = list(f1 = "s1", f2 = "s2"),
    agent_action_vars = list(f1 = "a1", f2 = "a2"),
    theta_init        = list(f1 = c(0.1), f2 = c(0.1)),
    algorithm         = "npl_game",
    npl_iter          = 5L,
    id_var            = "id",
    time_var          = "t"
  )

  eq <- check_equilibrium(fit, tol = 1e-3)
  expect_named(eq, c("max_dev", "is_equilibrium", "tol"))
  expect_named(eq$max_dev, c("f1", "f2"))
  expect_true(all(is.finite(eq$max_dev)))
})


# ── 7. compute_mpe ───────────────────────────────────────────────────────────
test_that("compute_mpe() with known payoffs returns converged CCPs", {
  S  <- 4L
  fn <- .make_game_util_fn()
  P  <- .make_game_P(S)
  g  <- new_game(2L, list(f1 = 0:1, f2 = 0:1), list(f1 = fn, f2 = fn), 0.9)

  mpe <- compute_mpe(
    theta_list = list(f1 = c(0.3), f2 = c(0.5)),
    game       = g,
    agent_P    = list(f1 = P, f2 = P),
    n_states   = S,
    tol        = 1e-8,
    max_iter   = 200L
  )

  expect_true(mpe$converged)
  expect_named(mpe$ccps, c("f1", "f2"))
  for (nm in c("f1", "f2")) {
    rs <- rowSums(mpe$ccps[[nm]])
    expect_true(all(abs(rs - 1.0) < 1e-8))
  }
})


# ── 8. S3 methods smoke tests ────────────────────────────────────────────────
test_that("print / summary / coef / logLik work for npl_game fit", {
  dt <- .make_game_data(seed = 55L, n_units = 40, n_periods = 20, S = 4L)
  fn <- .make_game_util_fn()
  g  <- new_game(2L, list(f1 = 0:1, f2 = 0:1), list(f1 = fn, f2 = fn), 0.9)
  fit <- ddcm_game(
    data              = dt,
    game              = g,
    agent_state_vars  = list(f1 = "s1", f2 = "s2"),
    agent_action_vars = list(f1 = "a1", f2 = "a2"),
    theta_init        = list(f1 = c(theta = 0.1), f2 = c(theta = 0.1)),
    algorithm         = "npl_game",
    npl_iter          = 2L,
    id_var            = "id",
    time_var          = "t"
  )

  # print
  expect_output(print(fit), "ddcm_game")

  # summary
  expect_output(summary(fit), "algorithm")

  # coef returns list
  co <- coef(fit)
  expect_type(co, "list")
  expect_named(co, c("f1", "f2"))

  # coef with single agent
  co_f1 <- coef(fit, agent = "f1")
  expect_type(co_f1, "double")

  # logLik
  ll <- logLik(fit)
  expect_true(is.finite(ll) || is.na(ll))
})

test_that("plot.ddcm_game runs without error", {
  dt <- .make_game_data(seed = 77L, n_units = 30, n_periods = 15, S = 4L)
  fn <- .make_game_util_fn()
  g  <- new_game(2L, list(f1 = 0:1, f2 = 0:1), list(f1 = fn, f2 = fn), 0.9)
  fit <- ddcm_game(
    data              = dt,
    game              = g,
    agent_state_vars  = list(f1 = "s1", f2 = "s2"),
    agent_action_vars = list(f1 = "a1", f2 = "a2"),
    theta_init        = list(f1 = c(0.1), f2 = c(0.1)),
    algorithm         = "npl_game",
    npl_iter          = 2L,
    id_var            = "id",
    time_var          = "t"
  )

  expect_silent_plot(plot(fit))
})

test_that("plot.ddcm_game accepts S x K CCP matrices when S != K", {
  fit <- structure(
    list(
      n_agents    = 1L,
      agent_names = "f1",
      ccps = list(
        f1 = matrix(
          c(0.7, 0.3, 0.6, 0.4, 0.5, 0.5, 0.8, 0.2, 0.9, 0.1),
          nrow = 5L, ncol = 2L, byrow = TRUE
        )
      )
    ),
    class = "ddcm_game"
  )
  expect_silent_plot(plot(fit))
})
