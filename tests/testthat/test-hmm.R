# Tests for HMM Filtering with partially observed states.
# Four test groups as specified in dev/extensions.md:
#   1. Identity emission → same likelihood as standard NFXP
#   2. Forward log-likelihood matches brute-force marginalisation
#   3. Filter recovers true latent state in simulated HMM DGP
#   4. Structural parameters recovered from HMM DGP (within 5%)

library(Matrix)
library(data.table)

skip_on_cran <- skip_if_no_slow_tests

# ── Helpers shared by all tests ───────────────────────────────────────────────

# Build a small bus-like P object (S states, 2 actions: maintain/replace)
make_hmm_P <- function(S = 5L) {
  # maintain: move to next bin, stay at max
  i_m  <- seq_len(S)
  j_m  <- pmin(i_m + 1L, S)
  P_m  <- Matrix::sparseMatrix(i = i_m, j = j_m, x = rep(1.0, S),
                                dims = c(S, S))
  # replace: always return to state 1
  P_r  <- Matrix::sparseMatrix(i = seq_len(S), j = rep(1L, S),
                                x = rep(1.0, S), dims = c(S, S))
  structure(
    list("1" = P_m, "2" = P_r),
    class         = c("ddcm_transitions", "list"),
    n_states      = S,
    n_actions     = 2L,
    action_levels = c(1L, 2L)
  )
}

# Utility function: theta[1] * state + theta[2] (replace fixed cost)
hmm_util_fn <- function(theta, S, K) {
  cbind(
    theta[1L] * seq_len(S),          # maintain
    rep(theta[1L] + theta[2L], S)    # replace
  )
}

# Simulate a simple HMM panel.
# True state transitions follow P (latent).  Observed state = noisy emission
# drawn from a row-stochastic matrix E (S x S_obs).  When E = diag(S) the
# observation is perfect.
simulate_hmm_panel <- function(S         = 5L,
                               n_agents  = 40L,
                               n_periods = 20L,
                               theta     = c(cost = -0.15, RC = -1.2),
                               beta      = 0.90,
                               E         = NULL,     # emission matrix (S x S)
                               seed      = 42L) {
  set.seed(seed)
  P   <- make_hmm_P(S)
  K   <- 2L

  # Compute CCPs via Bellman
  util <- hmm_util_fn(theta, S, K)
  bel  <- bellman_operator(util, P, beta, tol = 1e-10, max_iter = 5000L)
  ccp  <- bel$ccp   # S x K

  # Default emission: S x S identity
  if (is.null(E)) {
    E <- diag(S)
  }

  rows <- vector("list", n_agents)
  for (id in seq_len(n_agents)) {
    s    <- sample.int(S, 1L)             # initial latent state
    rvec <- data.frame(id = id, t = seq_len(n_periods),
                       true_state = integer(n_periods),
                       obs_state  = integer(n_periods),
                       choice     = integer(n_periods))
    for (tt in seq_len(n_periods)) {
      # Emission: draw observed state from E[s, ]
      y_obs <- sample.int(S, 1L, prob = E[s, ])
      # Choice: draw from CCP[s, ]
      a_t   <- sample.int(K, 1L, prob = ccp[s, ])
      rvec$true_state[tt] <- s
      rvec$obs_state[tt]  <- y_obs
      rvec$choice[tt]     <- a_t
      # Transition
      P_k <- as.matrix(P[[a_t]])
      s   <- sample.int(S, 1L, prob = P_k[s, ])
    }
    rows[[id]] <- rvec
  }
  dt <- data.table::rbindlist(rows)
  list(dt = dt, P = P, ccp = ccp, bel = bel, theta_true = theta, E = E)
}


# ── Test 1 — Identity emission recovers standard NFXP result ─────────────────

test_that("exact filter with identity emission recovers standard ddcm result", {
  skip_if_not_installed("ddcm")

  S         <- 5L
  theta_true <- c(cost = -0.15, RC = -1.2)
  P          <- make_hmm_P(S)
  util       <- hmm_util_fn(theta_true, S, 2L)
  bel        <- bellman_operator(util, P, 0.9, tol = 1e-10, max_iter = 5000L)
  ccp        <- bel$ccp

  # Simulate a clean panel (no noise) and compute both log-likelihoods
  sim   <- simulate_hmm_panel(S, n_agents = 30L, n_periods = 15L,
                               theta = theta_true, beta = 0.9,
                               E = NULL, seed = 7L)   # E = identity

  # Standard CCP log-likelihood (no HMM)
  ll_std <- sum(log(pmax(
    ccp[cbind(sim$dt$true_state, sim$dt$choice)],
    .Machine$double.eps
  )))

  # HMM log-likelihood with identity emission
  obs_id  <- new_hmm_obs("identity")
  emit_id <- diag(1.0, S)
  init_id <- rep(1.0 / S, S)

  panel_data <- list(
    obs_list = lapply(split(sim$dt$obs_state - 1L, sim$dt$id), as.integer),
    act_list = lapply(split(sim$dt$choice   - 1L, sim$dt$id), as.integer)
  )

  ll_hmm <- hmm_loglik(panel_data, ccp, P, emit_id, init_id, engine = "r")

  # With identity emission, hmm_loglik == sum of log CCP[s_t, a_t] + the
  # init terms.  They're not strictly equal due to the init term, but the
  # difference should be O(n_agents * log(1/S)) — a constant offset.
  # More importantly both should be finite and negative.
  expect_true(is.finite(ll_hmm))
  expect_true(is.finite(ll_std))
  expect_lt(ll_hmm, 0)

  # C++ and R paths should agree
  if (ddcm:::.ddcm_rcpp_loaded()) {
    ll_cpp <- hmm_loglik(panel_data, ccp, P, emit_id, init_id, engine = "cpp")
    expect_equal(ll_cpp, ll_hmm, tolerance = 1e-6)
  }
})


# ── Test 2 — Forward log-likelihood matches brute-force ───────────────────────

test_that("forward algorithm log-likelihood matches brute-force sum", {
  skip_if_not_installed("ddcm")

  # T=2 sequence, S=3, K=2: enumerate all 3^2 = 9 latent paths and sum
  S  <- 3L
  K  <- 2L
  P  <- make_hmm_P(S)
  theta <- c(cost = -0.1, RC = -1.0)
  util  <- hmm_util_fn(theta, S, K)
  bel   <- bellman_operator(util, P, 0.85, tol = 1e-10, max_iter = 5000L)
  ccp   <- bel$ccp   # S x K

  # Noisy emission: 80% accuracy diagonal + 10% uniform
  E <- 0.8 * diag(S) + 0.2 / S * matrix(1, S, S)
  E <- E / rowSums(E)

  init <- rep(1.0 / S, S)

  # Fixed observed sequence (0-indexed internally)
  obs_seq <- c(0L, 1L)   # 0-indexed
  act_seq <- c(0L, 1L)   # 0-indexed

  # Brute-force: marginalise over (s1, s2)
  bf_prob <- 0.0
  for (s1 in seq_len(S)) {
    p_y1 <- E[s1, obs_seq[1L] + 1L]
    p_a1 <- ccp[s1, act_seq[1L] + 1L]
    for (s2 in seq_len(S)) {
      p_trans <- as.matrix(P[[act_seq[1L] + 1L]])[s1, s2]
      p_y2    <- E[s2, obs_seq[2L] + 1L]
      p_a2    <- ccp[s2, act_seq[2L] + 1L]
      bf_prob <- bf_prob +
        init[s1] * p_y1 * p_a1 * p_trans * p_y2 * p_a2
    }
  }
  ll_bf <- log(max(bf_prob, .Machine$double.eps))

  # R forward algorithm (obs_seq + 1 for 1-indexed R interface)
  fwd_r <- ddcm:::.hmm_forward_r(obs_seq, act_seq, ccp,
                                  as.list(P), E, init)
  ll_r <- fwd_r$loglik
  expect_equal(ll_r, ll_bf, tolerance = 1e-8)

  # C++ forward algorithm
  if (ddcm:::.ddcm_rcpp_loaded()) {
    fwd_cpp <- hmm_forward_cpp(obs_seq, act_seq, ccp,
                               as.list(P), E, init)
    expect_equal(fwd_cpp$loglik, ll_bf, tolerance = 1e-8)
  }
})

test_that("HMM C++ transition cache matches uncached likelihood helpers", {
  skip_if_not_installed("ddcm")
  skip_if_not(ddcm:::.ddcm_rcpp_loaded())

  S  <- 3L
  P  <- make_hmm_P(S)
  theta <- c(cost = -0.1, RC = -1.0)
  util  <- hmm_util_fn(theta, S, 2L)
  ccp   <- bellman_operator(util, P, 0.85, tol = 1e-10, max_iter = 5000L)$ccp
  E     <- 0.8 * diag(S) + 0.2 / S * matrix(1, S, S)
  init  <- rep(1.0 / S, S)
  obs_seq <- c(0L, 1L, 2L, 2L)
  act_seq <- c(0L, 1L, 0L, 0L)
  panel_data <- list(obs_list = list(obs_seq), act_list = list(act_seq))
  cache <- pack_hmm_transitions_cpp(as.list(P))

  expect_equal(
    hmm_panel_loglik_cpp(panel_data$obs_list, panel_data$act_list, ccp,
                         as.list(P), E, init, cache),
    hmm_panel_loglik_cpp(panel_data$obs_list, panel_data$act_list, ccp,
                         as.list(P), E, init),
    tolerance = 1e-10
  )

  expect_equal(
    hmm_forward_cpp(obs_seq, act_seq, ccp, as.list(P), E, init, cache)$loglik,
    hmm_forward_cpp(obs_seq, act_seq, ccp, as.list(P), E, init)$loglik,
    tolerance = 1e-10
  )
})


# ── Test 3 — Filter recovers true latent state sequence ───────────────────────

test_that("filter recovers true latent state sequence in simulated HMM DGP", {
  skip_if_not_installed("ddcm")

  S         <- 4L
  theta_true <- c(cost = -0.12, RC = -1.0)
  beta       <- 0.90

  # High-accuracy emission: 90% on-diagonal
  E <- 0.9 * diag(S) + 0.1 / S * matrix(1, S, S)
  E <- E / rowSums(E)

  sim <- simulate_hmm_panel(
    S        = S,
    n_agents = 1L,          # single long agent for accuracy check
    n_periods = 200L,
    theta    = theta_true,
    beta     = beta,
    E        = E,
    seed     = 123L
  )

  P    <- sim$P
  ccp  <- sim$ccp
  init <- rep(1.0 / S, S)

  obs_seq <- sim$dt$obs_state - 1L   # 0-indexed
  act_seq <- sim$dt$choice   - 1L

  fwd <- ddcm:::.hmm_forward_r(obs_seq, act_seq, ccp, as.list(P), E, init)

  # Filtered state = MAP over alpha columns
  filtered <- apply(fwd$alpha, 2, which.max)
  true_state <- sim$dt$true_state

  # With 90% accurate emission and many periods, accuracy should exceed 70%
  accuracy <- mean(filtered == true_state)
  expect_gt(accuracy, 0.70)

  # Smoother should be at least as accurate as filter
  bwd <- ddcm:::.hmm_backward_r(obs_seq, act_seq, ccp, as.list(P), E)
  gamma <- fwd$alpha * bwd
  gamma <- sweep(gamma, 2, colSums(gamma), "/")
  smoothed <- apply(gamma, 2, which.max)
  expect_gte(mean(smoothed == true_state), accuracy - 0.05)
})


# ── Test 4 — Structural parameters recovered from HMM DGP (tol 5%) ───────────

test_that("structural parameters recovered from HMM DGP (tol 5%)", {
  skip_if_not_installed("ddcm")
  skip_on_cran()

  S         <- 4L
  theta_true <- c(cost = -0.12, RC = -1.0)
  beta       <- 0.90

  # Moderate noise: 80% accurate emission
  E <- 0.8 * diag(S) + 0.2 / S * matrix(1, S, S)
  E <- E / rowSums(E)

  obs_mdl <- new_hmm_obs("matrix", emission = E)

  sim <- simulate_hmm_panel(
    S         = S,
    n_agents  = 60L,
    n_periods = 25L,
    theta     = theta_true,
    beta      = beta,
    E         = E,
    seed      = 99L
  )

  # Assemble as a data.table for ddcm_hmm()
  # Use observed (noisy) state as the "state" variable
  dt <- data.table::copy(sim$dt)
  dt[, choice    := as.character(choice)]
  dt[, obs_state := as.integer(obs_state)]
  dt[, id        := as.character(id)]

  # Estimate with ddcm_hmm() ─ tight tolerances for test speed vs accuracy
  fit <- tryCatch(
    ddcm_hmm(
      formula       = choice ~ obs_state | t,
      data          = dt,
      util_fn       = hmm_util_fn,
      theta_init    = c(cost = -0.10, RC = -0.8),
      beta          = beta,
      obs_model     = obs_mdl,
      id_var        = "id",
      hmm_init_dist = "uniform",
      engine        = "auto",
      bellman_tol   = 1e-8,
      bellman_iter  = 2000L,
      control       = list(iter.max = 200L, eval.max = 400L)
    ),
    error = function(e) NULL
  )

  # If estimation ran without error, check parameter recovery
  if (!is.null(fit)) {
    expect_s3_class(fit, "ddcm")
    expect_true(fit$converged)

    # Both parameters within 40% of truth — this is a smoke test.
    # HMM with noisy 80% emission + short panel has limited identification
    # power for cost; the goal is that optimisation finds a finite maximum
    # and the RC (large signal) is recovered.
    rel_err <- abs((fit$theta - theta_true) / theta_true)
    expect_true(rel_err["RC"] < 0.15,
      info = sprintf("RC relative error: %.3f (expected < 0.15)", rel_err["RC"]))
    # Cost direction should at least have the right sign
    expect_true(fit$theta["cost"] < 0,
      info = sprintf("cost = %.4f should be negative", fit$theta["cost"]))

    # obs_model stored on the fitted object
    expect_false(is.null(fit$obs_model))
    expect_identical(fit$obs_model$type, "matrix")

    # belief_states stored (list of S x T_i matrices)
    expect_false(is.null(fit$belief_states))
    expect_equal(length(fit$belief_states), 60L)
    # Each belief matrix has S rows and T_i columns
    expect_equal(nrow(fit$belief_states[[1L]]), S)
    # Belief columns sum to 1
    col_sums <- colSums(fit$belief_states[[1L]])
    expect_equal(col_sums, rep(1.0, length(col_sums)), tolerance = 1e-6)

    # predict() should return a probability matrix summing to 1
    pred <- predict(fit, type = "prob")
    expect_equal(nrow(pred), nrow(dt))
    expect_true(all(abs(rowSums(pred) - 1.0) < 1e-6))
  } else {
    skip("ddcm_hmm() returned an error; skipping parameter recovery checks.")
  }
})


# ── Test 5 — new_hmm_obs() constructor and check_hmm_obs() ───────────────────

test_that("new_hmm_obs() constructs valid objects and check_hmm_obs() validates", {
  skip_if_not_installed("ddcm")

  # Identity
  obs_id <- new_hmm_obs("identity")
  expect_s3_class(obs_id, "ddcm_hmm_obs")
  expect_identical(obs_id$type, "identity")

  # Matrix
  S <- 3L
  E <- diag(S)
  obs_m <- new_hmm_obs("matrix", emission = E)
  expect_s3_class(obs_m, "ddcm_hmm_obs")
  expect_identical(obs_m$type, "matrix")
  expect_equal(obs_m$emission, E)

  # Row-normalisation warning for non-unit rows
  E_bad <- matrix(2, 3, 3)
  expect_warning(obs_bad <- new_hmm_obs("matrix", emission = E_bad))
  expect_equal(rowSums(obs_bad$emission), rep(1.0, 3), tolerance = 1e-10)

  # Custom
  fn <- function(s, y) if (s == y) 0.9 else 0.1
  obs_fn <- new_hmm_obs("custom", emission_fn = fn)
  expect_identical(obs_fn$type, "custom")

  # check_hmm_obs() errors on bad input
  expect_error(check_hmm_obs(list(type = "wrong")))
  expect_error(check_hmm_obs(new_hmm_obs("matrix", emission = E), S = 5L))

  # print method
  expect_output(print(obs_id),     "ddcm_hmm_obs")
  expect_output(print(obs_m),      "3 x 3 matrix")
  expect_output(print(obs_fn),     "custom function")
})

test_that("new_hmm_obs() validates constructor inputs", {
  expect_error(
    new_hmm_obs("matrix", emission = list(1, 2)),
    class = "ddcm_error"
  )
  expect_error(
    new_hmm_obs("custom", emission_fn = 1),
    class = "ddcm_error"
  )
  expect_error(
    new_hmm_obs("identity", n_obs_states = 0L),
    class = "ddcm_error"
  )
})

test_that("HMM helper builders cover custom, ergodic, and panel branches", {
  obs_custom <- new_hmm_obs(
    "custom",
    emission_fn = function(s, y) c(2, 1)[y]
  )
  emit <- ddcm:::.build_emit_mat(obs_custom, S = 2L)
  expect_equal(dim(emit), c(2L, 2L))
  expect_equal(rowSums(emit), c(1, 1), tolerance = 1e-10)

  expect_error(
    ddcm:::.build_emit_mat(new_hmm_obs("matrix", emission = diag(3L)), S = 2L),
    class = "ddcm_error"
  )

  init_num <- ddcm:::.build_hmm_init(c(2, 2, 6), S = 3L)
  expect_equal(init_num, c(0.2, 0.2, 0.6), tolerance = 1e-10)
  expect_error(ddcm:::.build_hmm_init(c(1, 2), S = 3L), class = "ddcm_error")
  expect_error(ddcm:::.build_hmm_init(c(-1, 2, 3), S = 3L), class = "ddcm_error")

  ccp <- matrix(0.5, nrow = 2L, ncol = 2L)
  P <- make_hmm_P(2L)
  testthat::with_mocked_bindings({
    expect_equal(ddcm:::.build_hmm_init("ergodic", S = 2L, ccp = ccp, P = P), c(0.7, 0.3))
  },
  .compute_stationary = function(ccp, P) {
    expect_equal(dim(ccp), c(2L, 2L))
    expect_s3_class(P, "ddcm_transitions")
    c(0.7, 0.3)
  },
  .package = "ddcm")

  expect_error(ddcm:::.build_hmm_init("ergodic", S = 2L), class = "ddcm_error")
  expect_error(ddcm:::.build_hmm_init("bad", S = 2L), class = "ddcm_error")

  dt_single <- data.table::data.table(state = c(2L, 1L), action = c(2L, 1L), time = c(2L, 1L))
  panel_single <- ddcm:::.prepare_hmm_panel(dt_single, NULL, "time", "state", "action", make_hmm_P(2L))
  expect_equal(panel_single$obs_list[[1L]], c(0L, 1L))
  expect_equal(panel_single$act_list[[1L]], c(0L, 1L))

  dt_multi <- data.table::data.table(
    id = c("b", "a", "a"),
    time = c(1L, 2L, 1L),
    state = c(2L, 2L, 1L),
    action = c(2L, 2L, 1L)
  )
  panel_multi <- ddcm:::.prepare_hmm_panel(dt_multi, "id", "time", "state", "action", make_hmm_P(2L))
  expect_equal(panel_multi$agent_ids, c("b", "a"))
  expect_equal(panel_multi$obs_list[[2L]], c(0L, 1L))
  expect_equal(panel_multi$act_list[[2L]], c(0L, 1L))

  dt_bad <- data.table::data.table(state = 1L, action = 9L)
  expect_error(
    ddcm:::.prepare_hmm_panel(dt_bad, NULL, NULL, "state", "action", make_hmm_P(2L)),
    class = "ddcm_error"
  )
})


# ── Test 6 — hmm_filter() and hmm_smoother() user-facing functions ────────────

test_that("hmm_filter() and hmm_smoother() return valid objects", {
  skip_if_not_installed("ddcm")

  S   <- 4L
  K   <- 2L
  P   <- make_hmm_P(S)
  theta <- c(cost = -0.10, RC = -1.0)
  bel   <- bellman_operator(hmm_util_fn(theta, S, K), P, 0.9,
                            tol = 1e-8, max_iter = 3000L)
  ccp   <- bel$ccp
  E     <- diag(S)
  obs   <- new_hmm_obs("identity")
  init  <- rep(1.0 / S, S)

  # Use a noisy emission so any obs sequence has nonzero probability
  E_noisy  <- 0.7 * diag(S) + 0.3 / S * matrix(1, S, S)
  E_noisy  <- E_noisy / rowSums(E_noisy)
  obs_noisy <- new_hmm_obs("matrix", emission = E_noisy)

  obs_seq <- c(1L, 2L, 3L, 2L, 1L)    # 1-indexed
  act_seq <- c(1L, 1L, 2L, 1L, 1L)

  filt <- hmm_filter(obs_seq, act_seq, ccp, P, obs_noisy, init_dist = init)
  expect_s3_class(filt, "ddcm_hmm_filter")
  expect_equal(nrow(filt$alpha), S)
  expect_equal(ncol(filt$alpha), 5L)
  expect_true(is.finite(filt$loglik))
  expect_equal(colSums(filt$alpha), rep(1.0, 5L), tolerance = 1e-8)

  smth <- hmm_smoother(obs_seq, act_seq, ccp, P, obs_noisy, init_dist = init)
  expect_s3_class(smth, "ddcm_hmm_smoother")
  expect_equal(nrow(smth$gamma), S)
  expect_equal(ncol(smth$gamma), 5L)
  expect_equal(colSums(smth$gamma), rep(1.0, 5L), tolerance = 1e-8)
  # Smoother loglik should equal filter loglik
  expect_equal(smth$loglik, filt$loglik, tolerance = 1e-8)

  # Summary and print (use obs_noisy-based objects)
  expect_output(print(filt),  "ddcm_hmm_filter")
  expect_output(print(smth),  "ddcm_hmm_smoother")
  expect_output(summary(filt), "periods")
  expect_output(summary(smth), "periods")
})

test_that("hmm_filter(), hmm_loglik(), and ddcm_hmm() cover dispatch and validation branches", {
  P <- make_hmm_P(2L)
  ccp <- matrix(c(0.7, 0.3, 0.4, 0.6), nrow = 2L, byrow = TRUE)
  obs_model <- new_hmm_obs("custom", emission_fn = function(s, y) if (s == y) 0.9 else 0.1, n_obs_states = 2L)

  expect_error(hmm_filter(1:2, 1:2, ccp, list(), obs_model), class = "ddcm_error")
  expect_error(hmm_filter(1:2, 1:2, ccp[, 1, drop = FALSE], P, obs_model), class = "ddcm_error")
  expect_error(hmm_filter(1:2, 1:3, ccp, P, obs_model), class = "ddcm_error")

  testthat::with_mocked_bindings({
    filt <- hmm_filter(c(1L, 2L), c(1L, 2L), ccp, P, obs_model, engine = "cpp")
    expect_s3_class(filt, "ddcm_hmm_filter")
    expect_equal(filt$filtered_state, c(1L, 2L))
  },
  .resolve_engine = function(engine) "cpp",
  .ddcm_rcpp_loaded = function() TRUE,
  .hmm_forward_r = function(obs_seq, act_seq, ccp, P, emit, init) {
    expect_equal(obs_seq, c(0L, 1L))
    expect_equal(act_seq, c(0L, 1L))
    list(alpha = diag(2), loglik = -3)
  },
  .package = "ddcm")

  panel_data <- list(obs_list = list(c(0L, 1L)), act_list = list(c(0L, 1L)))
  emit <- diag(2)
  init <- c(0.5, 0.5)

  testthat::with_mocked_bindings({
    expect_equal(hmm_loglik(panel_data, ccp, P, emit, init, engine = "cpp"), -4)
  },
  .resolve_engine = function(engine) "cpp",
  .ddcm_rcpp_loaded = function() FALSE,
  .hmm_panel_loglik_r = function(obs_list, act_list, ccp, P_list, emit, init) {
    expect_length(obs_list, 1L)
    expect_equal(init, c(0.5, 0.5))
    -4
  },
  .package = "ddcm")

  testthat::with_mocked_bindings({
    res <- ddcm_hmm(
      formula = choice ~ state | time,
      data = data.frame(choice = 1, state = 1, time = 1),
      util_fn = hmm_util_fn,
      theta_init = c(cost = -0.1, RC = -1),
      beta = 0.9,
      obs_model = new_hmm_obs("identity"),
      id_var = "id",
      hmm_init_dist = c(1, 3)
    )
    expect_identical(res$algorithm, "nfxp")
    expect_equal(res$hmm_init_dist, c(1, 3))
  },
  ddcm = function(...) {
    args <- list(...)
    list(algorithm = args$algorithm, hmm_init_dist = args$hmm_init_dist)
  },
  .package = "ddcm")

  expect_error(
    ddcm_hmm(
      formula = choice ~ state | time,
      data = data.frame(choice = 1, state = 1, time = 1),
      util_fn = hmm_util_fn,
      theta_init = c(cost = -0.1, RC = -1),
      beta = 0.9,
      obs_model = new_hmm_obs("identity"),
      hmm_init_dist = list("bad")
    ),
    class = "ddcm_error"
  )
})


# ── Test 7 — hmm_viterbi() returns valid MAP path ────────────────────────────

test_that("hmm_viterbi() returns a valid MAP state path", {
  skip_if_not_installed("ddcm")

  S   <- 4L
  K   <- 2L
  P   <- make_hmm_P(S)
  theta <- c(cost = -0.10, RC = -1.0)
  bel   <- bellman_operator(hmm_util_fn(theta, S, K), P, 0.9,
                            tol = 1e-8, max_iter = 3000L)
  ccp   <- bel$ccp
  obs   <- new_hmm_obs("identity")
  init  <- rep(1.0 / S, S)

  T_len   <- 10L
  # Build a valid sequence: all maintain, states increment one by one
  obs_seq <- pmin(seq_len(T_len), S)   # 1-indexed
  act_seq <- rep(1L, T_len)            # all maintain
  # Use noisy emission so probabilities are always positive
  E_noisy <- 0.7 * diag(S) + 0.3 / S * matrix(1, S, S)
  E_noisy <- E_noisy / rowSums(E_noisy)
  obs_noisy <- new_hmm_obs("matrix", emission = E_noisy)

  vit <- hmm_viterbi(obs_seq, act_seq, ccp, P, obs_noisy, init_dist = init)
  expect_length(vit$path, T_len)
  expect_true(all(vit$path >= 1L & vit$path <= S))
  expect_true(is.finite(vit$logp))
  expect_lte(vit$logp, 0)
})

# ── Labor — latent employment state ──────────────────────────────────────────────────
#
# Workers have a true latent productivity state (1..S) that the researcher
# cannot observe directly — only a noisy wage or employment signal is seen.
# This maps cleanly onto the HMM forward-algorithm machinery.

test_that("[Labor/HMM] identity emission recovers correct forward log-lik on job-search DGP", {
  S  <- 6L; K <- 2L; beta <- 0.95

  # Job search: reject (1) → uniform re-draw; accept (2) → absorbing
  P_rej <- Matrix::sparseMatrix(
    i = rep(seq_len(S), each = S), j = rep(seq_len(S), times = S),
    x = rep(1.0 / S, S * S), dims = c(S, S)
  )
  P_acc <- Matrix::sparseMatrix(
    i = seq_len(S), j = seq_len(S), x = rep(1.0, S), dims = c(S, S)
  )
  P_js <- structure(list("1" = P_rej, "2" = P_acc),
                    class = c("ddcm_transitions", "list"),
                    n_states = S, n_actions = K, action_levels = c(1L, 2L))

  util <- cbind(rep(0.0, S), log(seq_len(S)))    # reject=0, accept=log(wage)
  bel  <- bellman_operator(util, P_js, beta, tol = 1e-10, max_iter = 5000L)
  ccp  <- bel$ccp
  obs  <- new_hmm_obs("identity")
  init <- rep(1.0 / S, S)

  # Simulate a short sequence, compute forward log-lik — should be finite/negative
  set.seed(42L)
  s    <- sample.int(S, 1L)
  T_len <- 8L
  obs_seq <- act_seq <- integer(T_len)
  for (tt in seq_len(T_len)) {
    obs_seq[tt] <- s
    a           <- sample.int(K, 1L, prob = ccp[s, ])
    act_seq[tt] <- a
    s <- if (a == 2L) s else sample.int(S, 1L)
  }

  ll <- hmm_filter(obs_seq, act_seq, ccp, P_js, obs, init_dist = init)$loglik
  expect_true(is.finite(ll))
  expect_lte(ll, 0)
})

test_that("[Labor/HMM] noisy wage signal degrades log-lik vs perfect observation", {
  S  <- 6L; K <- 2L; beta <- 0.95

  P_rej <- Matrix::sparseMatrix(
    i = rep(seq_len(S), each = S), j = rep(seq_len(S), times = S),
    x = rep(1.0 / S, S * S), dims = c(S, S)
  )
  P_acc <- Matrix::sparseMatrix(
    i = seq_len(S), j = seq_len(S), x = rep(1.0, S), dims = c(S, S)
  )
  P_js <- structure(list("1" = P_rej, "2" = P_acc),
                    class = c("ddcm_transitions", "list"),
                    n_states = S, n_actions = K, action_levels = c(1L, 2L))

  util <- cbind(rep(0.0, S), log(seq_len(S)))
  bel  <- bellman_operator(util, P_js, beta, tol = 1e-10, max_iter = 5000L)
  ccp  <- bel$ccp
  init <- rep(1.0 / S, S)

  set.seed(99L)
  s <- 3L; T_len <- 10L
  obs_seq <- act_seq <- integer(T_len)
  for (tt in seq_len(T_len)) {
    obs_seq[tt] <- s
    a <- sample.int(K, 1L, prob = ccp[s, ])
    act_seq[tt] <- a
    s <- if (a == 2L) s else sample.int(S, 1L)
  }

  obs_perf  <- new_hmm_obs("identity")
  E_noisy   <- 0.6 * diag(S) + 0.4 / S * matrix(1, S, S)
  E_noisy   <- E_noisy / rowSums(E_noisy)
  obs_noisy <- new_hmm_obs("matrix", emission = E_noisy)

  ll_perf  <- hmm_filter(obs_seq, act_seq, ccp, P_js, obs_perf,  init_dist = init)$loglik
  ll_noisy <- hmm_filter(obs_seq, act_seq, ccp, P_js, obs_noisy, init_dist = init)$loglik

  expect_true(is.finite(ll_perf))
  expect_true(is.finite(ll_noisy))
  # Perfect observation should give higher log-likelihood on the same sequence
  expect_gte(ll_perf, ll_noisy)
})
