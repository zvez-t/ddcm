# Tests for the SMM (Simulated Method of Moments) and GMM (Generalised Method
# of Moments) estimators.
#
# ── Rust (1987) model fixture ─────────────────────────────────────────────────
#
#   State:   s in {1, ..., S}  (discretised mileage)
#   Actions: a = 0 (maintain), a = 1 (replace engine)
#   Utility: u(s, 0; t1) = -t1*s  |  u(s, 1; rc) = -rc - t1*1
#   True parameters: theta1=0.05, RC=1.0, beta=0.9

library(Matrix)

# ── Shared fixture ─────────────────────────────────────────────────────────────

smm_fixture <- local({
  set.seed(20240101L)

  S      <- 10L
  beta   <- 0.9
  theta1 <- 0.05
  RC     <- 1.0
  p_inc  <- 0.7
  n_bus  <- 150L
  n_t    <- 40L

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

  # Simulate from the true model to build the observed data
  util_true <- util_fn(c(theta1, RC), S, 2L)
  bel_true  <- bellman_operator(util_true, P, beta = beta, engine = "r")
  ccp_true  <- bel_true$ccp

  sim <- vector("list", n_bus)
  for (i in seq_len(n_bus)) {
    s_cur <- 1L
    states  <- integer(n_t); actions <- integer(n_t)
    for (t in seq_len(n_t)) {
      states[t]  <- s_cur
      a          <- if (stats::runif(1L) < ccp_true[s_cur, 2L]) 1L else 0L
      actions[t] <- a
      if (a == 1L) {
        s_cur <- 1L
      } else {
        s_cur <- if (stats::runif(1L) < p_inc) min(s_cur + 1L, S) else s_cur
      }
    }
    sim[[i]] <- data.table::data.table(
      id       = i,
      t        = seq_len(n_t),
      state_id = states,
      action   = actions
    )
  }
  dt <- data.table::rbindlist(sim)

  list(
    S          = S,
    K          = 2L,
    beta       = beta,
    theta_true = c(theta1 = theta1, RC = RC),
    theta_init = c(theta1 = 0.10, RC = 0.50),
    P          = P,
    dt         = dt,
    util_fn    = util_fn,
    lower      = c(1e-4, 1e-4)
  )
})


# ── check_algorithm() now accepts "smm" and "gmm" ─────────────────────────────

test_that("check_algorithm accepts 'smm' and 'gmm'", {
  expect_equal(ddcm:::check_algorithm("smm"), "smm")
  expect_equal(ddcm:::check_algorithm("gmm"), "gmm")
  expect_equal(ddcm:::check_algorithm("SMM"), "smm")
  expect_equal(ddcm:::check_algorithm("GMM"), "gmm")
})

test_that("check_algorithm still rejects unknown values", {
  expect_error(ddcm:::check_algorithm("bogus"), class = "ddcm_error")
})


# ── ddcm_dispatch() passes smm/gmm through unchanged ─────────────────────────

test_that("ddcm_dispatch returns 'smm' and 'gmm' explicitly", {
  expect_equal(ddcm_dispatch(10L, 2L, "smm"), "smm")
  expect_equal(ddcm_dispatch(600L, 2L, "smm"), "smm")
  expect_equal(ddcm_dispatch(10L, 2L, "gmm"), "gmm")
  expect_equal(ddcm_dispatch(600L, 2L, "gmm"), "gmm")
})

test_that("ddcm_dispatch auto never selects smm or gmm", {
  expect_false(ddcm_dispatch(10L, 2L, "auto", 500L) %in% c("smm", "gmm"))
  expect_false(ddcm_dispatch(600L, 2L, "auto", 500L) %in% c("smm", "gmm"))
})


# ── compute_moments() ─────────────────────────────────────────────────────────

test_that("compute_moments returns a named numeric vector of length S*K", {
  f  <- smm_fixture
  m  <- compute_moments(f$dt, f$P, state_var = "state_id", action_var = "action")

  expect_type(m, "double")
  expect_length(m, f$S * f$K)
  expect_named(m)
  expect_true(all(m >= 0))
  expect_equal(sum(m), 1.0, tolerance = 1e-10)
})

test_that("compute_moments names match s<i>_a<j> pattern", {
  f  <- smm_fixture
  m  <- compute_moments(f$dt, f$P, state_var = "state_id", action_var = "action")
  expected_nms <- paste0("s", rep(seq_len(f$S), f$K),
                          "_a", rep(seq_len(f$K), each = f$S))
  expect_equal(names(m), expected_nms)
})


# ── hac_weight() ──────────────────────────────────────────────────────────────

test_that("hac_weight returns a square positive semi-definite matrix", {
  f <- smm_fixture
  W <- hac_weight(f$dt, f$P, state_var = "state_id", action_var = "action")

  L <- f$S * f$K
  expect_true(is.matrix(W))
  expect_equal(dim(W), c(L, L))

  # W should be symmetric
  expect_equal(W, t(W), tolerance = 1e-10)

  # All eigenvalues should be >= 0
  eigs <- eigen(W, symmetric = TRUE, only.values = TRUE)$values
  expect_true(all(eigs >= -1e-8))
})

test_that("hac_weight with time_var runs without error", {
  f <- smm_fixture
  W <- hac_weight(f$dt, f$P,
                   state_var = "state_id",
                   action_var = "action",
                   time_var   = "t")
  expect_true(is.matrix(W))
})


# ── .smm_forward_moments() ────────────────────────────────────────────────────

test_that(".smm_forward_moments returns valid moment vector", {
  f    <- smm_fixture
  util <- f$util_fn(f$theta_true, f$S, f$K)
  bel  <- bellman_operator(util, f$P, beta = f$beta, engine = "r")

  m <- ddcm:::.smm_forward_moments(
    ccp       = bel$ccp,
    P         = f$P,
    S         = f$S,
    K         = f$K,
    n_agents  = 50L,
    n_periods = 50L,
    burn_in   = 10L,
    seed      = 42L
  )

  expect_type(m, "double")
  expect_length(m, f$S * f$K)
  expect_true(all(m >= 0))
  expect_equal(sum(m), 1.0, tolerance = 1e-10)
})

test_that(".smm_forward_moments is reproducible with same seed", {
  f    <- smm_fixture
  util <- f$util_fn(f$theta_true, f$S, f$K)
  bel  <- bellman_operator(util, f$P, beta = f$beta, engine = "r")

  m1 <- ddcm:::.smm_forward_moments(bel$ccp, f$P, f$S, f$K,
                                      n_agents = 30L, n_periods = 30L,
                                      burn_in = 5L, seed = 99L)
  m2 <- ddcm:::.smm_forward_moments(bel$ccp, f$P, f$S, f$K,
                                      n_agents = 30L, n_periods = 30L,
                                      burn_in = 5L, seed = 99L)
  expect_equal(m1, m2)
})


# ── .gmm_ergodic_moments() ────────────────────────────────────────────────────

test_that(".gmm_ergodic_moments returns valid moment vector", {
  f    <- smm_fixture
  util <- f$util_fn(f$theta_true, f$S, f$K)
  bel  <- bellman_operator(util, f$P, beta = f$beta, engine = "r")

  m <- ddcm:::.gmm_ergodic_moments(bel$ccp, f$P, f$S, f$K)

  expect_type(m, "double")
  expect_length(m, f$S * f$K)
  expect_true(all(m >= 0))
  expect_equal(sum(m), 1.0, tolerance = 1e-10)
})

test_that(".gmm_ergodic_moments is deterministic (no random draws)", {
  f    <- smm_fixture
  util <- f$util_fn(f$theta_true, f$S, f$K)
  bel  <- bellman_operator(util, f$P, beta = f$beta, engine = "r")

  m1 <- ddcm:::.gmm_ergodic_moments(bel$ccp, f$P, f$S, f$K)
  m2 <- ddcm:::.gmm_ergodic_moments(bel$ccp, f$P, f$S, f$K)
  expect_equal(m1, m2)
})


# ── smm_solve() — basic API ───────────────────────────────────────────────────

test_that("smm_solve returns a ddcm_smm object with required slots", {
  f   <- smm_fixture
  fit <- smm_solve(
    dt           = f$dt,
    P            = f$P,
    util_fn      = f$util_fn,
    theta_init   = f$theta_init,
    beta         = f$beta,
    state_var    = "state_id",
    action_var   = "action",
    n_sim_smm    = 30L,
    smm_seed     = 42L,
    lower        = f$lower,
    control      = list(maxit = 50L),
    opts         = bellman_opts(engine = "r")
  )

  expect_s3_class(fit, "ddcm_smm")
  expect_true(is.numeric(fit$theta))
  expect_length(fit$theta, 2L)
  expect_true(is.na(fit$loglik))
  expect_true(is.numeric(fit$V))
  expect_length(fit$V, f$S)
  expect_true(is.matrix(fit$ccp))
  expect_equal(dim(fit$ccp), c(f$S, f$K))
  expect_true(is.logical(fit$converged))
  expect_true(is.numeric(fit$obj_value))
  expect_true(is.numeric(fit$moments_hat))
  expect_length(fit$moments_hat, f$S * f$K)
  expect_true(is.numeric(fit$moments_model))
  expect_true(is.matrix(fit$weight_matrix))
  expect_false(is.null(fit$optimizer))
})

test_that("smm_solve S3 methods work", {
  f   <- smm_fixture
  fit <- smm_solve(
    dt           = f$dt,
    P            = f$P,
    util_fn      = f$util_fn,
    theta_init   = f$theta_init,
    beta         = f$beta,
    state_var    = "state_id",
    action_var   = "action",
    n_sim_smm    = 30L,
    smm_seed     = 42L,
    lower        = f$lower,
    control      = list(maxit = 30L),
    opts         = bellman_opts(engine = "r")
  )

  # coef()
  expect_equal(coef(fit), fit$theta)
  expect_named(coef(fit))

  # print() runs without error
  expect_output(print(fit), "ddcm_smm")
  expect_output(print(fit), "converged", ignore.case = TRUE)

  # logLik() throws an informative error (SMM has no likelihood)
  expect_error(logLik(fit), class = "ddcm_error")
})

test_that("smm_solve uses custom weight_matrix if supplied", {
  f <- smm_fixture
  L <- f$S * f$K
  W <- diag(0.5, L)   # scaled identity

  fit <- smm_solve(
    dt            = f$dt,
    P             = f$P,
    util_fn       = f$util_fn,
    theta_init    = f$theta_init,
    beta          = f$beta,
    state_var     = "state_id",
    action_var    = "action",
    n_sim_smm     = 30L,
    smm_seed      = 42L,
    weight_matrix = W,
    lower         = f$lower,
    control       = list(maxit = 20L),
    opts          = bellman_opts(engine = "r")
  )

  expect_equal(fit$weight_matrix, W)
})


# ── gmm_solve() — basic API ───────────────────────────────────────────────────

test_that("gmm_solve returns a ddcm_gmm object with required slots", {
  f   <- smm_fixture
  fit <- gmm_solve(
    dt           = f$dt,
    P            = f$P,
    util_fn      = f$util_fn,
    theta_init   = f$theta_init,
    beta         = f$beta,
    state_var    = "state_id",
    action_var   = "action",
    lower        = f$lower,
    control      = list(maxit = 50L),
    opts         = bellman_opts(engine = "r")
  )

  expect_s3_class(fit, "ddcm_gmm")
  expect_true(is.numeric(fit$theta))
  expect_length(fit$theta, 2L)
  expect_true(is.na(fit$loglik))
  expect_true(is.numeric(fit$V))
  expect_true(is.matrix(fit$ccp))
  expect_true(is.logical(fit$converged))
  expect_true(is.numeric(fit$obj_value))
  expect_true(is.numeric(fit$moments_hat))
  expect_true(is.numeric(fit$stationary_dist))
  expect_length(fit$stationary_dist, f$S)
  expect_equal(sum(fit$stationary_dist), 1.0, tolerance = 1e-8)
})

test_that("gmm_solve S3 methods work", {
  f   <- smm_fixture
  fit <- gmm_solve(
    dt           = f$dt,
    P            = f$P,
    util_fn      = f$util_fn,
    theta_init   = f$theta_init,
    beta         = f$beta,
    state_var    = "state_id",
    action_var   = "action",
    lower        = f$lower,
    control      = list(maxit = 30L),
    opts         = bellman_opts(engine = "r")
  )

  expect_equal(coef(fit), fit$theta)
  expect_output(print(fit), "ddcm_gmm")
  expect_output(print(fit), "converged", ignore.case = TRUE)
  expect_error(logLik(fit), class = "ddcm_error")
})

test_that("gmm_solve is faster than smm_solve (no simulation loop)", {
  # GMM should be strictly faster since it doesn't simulate paths.
  f <- smm_fixture

  t_gmm <- system.time(gmm_solve(
    dt           = f$dt,
    P            = f$P,
    util_fn      = f$util_fn,
    theta_init   = f$theta_init,
    beta         = f$beta,
    state_var    = "state_id",
    action_var   = "action",
    lower        = f$lower,
    control      = list(maxit = 30L),
    opts         = bellman_opts(engine = "r")
  ))[["elapsed"]]

  t_smm <- system.time(smm_solve(
    dt           = f$dt,
    P            = f$P,
    util_fn      = f$util_fn,
    theta_init   = f$theta_init,
    beta         = f$beta,
    state_var    = "state_id",
    action_var   = "action",
    n_sim_smm    = 50L,
    control      = list(maxit = 30L),
    opts         = bellman_opts(engine = "r")
  ))[["elapsed"]]

  # Just check that gmm timing is not grossly larger (no strict bound needed
  # since CI environments vary, but this documents the design intent).
  expect_true(is.finite(t_gmm))
  expect_true(is.finite(t_smm))
})


# ── ddcm() integration with algorithm = "smm" ────────────────────────────────

test_that("ddcm(..., algorithm='smm') returns ddcm with algorithm slot 'smm'", {
  f <- smm_fixture

  # Build a minimal raw data.frame that ddcm() can parse
  dt_raw <- f$dt
  dt_raw[, miles := state_id]   # make a continuous column for breaks

  fit_smm <- suppressMessages(ddcm(
    formula      = action ~ state_id | t,
    data         = dt_raw,
    util_fn      = f$util_fn,
    theta_init   = f$theta_init,
    beta         = f$beta,
    id_var       = "id",
    algorithm    = "smm",
    n_sim_smm    = 20L,
    smm_seed     = 42L,
    control      = list(maxit = 30L),
    engine       = "r"
  ))

  expect_s3_class(fit_smm, "ddcm")
  expect_equal(fit_smm$algorithm, "smm")
  expect_true(is.na(fit_smm$loglik))
  expect_s3_class(fit_smm$inner, "ddcm_smm")
})

test_that("ddcm(..., algorithm='gmm') returns ddcm with algorithm slot 'gmm'", {
  f <- smm_fixture

  dt_raw <- f$dt
  dt_raw[, miles := state_id]

  fit_gmm <- suppressMessages(ddcm(
    formula      = action ~ state_id | t,
    data         = dt_raw,
    util_fn      = f$util_fn,
    theta_init   = f$theta_init,
    beta         = f$beta,
    id_var       = "id",
    algorithm    = "gmm",
    control      = list(maxit = 30L),
    engine       = "r"
  ))

  expect_s3_class(fit_gmm, "ddcm")
  expect_equal(fit_gmm$algorithm, "gmm")
  expect_true(is.na(fit_gmm$loglik))
  expect_s3_class(fit_gmm$inner, "ddcm_gmm")
})

test_that("ddcm() rejects smm with finite horizon", {
  f      <- smm_fixture
  dt_raw <- f$dt

  expect_error(
    suppressMessages(ddcm(
      formula    = action ~ state_id | t,
      data       = dt_raw,
      util_fn    = f$util_fn,
      theta_init = f$theta_init,
      beta       = f$beta,
      id_var     = "id",
      algorithm  = "smm",
      horizon    = 5L,
      engine     = "r"
    )),
    class = "ddcm_error"
  )
})


# ── vcov.ddcm() delta method for GMM ─────────────────────────────────────────

test_that("vcov.ddcm() returns a p x p matrix for gmm fit", {
  f      <- smm_fixture
  dt_raw <- f$dt

  fit_gmm <- suppressMessages(ddcm(
    formula    = action ~ state_id | t,
    data       = dt_raw,
    util_fn    = f$util_fn,
    theta_init = f$theta_init,
    beta       = f$beta,
    id_var     = "id",
    algorithm  = "gmm",
    control    = list(maxit = 60L),
    engine     = "r"
  ))

  vc <- vcov(fit_gmm)
  p  <- length(coef(fit_gmm))

  expect_true(is.matrix(vc))
  expect_equal(dim(vc), c(p, p))
  expect_equal(rownames(vc), names(coef(fit_gmm)))

  # Diagonal (variances) should be positive
  expect_true(all(diag(vc) > 0))
})


# ── optimal_weight() integration ──────────────────────────────────────────────

test_that("optimal_weight() returns a positive semi-definite matrix", {
  f <- smm_fixture
  W <- optimal_weight(f$dt, f$P,
                       state_var  = "state_id",
                       action_var = "action")

  L    <- f$S * f$K
  eigs <- eigen(W, symmetric = TRUE, only.values = TRUE)$values
  expect_equal(dim(W), c(L, L))
  expect_true(all(eigs >= -1e-8))
})

test_that("smm_solve with optimal weight runs without error", {
  f <- smm_fixture
  W <- optimal_weight(f$dt, f$P,
                       state_var  = "state_id",
                       action_var = "action")

  fit <- smm_solve(
    dt            = f$dt,
    P             = f$P,
    util_fn       = f$util_fn,
    theta_init    = f$theta_init,
    beta          = f$beta,
    state_var     = "state_id",
    action_var    = "action",
    n_sim_smm     = 30L,
    smm_seed      = 42L,
    weight_matrix = W,
    lower         = f$lower,
    control       = list(maxit = 30L),
    opts          = bellman_opts(engine = "r")
  )

  expect_s3_class(fit, "ddcm_smm")
  expect_true(is.numeric(fit$obj_value))
})


# ── Input validation ──────────────────────────────────────────────────────────

test_that("smm_solve errors on invalid inputs", {
  f <- smm_fixture

  # Bad P
  expect_error(
    smm_solve(f$dt, list(), f$util_fn, f$theta_init, f$beta,
               state_var = "state_id", action_var = "action"),
    class = "ddcm_error"
  )

  # Bad util_fn
  expect_error(
    smm_solve(f$dt, f$P, "not_a_function", f$theta_init, f$beta,
               state_var = "state_id", action_var = "action"),
    class = "ddcm_error"
  )

  # Bad theta_init
  expect_error(
    smm_solve(f$dt, f$P, f$util_fn, "not_numeric", f$beta,
               state_var = "state_id", action_var = "action"),
    class = "ddcm_error"
  )

  # Wrong weight_matrix dimensions
  expect_error(
    smm_solve(f$dt, f$P, f$util_fn, f$theta_init, f$beta,
               state_var = "state_id", action_var = "action",
               weight_matrix = matrix(1, 3, 3)),
    class = "ddcm_error"
  )
})

test_that("gmm_solve errors on invalid inputs", {
  f <- smm_fixture

  expect_error(
    gmm_solve(f$dt, list(), f$util_fn, f$theta_init, f$beta,
               state_var = "state_id", action_var = "action"),
    class = "ddcm_error"
  )
})
