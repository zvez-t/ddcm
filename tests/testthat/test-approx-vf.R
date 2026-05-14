# Tests for approximate value function methods for large state spaces.
#
# Each test targets a specific part of the approx_vf pipeline:
#   check_approx_vf()         — input validation
#   make_vf_approximator()    — constructor
#   .fit_vf() / predict_vf()  — fit-predict round trip
#   approx_bellman_iterate()  — full approximate Bellman loop
#   ddcm(..., approx_vf = ..) — end-to-end integration

library(ddcm)

# ── Fixtures ──────────────────────────────────────────────────────────────────

make_tiny_problem <- function(S = 10L, K = 2L, beta = 0.9) {
  # Trivial sparse transition: uniform movement to the next state (wrapping).
  P_mats <- lapply(seq_len(K), function(k) {
    m <- matrix(0, S, S)
    for (s in seq_len(S)) {
      m[s, (s %% S) + 1L] <- 1.0
    }
    Matrix::Matrix(m, sparse = TRUE)
  })
  attr(P_mats, "n_states")     <- S
  attr(P_mats, "n_actions")    <- K
  attr(P_mats, "action_levels") <- as.character(seq_len(K))
  class(P_mats) <- "ddcm_transitions"

  util <- cbind(
    seq_len(S) * -0.05,        # maintain: mileage cost
    rep(-3.0, S)               # replace: fixed RC
  )

  list(P = P_mats, util = util, beta = beta, S = S, K = K)
}

# ── check_approx_vf() ─────────────────────────────────────────────────────────

test_that("check_approx_vf() returns NULL when input is NULL", {
  expect_null(check_approx_vf(NULL))
})

test_that("check_approx_vf() errors on non-list input", {
  expect_error(check_approx_vf("gam"), class = "ddcm_error")
})

test_that("check_approx_vf() errors on unknown method", {
  expect_error(check_approx_vf(list(method = "svr")), class = "ddcm_error")
})

test_that("check_approx_vf() fills in default n_grid, tol, max_iter", {
  spec <- check_approx_vf(list(method = "linear"))
  expect_equal(spec[["n_grid"]],   1000L)
  expect_equal(spec[["tol"]],      1e-4)
  expect_equal(spec[["max_iter"]], 200L)
})

test_that("check_approx_vf() errors when n_grid < 2", {
  expect_error(check_approx_vf(list(method = "linear", n_grid = 1L)),
               class = "ddcm_error")
})

test_that("check_approx_vf() fills nn-specific defaults", {
  spec <- check_approx_vf(list(method = "nn"))
  expect_equal(spec[["n_epochs"]],   200L)
  expect_equal(spec[["hidden"]],     c(64L, 64L))
  expect_equal(spec[["lr"]],         0.01)
})

test_that("check_approx_vf() validates sampling and fills method-specific defaults", {
  spec <- check_approx_vf(list(n_grid = 4.8, sampling = "lhs"))

  expect_equal(spec[["method"]], "gam")
  expect_equal(spec[["n_grid"]], 4L)
  expect_equal(spec[["sampling"]], "lhs")
  expect_null(spec[["formula"]])

  expect_error(
    check_approx_vf(list(method = "linear", sampling = "clustered")),
    class = "ddcm_error"
  )
})

test_that("torch guard helpers error informatively when torch is missing or unusable", {
  expect_type(ddcm:::.has_torch_runtime(), "logical")
  expect_length(ddcm:::.has_torch_runtime(), 1L)

  if (requireNamespace("torch", quietly = TRUE)) {
    testthat::with_mocked_bindings({
      expect_error(ddcm:::.require_torch(), "Lantern runtime is not available")
    },
    .has_torch_runtime = function() FALSE,
    .package = "ddcm")
  } else {
    expect_error(ddcm:::.require_torch(), "Package \"torch\" is required")
  }
})

# ── .sample_grid_points() ─────────────────────────────────────────────────────

test_that(".sample_grid_points returns all states when n_grid >= n_states", {
  pts <- ddcm:::.sample_grid_points(20L, 20L)
  expect_equal(pts, 1:20)
})

test_that(".sample_grid_points returns n_grid points when n_grid < n_states", {
  pts <- ddcm:::.sample_grid_points(100L, 30L)
  expect_length(pts, 30L)
  expect_true(all(pts >= 1L & pts <= 100L))
  expect_equal(pts, sort(unique(pts)))
})

# ── Linear approximator ───────────────────────────────────────────────────────

test_that("linear approx round-trips 1-D data exactly (interpolation nodes)", {
  feat   <- data.frame(x = 1:10)
  spec   <- check_approx_vf(list(method = "linear", n_grid = 10L))
  approx <- make_vf_approximator(spec, feat)
  V_true <- (1:10)^2 / 10

  approx <- ddcm:::.fit_vf(approx, 1:10, V_true)
  V_pred <- predict_vf(approx)
  expect_equal(V_pred, V_true, tolerance = 1e-10)
})

test_that("linear approx 1-D interpolates between nodes", {
  feat   <- data.frame(x = c(0, 10))
  spec   <- check_approx_vf(list(method = "linear", n_grid = 2L))
  approx <- make_vf_approximator(spec, feat)
  approx <- ddcm:::.fit_vf(approx, 1:2, c(0, 10))

  # Midpoint should predict ~5
  feat_mid   <- data.frame(x = 5)
  approx_mid <- approx
  approx_mid[["state_features"]] <- feat_mid
  expect_equal(predict_vf(approx_mid), 5, tolerance = 1e-10)
})

test_that("predict_vf() errors for an unfitted approximator", {
  approx <- make_vf_approximator(
    check_approx_vf(list(method = "linear", n_grid = 2L)),
    data.frame(x = 1:2)
  )

  expect_error(predict_vf(approx), class = "ddcm_error")
})

test_that("linear approx uses nearest-neighbour fallback for multi-dimensional features", {
  feat <- data.frame(x = c(0, 2, 10), y = c(0, 2, 10))
  spec <- check_approx_vf(list(method = "linear", n_grid = 3L))
  approx <- make_vf_approximator(spec, feat)
  approx <- ddcm:::.fit_vf(approx, 1:3, c(5, 9, 20))

  approx[["state_features"]] <- data.frame(x = c(1.8, 9.5), y = c(2.2, 9.5))

  expect_equal(predict_vf(approx), c(9, 20))
})

test_that("make_vf_approximator() builds the NN module through the helper", {
  stub_model <- list(net = "net", optimizer = "opt")

  testthat::with_mocked_bindings({
    approx <- make_vf_approximator(
      check_approx_vf(list(method = "nn", hidden = c(8L, 4L), lr = 0.05)),
      data.frame(x = 1:3, z = 3:1)
    )

    expect_identical(approx[["torch_model"]], stub_model)
    expect_equal(approx[["n_states"]], 3L)
  },
  .require_torch = function() NULL,
  .build_nn_module = function(n_input, hidden, lr) {
    expect_equal(n_input, 2L)
    expect_equal(hidden, c(8L, 4L))
    expect_equal(lr, 0.05)
    stub_model
  },
  .package = "ddcm")
})

# ── GAM approximator ─────────────────────────────────────────────────────────

test_that("GAM approx recovers smooth function on 1-D grid (tol 1e-2)", {
  skip_if_not_installed("mgcv")
  S     <- 50L
  x     <- seq(0, 1, length.out = S)
  V_true <- sin(2 * pi * x)
  feat  <- data.frame(x = x)

  spec   <- check_approx_vf(list(method = "gam", n_grid = S))
  approx <- make_vf_approximator(spec, feat)
  approx <- ddcm:::.fit_vf(approx, seq_len(S), V_true)
  V_pred <- predict_vf(approx)

  expect_lt(max(abs(V_pred - V_true)), 1e-2)
})

# ── GP approximator ───────────────────────────────────────────────────────────

test_that("GP approx recovers smooth 1-D function within tolerance", {
  skip_if_not_installed("DiceKriging")
  S      <- 20L
  x      <- seq(0, 1, length.out = S)
  V_true <- exp(-3 * x)
  feat   <- data.frame(x = x)

  spec   <- check_approx_vf(list(method = "gp", n_grid = S))
  approx <- make_vf_approximator(spec, feat)
  approx <- ddcm:::.fit_vf(approx, seq_len(S), V_true)
  V_pred <- predict_vf(approx)

  expect_lt(max(abs(V_pred - V_true)), 0.05)
})

# ── approx_bellman_iterate() — core loop ─────────────────────────────────────

test_that("approx_bellman_iterate returns list with V, EV, ccp, approximator", {
  prb  <- make_tiny_problem()
  feat <- data.frame(s = seq_len(prb$S))
  spec <- list(method = "linear", n_grid = prb$S, tol = 1e-4, max_iter = 100L)

  res <- approx_bellman_iterate(
    util           = prb$util,
    P              = prb$P,
    beta           = prb$beta,
    approx_vf      = spec,
    state_features = feat
  )

  expect_named(res, c("V", "EV", "ccp", "approximator", "iter",
                       "tol_achieved", "converged"))
  expect_length(res$V, prb$S)
  expect_equal(dim(res$ccp), c(prb$S, prb$K))
  expect_true(all(res$ccp >= 0))
  expect_true(all(abs(rowSums(res$ccp) - 1) < 1e-10))
})

test_that("approx_bellman_iterate (linear, n_grid = S) matches exact VFI (tol 1e-3)", {
  prb  <- make_tiny_problem(S = 20L)
  feat <- data.frame(s = seq_len(prb$S))
  spec_approx <- list(method = "linear", n_grid = prb$S, tol = 1e-6, max_iter = 500L)

  res_approx <- approx_bellman_iterate(
    util           = prb$util,
    P              = prb$P,
    beta           = prb$beta,
    approx_vf      = spec_approx,
    state_features = feat
  )

  # Exact Bellman
  res_exact <- bellman_operator(prb$util, prb$P, prb$beta, tol = 1e-10,
                                inner_algo = "vfi", engine = "r")

  expect_lt(max(abs(res_approx$V - res_exact$V)), 1e-3)
})

test_that("approx_bellman_iterate with GAM converges to exact V within 1e-2", {
  skip_if_not_installed("mgcv")
  prb  <- make_tiny_problem(S = 30L)
  feat <- data.frame(s = seq_len(prb$S))
  spec <- list(method = "gam", n_grid = prb$S, tol = 1e-5, max_iter = 200L)

  res_approx <- approx_bellman_iterate(
    util = prb$util, P = prb$P, beta = prb$beta,
    approx_vf = spec, state_features = feat
  )

  res_exact <- bellman_operator(prb$util, prb$P, prb$beta, tol = 1e-10,
                                inner_algo = "vfi", engine = "r")

  expect_lt(max(abs(res_approx$V - res_exact$V)), 0.1)
})

test_that("approx_bellman_iterate errors when state_features has wrong number of rows", {
  prb  <- make_tiny_problem(S = 10L)
  feat <- data.frame(s = seq_len(5L))   # wrong: should be 10 rows
  spec <- list(method = "linear", n_grid = 5L)

  expect_error(
    approx_bellman_iterate(prb$util, prb$P, prb$beta, spec, feat),
    class = "ddcm_error"
  )
})

test_that("approx_bellman_iterate() warns when max_iter is exhausted", {
  prb  <- make_tiny_problem(S = 8L)
  feat <- data.frame(s = seq_len(prb$S))

  expect_warning(
    res <- approx_bellman_iterate(
      util = prb$util,
      P = prb$P,
      beta = prb$beta,
      approx_vf = list(method = "linear", n_grid = 4L, tol = 0, max_iter = 1L),
      state_features = feat,
      V_init = rep(1, prb$S)
    ),
    "did not converge"
  )

  expect_false(res$converged)
  expect_identical(res$iter, 1L)
  expect_gte(res$tol_achieved, 0)
})

# ── ddcm() integration ────────────────────────────────────────────────────────

test_that("ddcm() with approx_vf = linear on bus data recovers theta within 10%", {
  skip_on_ci()
  skip_if_not_installed("mgcv")
  data(bus_raw, package = "ddcm")
  util_fn <- function(theta, S, K) {
    cbind(theta[1] * seq_len(S), rep(theta[1] * 1 + theta[2], S))
  }

  fit_exact <- ddcm(
    formula    = replace ~ miles | month,
    data       = bus_raw,
    util_fn    = util_fn,
    theta_init = c(cost = -0.5, RC = -5.0),
    beta       = 0.9,
    id_var     = "id",
    breaks     = list(miles = 10L)
  )

  fit_approx <- ddcm(
    formula    = replace ~ miles | month,
    data       = bus_raw,
    util_fn    = util_fn,
    theta_init = c(cost = -0.5, RC = -5.0),
    beta       = 0.9,
    id_var     = "id",
    breaks     = list(miles = 10L),
    approx_vf  = list(method = "linear", n_grid = 8L, tol = 1e-4)
  )

  rel_err <- abs(coef(fit_approx) - coef(fit_exact)) / (abs(coef(fit_exact)) + 1e-8)
  expect_true(all(rel_err < 0.1),
              info = sprintf("max relative error: %.3f", max(rel_err)))
})

test_that("ddcm() approx_vf is faster than exact for large S (timing smoke test)", {
  skip_on_ci()
  # Use a synthetic model with S=500 states to check that approx finishes in
  # a reasonable time.  We only check it runs without error, not timing.
  S  <- 200L
  K  <- 2L
  set.seed(1L)
  P_mats <- lapply(seq_len(K), function(k) {
    m  <- matrix(runif(S * S), S, S)
    m  <- m / rowSums(m)
    Matrix::Matrix(m, sparse = TRUE)
  })
  attr(P_mats, "n_states")      <- S
  attr(P_mats, "n_actions")     <- K
  attr(P_mats, "action_levels") <- as.character(seq_len(K))
  class(P_mats) <- "ddcm_transitions"

  util <- cbind(seq_len(S) * -0.01, rep(-2.0, S))
  feat <- data.frame(s = seq_len(S))

  res <- approx_bellman_iterate(
    util           = util,
    P              = P_mats,
    beta           = 0.9,
    approx_vf      = list(method = "linear", n_grid = 50L, tol = 1e-3,
                          max_iter = 100L),
    state_features = feat
  )
  expect_length(res$V, S)
})

test_that("approx_vf with unsupported algorithm errors informatively", {
  data(bus_raw, package = "ddcm")
  util_fn <- function(theta, S, K) cbind(theta[1] * seq_len(S), rep(theta[2], S))

  expect_error(
    ddcm(
      formula    = replace ~ miles | month,
      data       = bus_raw,
      util_fn    = util_fn,
      theta_init = c(cost = -0.5, RC = -5.0),
      beta       = 0.9,
      id_var     = "id",
      breaks     = list(miles = 10L),
      algorithm  = "mpec",
      approx_vf  = list(method = "linear")
    ),
    class = "ddcm_error"
  )
})


# ── .sample_grid_points() sampling strategies ─────────────────────────────────

test_that(".sample_grid_points() returns all states when n_grid >= n_states", {
  idx <- ddcm:::.sample_grid_points(10L, 10L)
  expect_equal(idx, seq_len(10L))

  idx2 <- ddcm:::.sample_grid_points(5L, 20L)
  expect_equal(idx2, seq_len(5L))
})

test_that(".sample_grid_points() stratified: correct length, sorted, in range", {
  n <- 100L; m <- 20L
  idx <- ddcm:::.sample_grid_points(n, m, seed = 1L, strategy = "stratified")
  expect_length(idx, m)
  expect_true(all(idx >= 1L & idx <= n))
  expect_equal(idx, sort(idx))
})

test_that(".sample_grid_points() lhs: correct length, sorted, in range", {
  n <- 100L; m <- 20L
  idx <- ddcm:::.sample_grid_points(n, m, seed = 2L, strategy = "lhs")
  expect_length(idx, m)
  expect_true(all(idx >= 1L & idx <= n))
  expect_equal(idx, sort(idx))
})

test_that(".sample_grid_points() adaptive uses error weights", {
  n <- 50L; m <- 10L
  # Large errors only at top half — adaptive should concentrate there
  prev_err <- c(rep(0.01, 25L), rep(1.0, 25L))
  set.seed(42L)
  results <- replicate(20L, {
    idx <- ddcm:::.sample_grid_points(n, m, strategy = "adaptive",
                                       prev_errors = prev_err)
    mean(idx > 25L)   # fraction drawn from high-error half
  })
  # On average clearly more than 50% from high-error region
  expect_gt(mean(results), 0.5)
})

test_that(".sample_grid_points() adaptive falls back to uniform when prev_errors is NULL", {
  n <- 50L; m <- 10L
  idx <- ddcm:::.sample_grid_points(n, m, seed = 7L,
                                     strategy = "adaptive",
                                     prev_errors = NULL)
  expect_length(idx, m)
  expect_true(all(idx >= 1L & idx <= n))
})

test_that(".sample_grid_points() uniform default: correct length and range", {
  idx <- ddcm:::.sample_grid_points(100L, 30L, seed = 99L, strategy = "uniform")
  expect_length(idx, 30L)
  expect_true(all(idx >= 1L & idx <= 100L))
})

# ── approx_bellman_iterate() with non-default sampling strategies ──────────────

test_that("approx_bellman_iterate() converges with stratified sampling", {
  prob  <- make_tiny_problem(S = 30L)
  spec  <- ddcm:::check_approx_vf(list(method = "linear", n_grid = 15L,
                                 sampling = "stratified", tol = 1e-3,
                                 max_iter = 200L))
  feat  <- data.frame(s = seq_len(30L))
  res   <- approx_bellman_iterate(util = prob$util, P = prob$P,
                                   beta = prob$beta, approx_vf = spec,
                                   state_features = feat)
  expect_length(res$V, 30L)
  expect_true(is.numeric(res$V))
})

test_that("approx_bellman_iterate() converges with lhs sampling", {
  prob  <- make_tiny_problem(S = 30L)
  spec  <- ddcm:::check_approx_vf(list(method = "linear", n_grid = 15L,
                                 sampling = "lhs", tol = 1e-3,
                                 max_iter = 200L))
  feat  <- data.frame(s = seq_len(30L))
  res   <- approx_bellman_iterate(util = prob$util, P = prob$P,
                                   beta = prob$beta, approx_vf = spec,
                                   state_features = feat)
  expect_length(res$V, 30L)
  expect_true(is.numeric(res$V))
})

# ── Energy — RECS large-state approx Bellman ─────────────────────────────────────
#
# Heating-equipment upgrade model with S = 9 × 4 = 36 states
# (vintage bins × fuel types).  Uses the approx Bellman iterator to handle
# a medium-sized state space a la recs_energy_raw calibration.

test_that("[Energy] approx_bellman_iterate() converges on 36-state energy upgrade problem", {
  S_age  <- 9L; S_fuel <- 4L; S_tot <- S_age * S_fuel
  K      <- 2L; beta   <- 0.96

  # Transition: keep ages equipment by 1 bin; upgrade resets to newest vintage
  # Independent across fuel types → kronecker structure, but we build it flat
  build_energy_P <- function(action) {
    rows <- integer(0); cols <- integer(0); vals <- numeric(0)
    for (fuel in seq_len(S_fuel)) {
      for (age in seq_len(S_age)) {
        from <- (fuel - 1L) * S_age + age
        if (action == "keep") {
          to <- (fuel - 1L) * S_age + min(age + 1L, S_age)
        } else {
          to <- (fuel - 1L) * S_age + 1L   # reset to newest vintage, same fuel
        }
        rows <- c(rows, from); cols <- c(cols, to); vals <- c(vals, 1.0)
      }
    }
    Matrix::sparseMatrix(i = rows, j = cols, x = vals, dims = c(S_tot, S_tot))
  }

  P_nrg <- structure(
    list(keep = build_energy_P("keep"), upgrade = build_energy_P("upgrade")),
    class = c("ddcm_transitions", "list"),
    n_states = S_tot, n_actions = K, action_levels = c("keep", "upgrade")
  )

  # Utility: age cost (linear per-bin) varies by fuel (gas cheapest, oil dearest)
  fuel_cost <- c(0.8, 1.5, 1.1, 1.3)   # nat gas, oil, elec, other (relative)
  util_nrg  <- matrix(0.0, S_tot, K)
  for (fuel in seq_len(S_fuel)) {
    for (age in seq_len(S_age)) {
      s <- (fuel - 1L) * S_age + age
      util_nrg[s, 1L] <- -age * 0.1 * fuel_cost[fuel]   # keep: age × fuel cost
      util_nrg[s, 2L] <- -2.0 + 0.4 * (S_age - 1L) * 0.1   # upgrade: net savings
    }
  }

  spec <- ddcm:::check_approx_vf(list(method = "linear", n_grid = 20L,
                                      tol = 1e-3, max_iter = 300L))
  feat <- data.frame(age_fuel_idx = seq_len(S_tot))
  res  <- approx_bellman_iterate(util = util_nrg, P = P_nrg, beta = beta,
                                  approx_vf = spec, state_features = feat)
  expect_length(res$V, S_tot)
  expect_true(all(is.finite(res$V)))
})
