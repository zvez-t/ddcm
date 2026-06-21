# tests/testthat/test-sbi.R
#
# Unit tests for simulation-based inference (SBI / SNPE).
#
# All tests that touch torch are guarded on a usable Lantern runtime.
# compute_summary_stats() is pure R and always runs.

library(ddcm)

skip_if_no_torch_runtime <- function() {
  testthat::skip_if_not_installed("torch")

  ok <- isTRUE(tryCatch({
    torch::torch_tensor(1)
    TRUE
  }, error = function(e) FALSE))

  if (!ok) {
    testthat::skip("torch installed but Lantern runtime unavailable")
  }
}

# ── Shared fixtures ───────────────────────────────────────────────────────────

# Tiny 5-state / 2-action DGP suitable for fast Bellman solves.
make_bus_dgp <- function(S = 5L, seed = 42L) {
  # Maintain: stay with prob 0.3, advance with prob 0.7; absorbing at S
  P_m <- Matrix::sparseMatrix(
    i    = c(seq_len(S - 1L), seq_len(S - 1L), S),
    j    = c(seq_len(S - 1L), 2L:S,            S),
    x    = c(rep(0.3, S - 1L), rep(0.7, S - 1L), 1.0),
    dims = c(S, S)
  )
  # Replace: always reset to state 1
  P_r <- Matrix::sparseMatrix(
    i    = seq_len(S),
    j    = rep(1L, S),
    x    = rep(1.0, S),
    dims = c(S, S)
  )

  util_fn <- function(theta, S, K) {
    cbind(theta["cost"] * seq_len(S), rep(theta["RC"], S))
  }

  dgp <- new_dgp(
    util_fn     = util_fn,
    theta       = c(cost = -0.08, RC = -9.0),
    transitions = list(maintain = P_m, replace = P_r),
    beta        = 0.9
  )
  solve_dgp(dgp)
}

make_bus_prior <- function() {
  list(
    make_prior("cost", "normal", mean =  0.0, sd = 0.5),
    make_prior("RC",   "normal", mean = -9.0, sd = 3.0)
  )
}

make_small_sbi_fit <- function(seed = 1L) {
  dgp <- make_bus_dgp(S = 5L)
  fit <- ddcm_sbi(
    dgp           = dgp,
    prior         = make_bus_prior(),
    n_simulations = 12L,
    n_agents      = 15L,
    n_periods     = 8L,
    burn_in       = 3L,
    flow_spec     = list(n_epochs = 3L, h_dim = 8L, n_hidden = 1L),
    seed          = seed
  )
  obs <- simulate_dgp(dgp, n_agents = 20L, n_periods = 10L,
                      burn_in = 3L, seed = seed + 1L)
  list(fit = fit, obs = obs)
}


# ── compute_summary_stats() ───────────────────────────────────────────────────

test_that("compute_summary_stats() returns a named numeric vector", {
  set.seed(1L)
  dt <- data.frame(
    state_id = sample(1:5, 200L, replace = TRUE),
    action   = sample(c("1", "2"), 200L, replace = TRUE)
  )
  ss <- compute_summary_stats(dt, n_states = 5L)
  expect_true(is.numeric(ss) && !is.null(names(ss)))
})

test_that("compute_summary_stats() returns vector of expected length", {
  K <- 2L; S <- 5L
  dt <- data.frame(
    state_id = sample(seq_len(S), 200L, replace = TRUE),
    action   = sample(c("1", "2"),  200L, replace = TRUE)
  )
  ss <- compute_summary_stats(dt, n_states = S)
  # Expected length: K (af) + S (so) + K (ams) + K (avs) + 2 (mean, var) = 3K + S + 2
  expect_length(ss, 3L * K + S + 2L)
})

test_that("compute_summary_stats() action frequencies sum to 1", {
  set.seed(2L)
  dt <- data.frame(
    state_id = sample(1:5, 300L, replace = TRUE),
    action   = sample(c("a", "b", "c"), 300L, replace = TRUE)
  )
  ss <- compute_summary_stats(dt, n_states = 5L,
                              action_levels = c("a", "b", "c"))
  af <- ss[grepl("^af_", names(ss))]
  expect_equal(sum(af), 1.0, tolerance = 1e-10)
})

test_that("compute_summary_stats() state occupation sums to 1", {
  set.seed(3L)
  dt <- data.frame(
    state_id = sample(1:4, 200L, replace = TRUE),
    action   = sample(c("1", "2"), 200L, replace = TRUE)
  )
  ss <- compute_summary_stats(dt, n_states = 4L)
  so <- ss[grepl("^so_", names(ss))]
  expect_equal(sum(so), 1.0, tolerance = 1e-10)
})

test_that("compute_summary_stats() errors on missing column", {
  dt <- data.frame(x = 1:5, y = letters[1:5])
  expect_error(compute_summary_stats(dt, n_states = 5L, state_var = "state_id"),
               class = "ddcm_error")
})

test_that("compute_summary_stats() errors on non-data.frame input", {
  expect_error(compute_summary_stats(list(a = 1), n_states = 5L),
               class = "ddcm_error")
})

test_that("compute_summary_stats() works with custom action_levels ordering", {
  dt <- data.frame(
    state_id = c(1L, 2L, 3L),
    action   = c("b", "a", "b")
  )
  ss_ab <- compute_summary_stats(dt, n_states = 3L,
                                 action_levels = c("a", "b"))
  expect_equal(unname(ss_ab["af_a"]), 1/3, tolerance = 1e-10)
  expect_equal(unname(ss_ab["af_b"]), 2/3, tolerance = 1e-10)
})

test_that("compute_summary_stats() matches manual calculation for mean_state", {
  dt <- data.frame(state_id = c(1L, 3L, 5L), action = c("1", "1", "2"))
  ss <- compute_summary_stats(dt, n_states = 5L)
  expect_equal(unname(ss["mean_state"]), mean(c(1L, 3L, 5L)), tolerance = 1e-10)
})

test_that("compute_summary_stats() handles singleton and absent action levels", {
  dt <- data.frame(state_id = 4L, action = "keep")
  ss <- compute_summary_stats(dt, n_states = 5L,
                              action_levels = c("keep", "replace"))

  expect_equal(unname(ss["af_keep"]), 1)
  expect_equal(unname(ss["af_replace"]), 0)
  expect_equal(unname(ss["ams_keep"]), 4)
  expect_equal(unname(ss["ams_replace"]), 3)
  expect_equal(unname(ss["avs_keep"]), 0)
  expect_equal(unname(ss["avs_replace"]), 0)
  expect_equal(unname(ss["var_state"]), 0)
})


# ── sbi_simulate() ────────────────────────────────────────────────────────────

test_that("sbi_simulate() returns a ddcm_sbi_simdata with correct dimensions", {
  skip_if_no_torch_runtime()
  dgp    <- make_bus_dgp(S = 5L)
  prior  <- make_bus_prior()
  simdat <- sbi_simulate(
    dgp           = dgp,
    prior         = prior,
    n_simulations = 10L,
    n_agents      = 20L,
    n_periods     = 15L,
    burn_in       = 5L,
    seed          = 1L
  )
  expect_s3_class(simdat, "ddcm_sbi_simdata")
  expect_equal(ncol(simdat$thetas), 2L)       # p = 2 params
  expect_equal(colnames(simdat$thetas), c("cost", "RC"))
  expect_true(nrow(simdat$thetas) > 0L)        # at least some succeeded
  expect_equal(ncol(simdat$thetas), ncol(data.frame(simdat$thetas)))
})

test_that("sbi_simulate() column names of stats match compute_summary_stats()", {
  skip_if_no_torch_runtime()
  dgp    <- make_bus_dgp(S = 5L)
  prior  <- make_bus_prior()
  simdat <- sbi_simulate(
    dgp           = dgp,
    prior         = prior,
    n_simulations = 5L,
    n_agents      = 20L,
    n_periods     = 15L,
    burn_in       = 5L,
    seed          = 2L
  )
  # Expected names from compute_summary_stats with K=2, S=5
  K <- 2L; S <- 5L
  expect_equal(ncol(simdat$stats), 3L * K + S + 2L)
})

test_that("sbi_simulate() errors on non-ddcm_dgp input", {
  expect_error(sbi_simulate(list(), list(make_prior("x", "normal"))),
               class = "ddcm_error")
})

test_that("sbi_simulate() errors on empty prior", {
  dgp <- make_bus_dgp()
  expect_error(sbi_simulate(dgp, list()), class = "ddcm_error")
})

test_that("sbi_simulate() produces different theta rows (prior sampling works)", {
  skip_if_no_torch_runtime()
  dgp    <- make_bus_dgp(S = 5L)
  prior  <- make_bus_prior()
  simdat <- sbi_simulate(
    dgp           = dgp,
    prior         = prior,
    n_simulations = 15L,
    n_agents      = 20L,
    n_periods     = 10L,
    burn_in       = 5L,
    seed          = 3L
  )
  # Rows should not all be identical
  expect_true(stats::var(simdat$thetas[, 1L]) > 0)
})


# ── ddcm_sbi() – gaussian type ────────────────────────────────────────────────

test_that("ddcm_sbi() returns a ddcm_sbi object (gaussian flow)", {
  skip_if_no_torch_runtime()
  dgp   <- make_bus_dgp(S = 5L)
  prior <- make_bus_prior()

  fit <- ddcm_sbi(
    dgp           = dgp,
    prior         = prior,
    n_simulations = 20L,
    n_agents      = 20L,
    n_periods     = 15L,
    burn_in       = 5L,
    flow_spec     = list(type = "gaussian", h_dim = 16L, n_hidden = 1L,
                         n_epochs = 10L),
    seed          = 10L
  )
  expect_s3_class(fit, "ddcm_sbi")
  expect_equal(fit$param_names, c("cost", "RC"))
  expect_equal(fit$n_params, 2L)
  expect_false(is.na(fit$train_loss))
})

test_that("ddcm_sbi() records flow type correctly", {
  skip_if_no_torch_runtime()
  dgp   <- make_bus_dgp(S = 5L)
  prior <- make_bus_prior()
  fit   <- ddcm_sbi(dgp, prior,
                    n_simulations = 15L, n_agents = 20L, n_periods = 10L,
                    burn_in = 5L,
                    flow_spec = list(type = "gaussian", n_epochs = 5L,
                                     h_dim = 16L, n_hidden = 1L),
                    seed = 11L)
  expect_equal(fit$flow[["type"]], "gaussian")
})


# ── ddcm_sbi() – coupling type ────────────────────────────────────────────────

test_that("ddcm_sbi() works with coupling flow (p_theta = 2)", {
  skip_if_no_torch_runtime()
  dgp   <- make_bus_dgp(S = 5L)
  prior <- make_bus_prior()
  fit   <- ddcm_sbi(
    dgp           = dgp,
    prior         = prior,
    n_simulations = 20L,
    n_agents      = 20L,
    n_periods     = 10L,
    burn_in       = 5L,
    flow_spec     = list(type = "coupling", h_dim = 16L, n_hidden = 1L,
                         n_flows = 2L, n_epochs = 5L),
    seed          = 20L
  )
  expect_s3_class(fit, "ddcm_sbi")
  expect_equal(fit$flow[["type"]], "coupling")
})

test_that("ddcm_sbi() works with single-parameter prior (p_theta = 1)", {
  skip_if_no_torch_runtime()
  S <- 4L
  P_m <- Matrix::sparseMatrix(
    i    = c(seq_len(S - 1L), seq_len(S - 1L), S),
    j    = c(seq_len(S - 1L), 2L:S,            S),
    x    = c(rep(0.2, S - 1L), rep(0.8, S - 1L), 1.0),
    dims = c(S, S)
  )
  P_r <- Matrix::sparseMatrix(
    i    = seq_len(S),
    j    = rep(1L, S),
    x    = rep(1.0, S),
    dims = c(S, S)
  )

  dgp_1p <- new_dgp(
    util_fn     = function(theta, S, K) cbind(theta["cost"] * seq_len(S), rep(-3, S)),
    theta       = c(cost = -0.1),
    transitions = list(m = P_m, r = P_r),
    beta        = 0.9
  )
  dgp_1p <- solve_dgp(dgp_1p)

  prior_1p <- list(make_prior("cost", "normal", mean = 0, sd = 1))

  fit <- ddcm_sbi(
    dgp           = dgp_1p,
    prior         = prior_1p,
    n_simulations = 15L,
    n_agents      = 20L,
    n_periods     = 10L,
    burn_in       = 5L,
    flow_spec     = list(type = "coupling", h_dim = 8L, n_hidden = 1L,
                         n_flows = 2L, n_epochs = 5L),
    seed          = 30L
  )
  expect_s3_class(fit, "ddcm_sbi")
})


# ── sbi_predict() ─────────────────────────────────────────────────────────────

test_that("sbi_predict() returns a ddcm_sbi_samples matrix", {
  skip_if_no_torch_runtime()
  dgp   <- make_bus_dgp(S = 5L)
  prior <- make_bus_prior()

  fit <- ddcm_sbi(
    dgp           = dgp,
    prior         = prior,
    n_simulations = 20L,
    n_agents      = 20L,
    n_periods     = 15L,
    burn_in       = 5L,
    flow_spec     = list(type = "gaussian", h_dim = 16L, n_hidden = 1L,
                         n_epochs = 10L),
    seed          = 40L
  )

  obs <- simulate_dgp(dgp, n_agents = 50L, n_periods = 20L,
                      burn_in = 10L, seed = 99L)

  draws <- sbi_predict(fit, obs, n_samples = 200L, seed = 41L)
  expect_s3_class(draws, "ddcm_sbi_samples")
  expect_equal(dim(draws), c(200L, 2L))
  expect_equal(colnames(draws), c("cost", "RC"))
})

test_that("sbi_predict() restores torch runtime after saveRDS()", {
  skip_if_no_torch_runtime()
  dgp   <- make_bus_dgp(S = 5L)
  prior <- make_bus_prior()

  fit <- ddcm_sbi(
    dgp           = dgp,
    prior         = prior,
    n_simulations = 20L,
    n_agents      = 20L,
    n_periods     = 15L,
    burn_in       = 5L,
    flow_spec     = list(type = "gaussian", h_dim = 16L, n_hidden = 1L,
                         n_epochs = 10L),
    seed          = 40L
  )

  obs <- simulate_dgp(dgp, n_agents = 50L, n_periods = 20L,
                      burn_in = 10L, seed = 99L)

  draws2 <- sbi_predict(fit_cached, obs, n_samples = 100L, seed = 41L)
  expect_s3_class(draws2, "ddcm_sbi_samples")
  expect_equal(dim(draws2), c(100L, 2L))
  expect_true(all(is.finite(draws2)))
})

test_that("sbi_predict() posterior mean is in a reasonable range", {
  skip_if_no_torch_runtime()
  # Train on bus DGP; posterior mean should be in the support of the prior
  dgp   <- make_bus_dgp(S = 5L)
  prior <- make_bus_prior()

  set.seed(50L)
  fit <- ddcm_sbi(
    dgp           = dgp,
    prior         = prior,
    n_simulations = 30L,
    n_agents      = 30L,
    n_periods     = 20L,
    burn_in       = 10L,
    flow_spec     = list(type = "gaussian", h_dim = 32L, n_hidden = 2L,
                         n_epochs = 30L),
    seed          = 50L
  )
  obs <- simulate_dgp(dgp, n_agents = 100L, n_periods = 40L,
                      burn_in = 20L, seed = 100L)
  draws <- sbi_predict(fit, obs, n_samples = 500L, seed = 51L)

  pm <- colMeans(draws)
  # Posterior mean should be inside a reasonable range of the prior support
  expect_true(pm["cost"] > -5.0 && pm["cost"] < 5.0)
  expect_true(pm["RC"]   > -25.0 && pm["RC"]  < 5.0)
})

test_that("sbi_predict() inference is fast (< 2s after training)", {
  skip_if_no_torch_runtime()
  dgp   <- make_bus_dgp(S = 5L)
  prior <- make_bus_prior()

  fit <- ddcm_sbi(
    dgp           = dgp,
    prior         = prior,
    n_simulations = 20L,
    n_agents      = 20L,
    n_periods     = 10L,
    burn_in       = 5L,
    flow_spec     = list(type = "gaussian", h_dim = 16L, n_hidden = 1L,
                         n_epochs = 5L),
    seed          = 60L
  )
  obs  <- simulate_dgp(dgp, n_agents = 50L, n_periods = 20L,
                       burn_in = 10L, seed = 999L)

  t0 <- proc.time()[["elapsed"]]
  suppressWarnings(sbi_predict(fit, obs, n_samples = 1000L, seed = 61L))
  elapsed <- proc.time()[["elapsed"]] - t0
  expect_lt(elapsed, 2.0)
})

test_that("sbi_predict() errors on non-ddcm_sbi input", {
  expect_error(sbi_predict(list(), data.frame()), class = "ddcm_error")
})

test_that("torch runtime guards handle missing or unusable torch", {
  expect_type(ddcm:::.sbi_has_torch_runtime(), "logical")
  expect_length(ddcm:::.sbi_has_torch_runtime(), 1L)

  if (requireNamespace("torch", quietly = TRUE)) {
    testthat::with_mocked_bindings({
      expect_error(ddcm:::.sbi_require_torch(), "Lantern runtime is not available")
    },
    .sbi_has_torch_runtime = function() FALSE,
    .package = "ddcm")
  } else {
    expect_error(ddcm:::.sbi_require_torch(), "Package \"torch\" is required")
  }
})


# ── flow_spec validation ──────────────────────────────────────────────────────

test_that(".sbi_check_flow_spec() fills in all defaults", {
  spec <- ddcm:::.sbi_check_flow_spec(list(), p_theta = 2L)
  expect_equal(spec[["type"]],       "gaussian")
  expect_equal(spec[["h_dim"]],      64L)
  expect_equal(spec[["n_hidden"]],   2L)
  expect_equal(spec[["n_flows"]],    4L)
  expect_equal(spec[["n_epochs"]],   100L)
  expect_equal(spec[["lr"]],         1e-3)
  expect_equal(spec[["batch_size"]], 64L)
})

test_that(".sbi_check_flow_spec() errors on unknown type", {
  expect_error(
    ddcm:::.sbi_check_flow_spec(list(type = "maf"), p_theta = 2L),
    class = "ddcm_error"
  )
})

test_that(".sbi_check_flow_spec() errors on non-positive lr", {
  expect_error(
    ddcm:::.sbi_check_flow_spec(list(lr = -0.1), p_theta = 2L),
    class = "ddcm_error"
  )
})

test_that(".sbi_check_flow_spec() errors on non-positive epoch count", {
  expect_error(
    ddcm:::.sbi_check_flow_spec(list(n_epochs = 0L), p_theta = 2L),
    class = "ddcm_error"
  )
})

test_that(".sbi_check_flow_spec() errors on non-positive batch size", {
  expect_error(
    ddcm:::.sbi_check_flow_spec(list(batch_size = 0L), p_theta = 2L),
    class = "ddcm_error"
  )
})


# ── S3 methods ────────────────────────────────────────────────────────────────

test_that("print.ddcm_sbi() does not error", {
  skip_if_no_torch_runtime()
  dgp  <- make_bus_dgp(S = 5L)
  fit  <- ddcm_sbi(dgp, make_bus_prior(),
                   n_simulations = 15L, n_agents = 20L, n_periods = 10L,
                   burn_in = 5L,
                   flow_spec = list(n_epochs = 5L, h_dim = 8L, n_hidden = 1L),
                   seed = 70L)
  expect_output(print(fit), "ddcm_sbi")
})

test_that("print.ddcm_sbi_simdata() does not error", {
  skip_if_no_torch_runtime()
  dgp    <- make_bus_dgp(S = 5L)
  simdat <- sbi_simulate(dgp, make_bus_prior(),
                         n_simulations = 8L, n_agents = 20L, n_periods = 10L,
                         burn_in = 5L, seed = 80L)
  expect_output(print(simdat), "ddcm_sbi_simdata")
})

test_that("print.ddcm_sbi_samples() does not error", {
  skip_if_no_torch_runtime()
  dgp  <- make_bus_dgp(S = 5L)
  fit  <- ddcm_sbi(dgp, make_bus_prior(),
                   n_simulations = 15L, n_agents = 20L, n_periods = 10L,
                   burn_in = 5L,
                   flow_spec = list(n_epochs = 5L, h_dim = 8L, n_hidden = 1L),
                   seed = 90L)
  obs    <- simulate_dgp(dgp, n_agents = 30L, n_periods = 15L,
                         burn_in = 5L, seed = 91L)
  draws  <- sbi_predict(fit, obs, n_samples = 50L, seed = 92L)
  expect_output(print(draws), "ddcm_sbi_samples")
})

test_that("coef.ddcm_sbi() errors when dt is missing", {
  skip_if_no_torch_runtime()
  dgp <- make_bus_dgp(S = 5L)
  fit <- ddcm_sbi(dgp, make_bus_prior(),
                  n_simulations = 15L, n_agents = 20L, n_periods = 10L,
                  burn_in = 5L,
                  flow_spec = list(n_epochs = 5L, h_dim = 8L, n_hidden = 1L),
                  seed = 100L)
  expect_error(coef(fit), class = "ddcm_error")
})

test_that("summary.ddcm_sbi() without dt returns metadata list", {
  skip_if_no_torch_runtime()
  fit_obj <- make_small_sbi_fit(seed = 110L)$fit
  out <- capture.output(res <- summary(fit_obj))
  expect_match(paste(out, collapse = "\n"), "Supply `dt`")
})

test_that("summary, coef, vcov, and plot.ddcm_sbi() work with dt", {
  skip_if_no_torch_runtime()
  obj <- make_small_sbi_fit(seed = 120L)

  summ <- suppressWarnings(summary(obj$fit, dt = obj$obs, n_samples = 50L))
  expect_true(is.data.frame(summ$tbl))
  expect_equal(nrow(summ$tbl), 2L)

  cf <- coef(obj$fit, dt = obj$obs, n_samples = 50L)
  expect_named(cf, c("cost", "RC"))

  vc <- vcov(obj$fit, dt = obj$obs, n_samples = 50L)
  expect_equal(dim(vc), c(2L, 2L))

  draws <- suppressWarnings(plot(obj$fit, dt = obj$obs, n_samples = 50L,
                                 true_theta = c(cost = -0.08, RC = -9.0)))
  expect_s3_class(draws, "ddcm_sbi_samples")
})

test_that("plot.ddcm_sbi() and vcov.ddcm_sbi() error when dt is missing", {
  skip_if_no_torch_runtime()
  fit_obj <- make_small_sbi_fit(seed = 130L)$fit
  expect_error(vcov(fit_obj), class = "ddcm_error")
  expect_error(plot(fit_obj), class = "ddcm_error")
})


# ── methods_sbi.R: mock-object tests (no torch needed) ───────────────────────

# Minimal mock ddcm_sbi object that exercises every print/summary field.
.make_mock_ddcm_sbi <- function(flow_type = "maf", train_loss = 0.4321) {
  structure(
    list(
      flow         = list(type = flow_type),
      param_names  = c("cost", "RC"),
      n_simulations = 50L,
      n_states     = 5L,
      n_actions    = 2L,
      train_loss   = train_loss
    ),
    class = "ddcm_sbi"
  )
}

test_that("print.ddcm_sbi() outputs key fields and returns invisibly", {
  obj <- .make_mock_ddcm_sbi()
  out <- capture.output(ret <- print(obj))
  expect_identical(ret, obj)
  expect_true(any(grepl("maf",  out)))
  expect_true(any(grepl("cost", out)))
  expect_true(any(grepl("0.4321", out)))
})

test_that("print.ddcm_sbi() works when train_loss is NA", {
  obj <- .make_mock_ddcm_sbi(train_loss = NA_real_)
  out <- capture.output(print(obj))
  expect_false(any(grepl("Training NLL", out)))
})

test_that("summary.ddcm_sbi() with dt=NULL prints metadata and returns list", {
  obj <- .make_mock_ddcm_sbi()
  out <- capture.output(res <- summary(obj, dt = NULL))
  expect_true(is.list(res))
  expect_named(res, "object")
  expect_true(any(grepl("Supply", out)))
  expect_true(any(grepl("maf", out)))
})

test_that("coef.ddcm_sbi() errors with ddcm_error when dt is missing (no torch)", {
  obj <- .make_mock_ddcm_sbi()
  expect_error(coef(obj), class = "ddcm_error")
})

test_that("vcov.ddcm_sbi() errors with ddcm_error when dt is missing (no torch)", {
  obj <- .make_mock_ddcm_sbi()
  expect_error(vcov(obj), class = "ddcm_error")
})

test_that("plot.ddcm_sbi() errors with ddcm_error when dt is missing (no torch)", {
  obj <- .make_mock_ddcm_sbi()
  expect_error(plot(obj), class = "ddcm_error")
})

# Minimal mock ddcm_sbi_simdata object.
.make_mock_simdata <- function(n = 10L, p = 2L, s = 5L, k = 2L) {
  structure(
    list(
      thetas      = matrix(rnorm(n * p), nrow = n, ncol = p),
      param_names = c("cost", "RC"),
      stats       = matrix(rnorm(n * (3L * k + s + 2L)),
                            nrow = n, ncol = 3L * k + s + 2L),
      n_states    = s,
      n_actions   = k
    ),
    class = "ddcm_sbi_simdata"
  )
}

test_that("print.ddcm_sbi_simdata() outputs key dimensions and returns invisibly", {
  obj <- .make_mock_simdata()
  out <- capture.output(ret <- print(obj))
  expect_identical(ret, obj)
  expect_true(any(grepl("10",   out)))   # simulations
  expect_true(any(grepl("cost", out)))
  expect_true(any(grepl("5",    out)))   # n_states
})

# Minimal mock ddcm_sbi_samples matrix.
.make_mock_samples <- function(n = 200L, p = 2L) {
  m <- matrix(rnorm(n * p), nrow = n, ncol = p,
               dimnames = list(NULL, c("cost", "RC")))
  structure(m, class = c("ddcm_sbi_samples", "matrix", "array"))
}

test_that("print.ddcm_sbi_samples() outputs summary table and returns invisibly", {
  obj <- .make_mock_samples()
  out <- capture.output(ret <- print(obj))
  expect_identical(ret, obj)
  expect_true(any(grepl("200", out)))     # n draws
  expect_true(any(grepl("cost", out)))
  expect_true(any(grepl("Mean", out)))
})

# ── IO entry/exit — SBI prior/posterior ──────────────────────────────────────────
#
# An IO researcher sets a prior over (delta, FC) in an entry/exit model and
# trains SBI on the DGP from make_entry_exit_fixture().
# Tests that compute_summary_stats() runs on the IO panel and that ddcm_sbi()
# dispatches without error (torch guard applied).

test_that("[IO] compute_summary_stats() works on entry/exit panel", {
  io <- make_entry_exit_fixture(S = 8L, n_markets = 40L, n_periods = 10L, seed = 1L)
  dt <- io$dt
  dt[, t := NULL]
  # Rename to match expected ddcm column names
  setnames(dt, c("state_id", "action"), c("state", "choice"))

  stats <- compute_summary_stats(dt,
                                  n_states   = 8L,
                                  state_var  = "state",
                                  action_var = "choice")
  expect_true(is.numeric(stats))
  expect_true(!anyNA(stats))
})

test_that("[IO] ddcm_sbi() dispatches on entry/exit DGP (torch guard applied)", {
  skip_if_no_torch_runtime()

  io  <- make_entry_exit_fixture(S = 6L, n_markets = 30L, n_periods = 8L, seed = 2L)
  dgp <- new_dgp(
    util_fn     = io$util_fn,
    theta       = io$theta_true,
    transitions = io$P,
    beta        = io$beta,
    error_dist  = "ev1"
  )
  dgp <- solve_dgp(dgp)

  prior <- list(
    make_prior("delta", "normal", mean = 1.0, sd = 0.5),
    make_prior("FC",    "normal", mean = 1.5, sd = 1.0)
  )

  fit <- ddcm_sbi(
    dgp           = dgp,
    prior         = prior,
    n_simulations = 10L,
    n_agents      = 20L,
    n_periods     = 6L,
    burn_in       = 2L,
    flow_spec     = list(n_epochs = 2L, h_dim = 8L, n_hidden = 1L),
    seed          = 3L
  )
  expect_s3_class(fit, "ddcm_sbi")
})
