# tests/testthat/test-bayes.R
#
# Unit tests for full Bayesian estimation (IJC sampler).
library(Matrix)

# ── Local fixtures ─────────────────────────────────────────────────────────────

# A tiny 2-state / 2-action transition object suitable for fast MCMC tests.
make_P2_bayes <- function() {
  P0 <- Matrix::sparseMatrix(
    i = c(1L, 2L), j = c(1L, 2L), x = c(1.0, 1.0), dims = c(2L, 2L)
  )
  P1 <- Matrix::sparseMatrix(
    i = c(1L, 2L), j = c(2L, 1L), x = c(1.0, 1.0), dims = c(2L, 2L)
  )
  structure(
    list("1" = P0, "2" = P1),
    class         = c("ddcm_transitions", "list"),
    n_states      = 2L,
    n_actions     = 2L,
    action_levels = c(1L, 2L)
  )
}

# Small synthetic dataset: 100 observations, state_id ∈ {1, 2}, action ∈ {1, 2}.
make_dt_bayes <- function(seed = 42L) {
  set.seed(seed)
  n  <- 100L
  s  <- sample(1L:2L, n, replace = TRUE)
  # Utility: action 1 gives theta[1] * s, action 2 gives 0.
  # With theta = c(-0.5), action 1 less preferred in state 2.
  p  <- plogis(0.5 * s)  # higher state → more likely to take action 2
  a  <- ifelse(stats::runif(n) < p, 2L, 1L)
  data.table::data.table(state_id = s, decision = a)
}

util_fn_bayes <- function(theta, S, K) {
  u <- matrix(0.0, nrow = S, ncol = K)
  u[, 1L] <- theta[1L] * seq_len(S)
  u
}

P2   <- make_P2_bayes()
dt2  <- make_dt_bayes()

# ── make_prior ─────────────────────────────────────────────────────────────────

test_that("make_prior() returns a ddcm_prior for all valid distributions", {
  pr_n  <- make_prior("cost",  "normal",    mean = 0, sd = 5)
  pr_t  <- make_prior("cost",  "student_t", df = 3, location = 0, scale = 2)
  pr_c  <- make_prior("cost",  "cauchy",    location = 0, scale = 1)
  pr_u  <- make_prior("cost",  "uniform",   lower = -5, upper = 5)
  pr_f  <- make_prior("cost",  "flat")

  expect_s3_class(pr_n, "ddcm_prior")
  expect_s3_class(pr_t, "ddcm_prior")
  expect_s3_class(pr_c, "ddcm_prior")
  expect_s3_class(pr_u, "ddcm_prior")
  expect_s3_class(pr_f, "ddcm_prior")
})

test_that("make_prior() fills default hyperparameters", {
  pr <- make_prior("cost")
  expect_equal(pr$hyper$mean, 0)
  expect_equal(pr$hyper$sd, 10)
})

test_that("make_prior() errors on invalid dist", {
  expect_error(make_prior("cost", "lognormal"), class = "ddcm_error")
})

test_that("make_prior() errors on non-positive sd", {
  expect_error(make_prior("cost", "normal", mean = 0, sd = -1), class = "ddcm_error")
})

test_that("make_prior() errors on uniform with lower >= upper", {
  expect_error(make_prior("cost", "uniform", lower = 5, upper = 2), class = "ddcm_error")
  expect_error(make_prior("cost", "uniform"), class = "ddcm_error")
})

test_that("IJC log-prior handles bounded uniform and flat consistently", {
  theta <- c(cost = 0)
  expect_equal(
    ddcm:::.ijc_logprior(theta, list(make_prior("cost", "uniform",
                                                lower = -1, upper = 1))),
    -log(2)
  )
  expect_equal(
    ddcm:::.ijc_logprior(theta, list(make_prior("cost", "flat"))),
    0
  )
  expect_equal(
    ddcm:::.ijc_logprior(c(cost = 2), list(make_prior("cost", "uniform",
                                                      lower = -1, upper = 1))),
    -Inf
  )
})

test_that("print.ddcm_prior() is silent and returns invisibly", {
  pr  <- make_prior("RC", "normal", mean = -9, sd = 3)
  out <- capture.output(res <- print(pr))
  expect_true(grepl("ddcm_prior", out[1L]))
  expect_identical(res, pr)
})

# ── ddcm_bayes() — input validation ───────────────────────────────────────────

test_that("ddcm_bayes() errors without theta_init", {
  expect_error(
    ddcm_bayes(dt = dt2, P = P2, util_fn = util_fn_bayes, beta = 0.9,
               action_var = "decision"),
    class = "ddcm_error"
  )
})

test_that("ddcm_bayes() errors with invalid P class", {
  fake_P <- list(x = 1)
  expect_error(
    ddcm_bayes(dt = dt2, P = fake_P, util_fn = util_fn_bayes, beta = 0.9,
               theta_init = c(cost = -0.5), action_var = "decision"),
    class = "ddcm_error"
  )
})

test_that("ddcm_bayes() errors with invalid method", {
  expect_error(
    ddcm_bayes(dt = dt2, P = P2, util_fn = util_fn_bayes, beta = 0.9,
               theta_init = c(cost = -0.5), action_var = "decision",
               method = "gibbs"),
    class = "ddcm_error"
  )
})

# ── ddcm_bayes() — IJC sampler ─────────────────────────────────────────────────

test_that("ddcm_bayes(method='ijc') runs and returns a ddcm_bayes object", {
  fit <- ddcm_bayes(
    dt         = dt2,
    P          = P2,
    util_fn    = util_fn_bayes,
    beta       = 0.9,
    method     = "ijc",
    theta_init = c(cost = -0.5),
    action_var = "decision",
    n_iter     = 200L,
    n_warmup   = 100L,
    n_chains   = 2L,
    seed       = 1L
  )
  expect_s3_class(fit, "ddcm_bayes")
  expect_equal(fit$method, "ijc")
  expect_equal(ncol(fit$draws_theta), 1L)
  expect_equal(nrow(fit$draws_theta), 400L)  # 2 chains × 200 draws
  expect_equal(fit$n_obs, nrow(dt2))
})

test_that("ddcm_bayes(method='ijc') stores accept_rates for each chain", {
  fit <- ddcm_bayes(
    dt = dt2, P = P2, util_fn = util_fn_bayes, beta = 0.9,
    theta_init = c(cost = -0.5), action_var = "decision",
    n_iter = 100L, n_warmup = 50L, n_chains = 2L, seed = 2L
  )
  expect_length(fit$accept_rates, 2L)
  expect_true(all(fit$accept_rates >= 0 & fit$accept_rates <= 1))
})

test_that("ddcm_bayes() with custom prior runs without error", {
  pr <- list(make_prior("cost", "normal", mean = -0.5, sd = 1))
  fit <- ddcm_bayes(
    dt         = dt2, P = P2, util_fn = util_fn_bayes, beta = 0.9,
    theta_init = c(cost = -0.5), action_var = "decision",
    prior      = pr,
    n_iter     = 100L, n_warmup = 50L, n_chains = 1L, seed = 3L
  )
  expect_s3_class(fit, "ddcm_bayes")
  expect_identical(fit$prior, pr)
})

test_that("ddcm_bayes() stores MLE warm-start reference", {
  fit <- ddcm_bayes(
    dt = dt2, P = P2, util_fn = util_fn_bayes, beta = 0.9,
    theta_init = c(cost = -0.5), action_var = "decision",
    n_iter = 100L, n_warmup = 50L, n_chains = 1L, seed = 4L
  )
  # theta_mle should be set (warm-start NFXP ran or fell back to theta_init)
  expect_named(fit$theta_mle, "cost")
  # loglik_mle is numeric (possibly NA if warm-start failed)
  expect_true(is.numeric(fit$loglik_mle))
})

# ── S3 methods ─────────────────────────────────────────────────────────────────

test_that("print.ddcm_bayes() runs silently and returns x invisibly", {
  fit <- ddcm_bayes(
    dt = dt2, P = P2, util_fn = util_fn_bayes, beta = 0.9,
    theta_init = c(cost = -0.5), action_var = "decision",
    n_iter = 100L, n_warmup = 50L, n_chains = 1L, seed = 5L
  )
  out <- capture.output(res <- print(fit))
  expect_match(out[1L], "ddcm_bayes")
  expect_identical(res, fit)
})

test_that("summary.ddcm_bayes() returns a summary with correct dimensions", {
  fit <- ddcm_bayes(
    dt = dt2, P = P2, util_fn = util_fn_bayes, beta = 0.9,
    theta_init = c(cost = -0.5), action_var = "decision",
    n_iter = 200L, n_warmup = 100L, n_chains = 2L, seed = 6L
  )
  s <- suppressMessages(summary(fit))
  expect_s3_class(s, "summary.ddcm_bayes")
  expect_true(is.data.frame(s$tbl))
  expect_equal(nrow(s$tbl), 1L)     # 1 parameter
})

test_that("summary.ddcm_bayes() adds MLE and Rhat columns for multi-chain IJC", {
  fit <- ddcm_bayes(
    dt = dt2, P = P2, util_fn = util_fn_bayes, beta = 0.9,
    theta_init = c(cost = -0.5), action_var = "decision",
    n_iter = 120L, n_warmup = 60L, n_chains = 2L, seed = 61L
  )

  s <- suppressMessages(summary(fit))
  expect_true(all(c("MLE", "Rhat") %in% names(s$tbl)))
  expect_true(is.finite(s$tbl$MLE[[1L]]))
  expect_true(is.finite(s$tbl$Rhat[[1L]]) || is.na(s$tbl$Rhat[[1L]]))
})

test_that("print.ddcm_bayes() omits accept-rate line when rates are NA", {
  fit <- ddcm_bayes(
    dt = dt2, P = P2, util_fn = util_fn_bayes, beta = 0.9,
    theta_init = c(cost = -0.5), action_var = "decision",
    n_iter = 80L, n_warmup = 40L, n_chains = 1L, seed = 62L
  )
  fit$accept_rates <- NA_real_

  out <- capture.output(print(fit))
  expect_false(any(grepl("Accept rates|E\\[accept_stat\\]", out)))
})

test_that("print.summary.ddcm_bayes() returns x invisibly", {
  fit <- ddcm_bayes(
    dt = dt2, P = P2, util_fn = util_fn_bayes, beta = 0.9,
    theta_init = c(cost = -0.5), action_var = "decision",
    n_iter = 100L, n_warmup = 50L, n_chains = 1L, seed = 63L
  )

  s <- suppressMessages(summary(fit))
  out <- capture.output(res <- print(s))
  expect_match(out[1L], "ddcm_bayes summary")
  expect_identical(res, s)
})

test_that("coef.ddcm_bayes() returns a named numeric vector", {
  fit <- ddcm_bayes(
    dt = dt2, P = P2, util_fn = util_fn_bayes, beta = 0.9,
    theta_init = c(cost = -0.5), action_var = "decision",
    n_iter = 200L, n_warmup = 100L, n_chains = 1L, seed = 7L
  )
  co <- coef(fit)
  expect_named(co, "cost")
  expect_true(is.numeric(co))
})

test_that("vcov.ddcm_bayes() returns a numeric matrix", {
  fit <- ddcm_bayes(
    dt = dt2, P = P2, util_fn = util_fn_bayes, beta = 0.9,
    theta_init = c(cost = -0.5), action_var = "decision",
    n_iter = 200L, n_warmup = 100L, n_chains = 1L, seed = 8L
  )
  vc <- vcov(fit)
  expect_true(is.matrix(vc))
  expect_equal(dim(vc), c(1L, 1L))
  expect_true(vc[1, 1] > 0)
})

test_that("plot.ddcm_bayes() returns x invisibly", {
  fit <- ddcm_bayes(
    dt = dt2, P = P2, util_fn = util_fn_bayes, beta = 0.9,
    theta_init = c(cost = -0.5), action_var = "decision",
    n_iter = 100L, n_warmup = 50L, n_chains = 1L, seed = 8L
  )

  expect_silent_plot(expect_identical(plot(fit, type = "trace"), fit))
})

test_that("plot.ddcm_bayes() supports base-R density and both modes", {
  fit <- ddcm_bayes(
    dt = dt2, P = P2, util_fn = util_fn_bayes, beta = 0.9,
    theta_init = c(cost = -0.5), action_var = "decision",
    n_iter = 100L, n_warmup = 50L, n_chains = 1L, seed = 64L
  )

  expect_silent_plot(expect_identical(plot(fit, type = "density"), fit))
  expect_silent_plot(expect_identical(plot(fit, type = "both"), fit))
})

test_that("plot.ddcm_bayes() errors when pars does not match", {
  fit <- ddcm_bayes(
    dt = dt2, P = P2, util_fn = util_fn_bayes, beta = 0.9,
    theta_init = c(cost = -0.5), action_var = "decision",
    n_iter = 100L, n_warmup = 50L, n_chains = 1L, seed = 9L
  )
  expect_error(plot(fit, pars = "does_not_exist"), class = "ddcm_error")
})

test_that("as.ddcm() converts a ddcm_bayes object to a ddcm object", {
  fit <- ddcm_bayes(
    dt = dt2, P = P2, util_fn = util_fn_bayes, beta = 0.9,
    theta_init = c(cost = -0.5), action_var = "decision",
    n_iter = 200L, n_warmup = 100L, n_chains = 1L, seed = 9L
  )
  obj <- as.ddcm(fit)
  expect_s3_class(obj, "ddcm")
  expect_named(obj$theta, "cost")
  expect_true(is.numeric(obj$V))
  expect_equal(length(obj$V), 2L)
})

# ── HMC sampler (rstan) ────────────────────────────────────────────────────────

skip_if_no_hmc_runtime <- function() {
  testthat::skip_if_not_installed("rstan")
  testthat::skip_if_not_installed("RcppEigen")
}

test_that("ddcm_bayes(method='hmc') errors on non-formula util_fn", {
  skip_if_no_hmc_runtime()
  expect_error(
    ddcm_bayes(
      dt         = dt2,
      P          = P2,
      util_fn    = util_fn_bayes,   # closure, not formula
      beta       = 0.9,
      method     = "hmc",
      theta_init = c(cost = -0.5),
      action_var = "decision",
      n_iter     = 50L,
      n_warmup   = 50L,
      n_chains   = 1L,
      seed       = 10L
    ),
    class = "ddcm_error"
  )
})

test_that("ddcm_bayes(method='hmc') produces draws matrix via rstan", {
  skip_if_no_hmc_runtime()
  # list-of-formulas util_fn: action "1" gets intercept, action "2" gets intercept only
  util_hmc <- list("1" = ~ 0 + state_id, "2" = ~ 1)
  fit <- ddcm_bayes(
    dt           = dt2,
    P            = P2,
    util_fn      = util_hmc,
    beta         = 0.9,
    method       = "hmc",
    theta_init   = c(state_id = -0.5, intercept = -1.0),
    action_var   = "decision",
    n_iter       = 50L,
    n_warmup     = 50L,
    n_chains     = 2L,
    seed         = 10L,
    stan_control = list(refresh = 0L)
  ) |> suppressWarnings()
  expect_s3_class(fit, "ddcm_bayes")
  expect_equal(fit$method, "hmc")
  expect_equal(nrow(fit$draws_theta), 100L)
  expect_equal(ncol(fit$draws_theta), 2L)
  expect_true(!is.null(fit$fit_stan))
})
