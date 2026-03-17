# Tests for Extension 5 — non-separable / correlated errors and MSL.

library(Matrix)

make_nonsep_P <- function(S = 4L) {
  i_keep <- seq_len(S)
  j_keep <- pmin(i_keep + 1L, S)
  P_keep <- Matrix::sparseMatrix(
    i = i_keep,
    j = j_keep,
    x = rep(1.0, S),
    dims = c(S, S)
  )
  P_replace <- Matrix::sparseMatrix(
    i = seq_len(S),
    j = rep(1L, S),
    x = rep(1.0, S),
    dims = c(S, S)
  )
  structure(
    list("1" = P_keep, "2" = P_replace),
    class         = c("ddcm_transitions", "list"),
    n_states      = S,
    n_actions     = 2L,
    action_levels = c(1L, 2L)
  )
}

nonsep_util_fn <- function(theta, S, K, shocks = NULL) {
  base <- cbind(
    theta[1L] * seq_len(S),
    rep(theta[1L] + theta[2L], S)
  )
  if (is.null(shocks)) return(base)

  R <- nrow(shocks)
  out <- array(rep(base, R), dim = c(S, K, R))
  for (r in seq_len(R)) {
    out[, , r] <- out[, , r] + matrix(shocks[r, ], nrow = S, ncol = K, byrow = TRUE)
  }
  out
}

make_nonsep_panel <- function(seed = 11L, nsim = 16L, n_periods = 10L) {
  P <- make_nonsep_P()
  theta_true <- c(cost = -0.12, RC = -1.0)
  shock_process <- list(type = "iid", dist = "normal", sigma = 0.4, seed = seed)

  bel <- bellman_operator(
    util          = ddcm:::.base_util_from_fn(nonsep_util_fn, theta_true, 4L, 2L),
    P             = P,
    beta          = 0.9,
    error_sep     = FALSE,
    n_sim_draws   = 64L,
    shock_process = shock_process,
    util_fn       = nonsep_util_fn,
    theta         = theta_true,
    tol           = 1e-6,
    max_iter      = 2000L
  )

  sim <- simulate_path_nonsep(
    P             = P,
    util_fn       = nonsep_util_fn,
    theta         = theta_true,
    beta          = 0.9,
    V             = bel$V,
    nsim          = nsim,
    n_periods     = n_periods,
    shock_process = shock_process,
    seed          = seed,
    action_levels = c(1L, 2L),
    return_shocks = FALSE
  )

  list(
    data = data.table::data.table(
      id          = sim$sim_id,
      t           = sim$period,
      mileage_bin = sim$state_id,
      choice      = as.integer(sim$action)
    ),
    P = P,
    theta = theta_true,
    shock_process = shock_process
  )
}


test_that("draw_shocks() handles correlated, AR(1), and latent-type processes", {
  corr_draws <- draw_shocks(
    n_draws   = 400L,
    n_actions = 2L,
    n_periods = 1L,
    process   = "correlated",
    corr      = matrix(c(1.0, 0.6, 0.6, 1.0), 2L, 2L),
    seed      = 1L
  )
  expect_equal(dim(corr_draws), c(400L, 2L))
  expect_gt(stats::cor(corr_draws[, 1L], corr_draws[, 2L]), 0.35)

  ar_draws <- draw_shocks(
    n_draws   = 250L,
    n_actions = 1L,
    n_periods = 8L,
    process   = "ar1",
    rho       = 0.7,
    seed      = 2L
  )
  lag0 <- c(ar_draws[, 1:7, 1L])
  lag1 <- c(ar_draws[, 2:8, 1L])
  expect_gt(stats::cor(lag0, lag1), 0.35)

  type_draws <- draw_shocks(
    n_draws      = 300L,
    n_actions    = 2L,
    n_periods    = 1L,
    process      = "latent_types",
    type_weights = c(0.75, 0.25),
    type_means   = rbind(c(1.5, 1.5), c(-1.5, -1.5)),
    type_sds     = c(0.1, 0.1),
    seed         = 3L,
    return_types = TRUE
  )
  expect_true(is.array(type_draws) || is.matrix(type_draws))
  expect_length(attr(type_draws, "type_id"), 300L)
  expect_equal(sort(unique(attr(type_draws, "type_id"))), c(1L, 2L))
})


test_that("em_iterate() recovers mixture weights from separated log-likelihoods", {
  loglik_mat <- rbind(
    cbind(rep(0, 70), rep(-3, 70)),
    cbind(rep(-3, 30), rep(0, 30))
  )
  em_fit <- em_iterate(loglik_mat, tol = 1e-10)

  expect_s3_class(em_fit, "ddcm_em_types")
  expect_true(em_fit$converged)
  expect_equal(sum(em_fit$weights), 1, tolerance = 1e-10)
  expect_lt(max(abs(em_fit$weights - c(0.7, 0.3))), 0.05)
})


test_that("bellman_operator() supports non-separable shock-aware utilities", {
  P <- make_nonsep_P()
  theta <- c(cost = -0.12, RC = -1.0)
  shock_process <- list(
    type = "correlated",
    dist = "normal",
    corr = matrix(c(1.0, 0.4, 0.4, 1.0), 2L, 2L),
    sigma = 0.5,
    seed = 5L
  )

  bel <- bellman_operator(
    util          = ddcm:::.base_util_from_fn(nonsep_util_fn, theta, 4L, 2L),
    P             = P,
    beta          = 0.9,
    error_sep     = FALSE,
    n_sim_draws   = 96L,
    shock_process = shock_process,
    util_fn       = nonsep_util_fn,
    theta         = theta,
    tol           = 1e-6,
    max_iter      = 2000L
  )

  expect_true(bel$converged)
  expect_length(bel$V, 4L)
  expect_equal(dim(bel$ccp), c(4L, 2L))
  expect_true(all(is.finite(bel$V)))
  expect_equal(rowSums(bel$ccp), rep(1, 4L), tolerance = 1e-8)
})


test_that("ddcm() runs MSL and simulate.ddcm() returns shock columns", {
  panel <- make_nonsep_panel(seed = 13L)

  fit <- ddcm(
    formula       = choice ~ mileage_bin | t,
    data          = panel$data,
    util_fn       = nonsep_util_fn,
    theta_init    = c(cost = -0.08, RC = -0.8),
    beta          = 0.9,
    id_var        = "id",
    algorithm     = "msl",
    error_sep     = FALSE,
    n_sim_draws   = 48L,
    shock_process = panel$shock_process,
    control       = list(eval.max = 80L, iter.max = 60L)
  )

  expect_s3_class(fit, "ddcm")
  expect_equal(fit$algorithm, "msl")
  expect_false(fit$error_sep)
  expect_true(is.finite(fit$loglik))

  sim_fit <- simulate(
    fit,
    nsim = 6L,
    n_periods = 5L,
    seed = 21L,
    return_shocks = TRUE
  )
  expect_s3_class(sim_fit, "ddcm_sim")
  expect_true(all(c("shock_1", "shock_2") %in% names(sim_fit)))
  expect_equal(nrow(sim_fit), 30L)
})


test_that("non-separable DGP solve/simulate pipeline works", {
  P <- make_nonsep_P()
  theta <- c(cost = -0.1, RC = -0.9)
  shock_process <- list(type = "iid", dist = "normal", sigma = 0.35, seed = 7L)

  dgp <- new_dgp(
    util_fn       = nonsep_util_fn,
    theta         = theta,
    transitions   = P,
    beta          = 0.9,
    error_dist    = make_error_dist("nonsep", process = "iid", base_dist = "normal", sigma = 0.35, seed = 7L),
    error_sep     = FALSE,
    n_sim_draws   = 48L,
    shock_process = shock_process
  )
  dgp_solved <- solve_dgp(dgp)
  syn <- simulate_dgp(dgp_solved, n_agents = 12L, n_periods = 6L, seed = 8L)

  expect_true(dgp_solved$solved)
  expect_equal(nrow(syn), 72L)
  expect_true(all(syn$action %in% c("1", "2") | syn$action %in% c(1L, 2L)))
})
