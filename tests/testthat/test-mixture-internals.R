library(ddcm)

.make_obs_info_mock <- function() {
  list(
    obs_s = c(1L, 2L),
    obs_a = c(1L, 2L),
    group = c(1L, 2L),
    n_indiv = 2L,
    indiv_ids = c("id1", "id2"),
    trans_from = integer(0L),
    trans_act = integer(0L),
    trans_to = integer(0L),
    trans_group = integer(0L)
  )
}

test_that("mixture parameter helpers round-trip through pack and unpack", {
  theta_list <- list(type1 = c(cost = -0.2, RC = -2.0), type2 = c(cost = -0.5, RC = -3.5))
  gamma_list <- list(type1 = c(rho = 0.1), type2 = c(rho = 0.2))
  spec <- ddcm:::.mixture_spec_dims(theta_list, gamma_list, list(theta = "cost"), 2L)
  par <- ddcm:::.pack_mixture_par(theta_list, gamma_list, pi_logit = c(-0.4), spec = spec)
  unpacked <- ddcm:::.unpack_mixture_par(par, spec)

  expect_equal(unpacked$theta_list[[1L]]["RC"], theta_list[[1L]]["RC"])
  expect_equal(unpacked$theta_list[[2L]]["cost"], theta_list[[2L]]["cost"])
  expect_equal(unpacked$gamma_list[[1L]]["rho"], gamma_list[[1L]]["rho"])
  expect_equal(unpacked$pi_logit, c(-0.4))
})

test_that(".pi_from_logit() returns strictly positive weights summing to one", {
  w <- ddcm:::.pi_from_logit(c(-1000, 0))
  expect_equal(sum(w), 1, tolerance = 1e-12)
  expect_true(all(w > 0))
})

test_that(".compute_loglik_mat() combines mocked per-type solutions into log-likelihood matrix", {
  obs_info <- .make_obs_info_mock()
  theta_list <- list(c(type = 1), c(type = 2))

  res <- testthat::with_mocked_bindings({
    ddcm:::.compute_loglik_mat(
      theta_list = theta_list,
      gamma_list = list(NULL, NULL),
      weights = c(0.6, 0.4),
      util_fn = function(theta, S, K) matrix(0, S, K),
      P = make_P2(),
      S = 2L,
      K = 2L,
      beta = 0.9,
      action_levels = c("0", "1"),
      transition_model = NULL,
      obs_info = obs_info,
      opts = bellman_opts(engine = "r")
    )
  },
  .solve_model = function(theta, ...) {
    if (identical(unname(theta)[1L], 2)) return(NULL)
    list(
      ccp = matrix(c(0.8, 0.2, 0.6, 0.4), nrow = 2L, byrow = TRUE),
      P_used = make_P2()
    )
  },
  .package = "ddcm")

  expect_equal(dim(res$loglik_mat), c(2L, 2L))
  expect_true(all(res$loglik_mat[, 2L] == -1e15))
  expect_true(is.finite(res$total_ll))
})

test_that(".make_mle_nll() returns penalty on compute failure and negates total LL otherwise", {
  theta_list <- list(type1 = c(cost = -0.2, RC = -2.0), type2 = c(cost = -0.5, RC = -3.5))
  spec <- ddcm:::.mixture_spec_dims(theta_list, vector("list", 2L), list(), 2L)
  par <- ddcm:::.pack_mixture_par(theta_list, vector("list", 2L), pi_logit = c(0), spec = spec)

  testthat::with_mocked_bindings({
    nll_ok <- ddcm:::.make_mle_nll(spec, function(theta, S, K) matrix(0, S, K), make_P2(), 2L, 2L, 0.9,
                                   c("0", "1"), NULL, .make_obs_info_mock(), bellman_opts(engine = "r"))
    expect_equal(nll_ok(par), 12.5, tolerance = 1e-12)
  },
  .compute_loglik_mat = function(...) list(loglik_mat = matrix(0, 2L, 2L), total_ll = -12.5),
  .package = "ddcm")

  testthat::with_mocked_bindings({
    nll_bad <- ddcm:::.make_mle_nll(spec, function(theta, S, K) matrix(0, S, K), make_P2(), 2L, 2L, 0.9,
                                    c("0", "1"), NULL, .make_obs_info_mock(), bellman_opts(engine = "r"))
    expect_equal(nll_bad(par), 1e15)
  },
  .compute_loglik_mat = function(...) stop("boom"),
  .package = "ddcm")
})

test_that(".em_log_line() emits formatted convergence messages", {
  expect_message(
    ddcm:::.em_log_line(3L, -100, 0.2, 0.1, 0.05, c(0.6, 0.4), converged = TRUE),
    regexp = "converged"
  )
})

test_that("em_mixture_loop() records Aitken convergence and near-zero weight warnings", {
  obs_info <- .make_obs_info_mock()
  ll_vals <- c(-10, -8, -7.6, -7.6)
  ll_i <- 0L

  testthat::with_mocked_bindings({
    warnings <- character(0L)
    expect_message(
      res <- withCallingHandlers(
        ddcm:::em_mixture_loop(
          theta_init_list = list(c(cost = -0.2), c(cost = -0.5)),
          gamma_init_list = NULL,
          weights_init = c(0.5, 0.5),
          util_fn = function(theta, S, K) matrix(0, S, K),
          P = make_P2(),
          S = 2L,
          K = 2L,
          beta = 0.9,
          action_levels = c("0", "1"),
          transition_model = NULL,
          obs_info = obs_info,
          em_control = list(
            max_iter = 3L,
            tol_aitken = 0.2,
            verbose = TRUE,
            min_weight_warn = 0.5,
            mstep_control = list(eval.max = 5L, iter.max = 5L)
          ),
          opts = bellman_opts(engine = "r")
        ),
        warning = function(w) {
          warnings <<- c(warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      ),
      regexp = "EM iter"
    )

    expect_true(res$converged)
    expect_identical(res$iter, 3L)
    expect_true(isTRUE(res$convergence_criteria$aitken_converged))
    expect_length(res$aitken_path, 3L)
    expect_equal(dim(res$weight_path), c(3L, 2L))
    expect_gte(sum(grepl("near-zero weight", warnings, fixed = TRUE)), 1L)
  },
  .compute_loglik_mat = function(...) {
    ll_i <<- ll_i + 1L
    ll_now <- ll_vals[min(ll_i, length(ll_vals))]
    list(
      loglik_mat = matrix(c(-1, -2, -1.5, -1), nrow = 2L, byrow = TRUE),
      total_ll = ll_now
    )
  },
  em_iterate = function(loglik_mat, weights_init, max_iter, tol) {
    list(
      posterior = matrix(c(0.95, 0.05, 0.95, 0.05), nrow = 2L, byrow = TRUE),
      weights = c(0.95, 0.05)
    )
  },
  .solve_model = function(theta, util_fn, P, beta, S, K, opts, gamma, transition_model, action_levels) {
    list(ccp = matrix(0.5, nrow = 2L, ncol = 2L), P_used = P)
  },
  .obs_loglik = function(ccp, obs_s, obs_a) rep(0, length(obs_s)),
  .as_dense_P = function(P) lapply(P, as.matrix),
  .package = "ddcm")
})

test_that("em_mixture_loop() warns that drop_empty_types is not implemented", {
  obs_info <- .make_obs_info_mock()

  testthat::with_mocked_bindings({
    warnings <- character(0L)
    withCallingHandlers(
      ddcm:::em_mixture_loop(
        theta_init_list = list(c(cost = -0.2), c(cost = -0.5)),
        gamma_init_list = NULL,
        weights_init = c(0.5, 0.5),
        util_fn = function(theta, S, K) matrix(0, S, K),
        P = make_P2(),
        S = 2L,
        K = 2L,
        beta = 0.9,
        action_levels = c("0", "1"),
        transition_model = NULL,
        obs_info = obs_info,
        em_control = list(max_iter = 1L, min_weight_warn = 0.5, drop_empty_types = TRUE),
        opts = bellman_opts(engine = "r")
      ),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )

    expect_true(any(grepl("near-zero weight", warnings, fixed = TRUE)))
    expect_true(any(grepl("not yet implemented", warnings, fixed = TRUE)))
  },
  .compute_loglik_mat = function(...) list(loglik_mat = matrix(c(-1, -2, -1.5, -1), nrow = 2L, byrow = TRUE), total_ll = -10),
  em_iterate = function(loglik_mat, weights_init, max_iter, tol) list(posterior = matrix(c(0.95, 0.05, 0.95, 0.05), nrow = 2L, byrow = TRUE), weights = c(0.95, 0.05)),
  .solve_model = function(theta, util_fn, P, beta, S, K, opts, gamma, transition_model, action_levels) list(ccp = matrix(0.5, nrow = 2L, ncol = 2L), P_used = P),
  .obs_loglik = function(ccp, obs_s, obs_a) rep(0, length(obs_s)),
  .as_dense_P = function(P) lapply(P, as.matrix),
  .package = "ddcm")
})