library(ddcm)

.make_dispatch_mock_P <- function() {
  structure(
    list(
      a = Matrix::Diagonal(2L),
      b = Matrix::Diagonal(2L)
    ),
    class = c("ddcm_transitions", "list"),
    n_states = 2L,
    n_actions = 2L,
    action_levels = c("a", "b")
  )
}

.make_dispatch_mock_fit <- function(with_gamma = FALSE) {
  theta_list <- list(
    type1 = c(cost = -0.2, RC = -2.0),
    type2 = c(cost = -0.5, RC = -3.5)
  )
  gamma_list <- if (with_gamma) {
    list(type1 = c(rho = 0.1), type2 = c(rho = 0.2))
  } else {
    NULL
  }
  spec <- ddcm:::.mixture_spec_dims(theta_list, gamma_list, list(), 2L)

  structure(
    list(
      n_types = 2L,
      type_labels = c("type1", "type2"),
      theta_list = theta_list,
      gamma_list = gamma_list,
      weights = c(0.6, 0.4),
      loglik = -123.4,
      bic = 260.1,
      aic = 250.1,
      n_par = spec$n_par,
      n_obs = 50L,
      n_indiv = 2L,
      converged = TRUE,
      method = "mle",
      ll_path = NULL,
      em_diagnostics = NULL,
      spec = spec,
      shared = list(),
      call = quote(ddcm_mixture(data = dt, formula = action ~ state_id | period)),
      obs_info_cache = NULL,
      util_fn = function(theta, S, K) cbind(theta["cost"] * seq_len(S), rep(theta["cost"] + theta["RC"], S)),
      P = .make_dispatch_mock_P(),
      S = 2L,
      K = 2L,
      beta = 0.9,
      action_levels = c("a", "b"),
      transition_model = NULL,
      posterior = structure(matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2L, byrow = TRUE), dimnames = list(c("id1", "id2"), c("type1", "type2"))),
      indiv_ids = c("id1", "id2"),
      opts = bellman_opts(engine = "r")
    ),
    class = "ddcm_mixture"
  )
}

test_that("methods_mixture fallbacks cover summary, vcov, and coef branches", {
  fit <- .make_dispatch_mock_fit(with_gamma = TRUE)

  fit_no_spec <- fit
  fit_no_spec$spec <- NULL
  s <- summary(fit_no_spec)
  expect_s3_class(s, "summary.ddcm_mixture")
  expect_equal(nrow(s$coef_table), 6L)
  expect_true(any(grepl("cost", rownames(s$coef_table), fixed = TRUE)))
  expect_true(any(grepl("rho", rownames(s$coef_table), fixed = TRUE)))

  expect_warning(vv <- vcov(fit), "observation index cache not found")
  expect_equal(dim(vv), c(fit$n_par, fit$n_par))
  expect_true(all(is.na(diag(vv))))

  expect_equal(unname(coef(fit, which = "weights", type = 2)), fit$weights[2])
  expect_named(coef(fit, which = "gamma", type = "type1"), "rho")
  expect_error(coef(fit, type = "missing"), class = "ddcm_error")
})

test_that("ddcm_mixture() validates shared and dispatches EM with replicated gamma init", {
  dt <- data.frame(choice = c("a", "b"), state_id = c(1L, 2L), period = c(1L, 2L))
  theta_init <- list(type1 = c(cost = -0.2, RC = -2), type2 = c(cost = -0.5, RC = -3))
  gamma_seed <- c(g1 = 0.1, g2 = 0.2)
  transition_model <- structure(list(), class = "ddcm_transition_model")

  expect_error(
    ddcm_mixture(
      data = dt,
      formula = choice ~ state_id | period,
      util_fn = function(theta, S, K) matrix(0, S, K),
      theta_init = theta_init,
      beta = 0.9,
      shared = "theta"
    ),
    class = "ddcm_error"
  )

  testthat::with_mocked_bindings({
    fit <- ddcm_mixture(
      data = dt,
      formula = choice ~ state_id | period,
      util_fn = function(theta, S, K) matrix(0, S, K),
      theta_init = theta_init,
      beta = 0.9,
      n_types = 2L,
      id_var = "id",
      P = .make_dispatch_mock_P(),
      transition_model = transition_model,
      gamma_init = gamma_seed,
      shared = list(theta = "cost"),
      method = "em",
      lower = -2,
      upper = 0,
      lower_gamma = -1,
      upper_gamma = 1
    )

    expect_s3_class(fit, "ddcm_mixture")
    expect_equal(names(fit$gamma_list[[1L]]), c("g1", "g2"))
    expect_equal(names(fit$weights), c("type1", "type2"))
    expect_equal(rownames(fit$posterior), c("id1", "id2"))
  },
  check_positive_integer = function(x, name) as.integer(x),
  check_discount = function(beta) beta,
  check_data = function(data, required) data,
  parse_ddcm_formula = function(formula, dt) list(choice = "choice", state_vars = "state_id", time_var = "period"),
  check_transition_model = function(x) invisible(x),
  gamma_dim = function(model, S, K) 2L,
  precompute_mnl_features = function(model, S, K) model,
  gamma_names_default = function(model, S, K, action_levels) c("g1", "g2"),
  .extract_obs_indices = function(dt, state_var, action_var, action_levels, id_var, time_var) {
    list(n_indiv = 2L, indiv_ids = c("id1", "id2"))
  },
  .mixture_spec_dims = function(theta_list, gamma_list, shared, n_types) {
    list(n_par = 7L, theta_idx = list(1:2, 3:4), gamma_idx = list(5:6, 5:6), par_names = paste0("p", 1:7))
  },
  em_mixture_loop = function(theta_init_list, gamma_init_list, weights_init, util_fn, P, S, K, beta, action_levels, transition_model, obs_info, spec, shared, lower_list, upper_list, lower_gamma_list, upper_gamma_list, em_control, opts) {
    expect_equal(gamma_init_list, rep(list(gamma_seed), 2L))
    expect_equal(lower_list[[1L]], c(-2, -2))
    expect_equal(upper_gamma_list[[1L]], c(1, 1))
    list(
      theta_list = theta_init_list,
      gamma_list = gamma_init_list,
      weights = c(0.55, 0.45),
      loglik_mat = matrix(c(-1, -2, -1.5, -1), nrow = 2L, byrow = TRUE),
      posterior = structure(matrix(c(0.7, 0.3, 0.2, 0.8), nrow = 2L, byrow = TRUE), dimnames = list(NULL, NULL)),
      loglik = -3.5,
      converged = TRUE,
      ll_path = c(-4, -3.5),
      theta_path = NULL,
      weight_path = NULL,
      aitken_path = NULL,
      convergence_criteria = list(ll_converged = TRUE)
    )
  },
  bellman_opts = function(...) list(...),
  .package = "ddcm")
})