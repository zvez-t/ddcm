library(ddcm)

.make_mock_P2 <- function() {
  P0 <- Matrix::sparseMatrix(i = c(1L, 2L), j = c(1L, 2L), x = c(1.0, 1.0), dims = c(2L, 2L))
  P1 <- Matrix::sparseMatrix(i = c(1L, 2L), j = c(2L, 1L), x = c(1.0, 1.0), dims = c(2L, 2L))
  structure(
    list("0" = P0, "1" = P1),
    class = c("ddcm_transitions", "list"),
    n_states = 2L,
    n_actions = 2L,
    action_levels = c("0", "1")
  )
}

.make_mock_mixture_fit <- function(method = "mle", with_gamma = FALSE, bad_util = FALSE) {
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

  util_fn <- if (bad_util) {
    function(theta, S, K) stop("bad utility")
  } else {
    function(theta, S, K) {
      cbind(theta["cost"] * seq_len(S), rep(theta["cost"] + theta["RC"], S))
    }
  }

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
      method = method,
      ll_path = if (method == "em") c(-130, -125, -123.4) else NULL,
      em_diagnostics = if (method == "em") {
        list(
          convergence_criteria = list(
            ll_converged = TRUE,
            param_converged = FALSE,
            weight_converged = TRUE,
            aitken_converged = TRUE
          ),
          aitken_path = c(NA_real_, 0.3, 0.1)
        )
      } else {
        NULL
      },
      spec = spec,
      shared = list(),
      call = quote(ddcm_mixture(data = dt, formula = action ~ state_id | period)),
      obs_info_cache = NULL,
      util_fn = util_fn,
      P = .make_mock_P2(),
      S = 2L,
      K = 2L,
      beta = 0.9,
      action_levels = c("0", "1"),
      transition_model = NULL,
      posterior = structure(
        matrix(c(0.8, 0.2, 0.3, 0.7), nrow = 2L, byrow = TRUE),
        dimnames = list(c("id1", "id2"), c("type1", "type2"))
      ),
      indiv_ids = c("id1", "id2"),
      opts = bellman_opts(engine = "r")
    ),
    class = "ddcm_mixture"
  )
}

test_that("print.ddcm_mixture() prints theta and gamma sections and returns invisibly", {
  fit <- .make_mock_mixture_fit(with_gamma = TRUE)
  out <- capture.output(res <- print(fit))

  expect_true(any(grepl("ddcm_mixture", out, fixed = TRUE)))
  expect_true(any(grepl("transition parameters", out, fixed = TRUE)))
  expect_identical(res, fit)
})

test_that("summary.ddcm_mixture() works on synthetic MLE objects with unavailable vcov", {
  fit <- .make_mock_mixture_fit()
  s <- summary(fit)

  expect_s3_class(s, "summary.ddcm_mixture")
  expect_equal(nrow(s$coef_table), 4L)
  expect_true(all(is.na(s$coef_table$Std.Error)))
})

test_that("print.summary.ddcm_mixture() includes EM diagnostics and returns invisibly", {
  fit <- .make_mock_mixture_fit(method = "em")
  s <- summary(fit)
  out <- capture.output(res <- print(s))

  expect_true(any(grepl("EM path", out, fixed = TRUE)))
  expect_true(any(grepl("Aitken", out, fixed = TRUE)))
  expect_identical(res, s)
})

test_that("coef.ddcm_mixture() covers all, gamma-empty, and per-type branches", {
  fit <- .make_mock_mixture_fit()
  all_coef <- coef(fit, which = "all")

  expect_true(all(c("type1.cost", "type2.RC", "pi.type1", "pi.type2") %in% names(all_coef)))
  expect_length(coef(fit, which = "gamma"), 0L)
  expect_named(coef(fit, type = "type1"), c("cost", "RC"))
})

test_that("logLik.ddcm_mixture() and nobs.ddcm_mixture() use stored metadata", {
  fit <- .make_mock_mixture_fit()
  ll <- logLik(fit)

  expect_s3_class(ll, "logLik")
  expect_equal(attr(ll, "df"), fit$n_par)
  expect_equal(attr(ll, "nobs"), fit$n_obs)
  expect_equal(nobs(fit), fit$n_obs)
})

test_that("predict.ddcm_mixture(type='prob') returns row-stochastic probabilities", {
  fit <- .make_mock_mixture_fit()
  pr <- predict(fit, type = "prob")

  expect_equal(dim(pr), c(2L, 2L))
  expect_equal(unname(rowSums(pr)), c(1, 1), tolerance = 1e-8)
  expect_identical(rownames(pr), c("id1", "id2"))
})

test_that("predict.ddcm_mixture(type='prob') falls back to uniform CCPs on util failure", {
  fit <- .make_mock_mixture_fit(bad_util = TRUE)
  pr <- predict(fit, type = "prob")

  expect_equal(pr, matrix(0.5, nrow = 2L, ncol = 2L,
                          dimnames = list(c("id1", "id2"), c("0", "1"))))
})