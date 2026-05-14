library(ddcm)

fake_select_fit <- function(k, bic = NULL, aic = NULL, loglik = NULL, n_par = NULL) {
  structure(
    list(
      bic = if (is.null(bic)) 100 + k else bic,
      aic = if (is.null(aic))  90 + k else aic,
      loglik = if (is.null(loglik)) -(50 + k) else loglik,
      n_par = if (is.null(n_par)) 2L * k else n_par,
      n_types = k
    ),
    class = "ddcm_mixture"
  )
}

test_that("select_n_types() validates theta_init_1type", {
  expect_error(
    select_n_types(
      data = data.frame(y = 1),
      formula = y ~ y,
      util_fn = function(theta, S, K) matrix(0, S, K),
      theta_init_1type = "bad",
      beta = 0.9,
      max_types = 2L,
      verbose = FALSE
    ),
    class = "ddcm_error"
  )
})

test_that("select_n_types() builds perturbed starts and chooses lowest BIC sequentially", {
  seen_theta <- list()

  res <- testthat::with_mocked_bindings({
    select_n_types(
      data = data.frame(y = 1),
      formula = y ~ y,
      util_fn = function(theta, S, K) matrix(0, S, K),
      theta_init_1type = c(cost = -0.4, RC = -1.2),
      beta = 0.9,
      max_types = 3L,
      perturb_sd = 0.0,
      seed = 11L,
      verbose = FALSE
    )
  },
  ddcm_mixture = function(theta_init, n_types, ...) {
    seen_theta[[length(seen_theta) + 1L]] <<- theta_init
    fake_select_fit(n_types, bic = c(30, 10, 20)[[n_types]])
  },
  .package = "ddcm")

  expect_s3_class(res, "ddcm_type_selection")
  expect_equal(names(res$fits), c("K1", "K2", "K3"))
  expect_equal(res$best_n_types, 2L)
  expect_identical(res$best_fit, res$fits[[2L]])
  expect_equal(res$bic_table$bic, c(30, 10, 20))
  expect_length(seen_theta, 3L)
  expect_equal(length(seen_theta[[3L]]), 3L)
  expect_named(seen_theta[[2L]], c("type1", "type2"))
  expect_equal(seen_theta[[2L]][[2L]], c(cost = -0.4, RC = -1.2))
})

test_that("select_n_types() reports failed fits as NA and best_fit NULL when all fail", {
  out <- testthat::with_mocked_bindings({
    select_n_types(
      data = data.frame(y = 1),
      formula = y ~ y,
      util_fn = function(theta, S, K) matrix(0, S, K),
      theta_init_1type = c(cost = -0.4),
      beta = 0.9,
      max_types = 2L,
      verbose = TRUE
    )
  },
  ddcm_mixture = function(...) stop_ddcm("boom"),
  .package = "ddcm")

  expect_true(all(is.na(out$bic_table$bic)))
  expect_true(is.na(out$best_n_types))
  expect_null(out$best_fit)
  expect_true(all(vapply(out$fits, is.null, logical(1L))))
})

test_that("print.ddcm_type_selection() handles both best-fit and all-failed cases", {
  obj_ok <- structure(
    list(
      fits = list(K1 = fake_select_fit(1L)),
      bic_table = data.frame(n_types = 1L, loglik = -10, n_par = 2L, bic = 20, aic = 18),
      best_n_types = 1L,
      best_fit = fake_select_fit(1L)
    ),
    class = "ddcm_type_selection"
  )
  obj_fail <- structure(
    list(
      fits = list(K1 = NULL),
      bic_table = data.frame(n_types = 1L, loglik = NA_real_, n_par = NA_integer_, bic = NA_real_, aic = NA_real_),
      best_n_types = NA_integer_,
      best_fit = NULL
    ),
    class = "ddcm_type_selection"
  )

  out_ok <- capture.output(res_ok <- print(obj_ok))
  out_fail <- capture.output(res_fail <- print(obj_fail))

  expect_match(out_ok[1L], "ddcm_type_selection")
  expect_true(any(grepl("Best K : 1 types", out_ok, fixed = TRUE)))
  expect_true(any(grepl("Best K : NA", out_fail, fixed = TRUE)))
  expect_identical(res_ok, obj_ok)
  expect_identical(res_fail, obj_fail)
})