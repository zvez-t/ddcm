library(ddcm)

test_that("em_iterate() validates weights_init and min_weight", {
  ll <- matrix(c(0, -1, -1, 0), nrow = 2L, byrow = TRUE)

  expect_error(em_iterate(ll, weights_init = c(1, 1, 1)), class = "ddcm_error")
  expect_error(em_iterate(ll, weights_init = c(-1, 2)), class = "ddcm_error")
  expect_error(em_iterate(ll, min_weight = -1), class = "ddcm_error")
})

test_that("em_iterate() normalises custom starting weights and prints invisibly", {
  ll <- rbind(
    c(0, -4),
    c(0, -4),
    c(-4, 0),
    c(-4, 0)
  )

  fit <- em_iterate(ll, weights_init = c(8, 2), tol = 1e-10)
  expect_s3_class(fit, "ddcm_em_types")
  expect_equal(sum(fit$weights), 1, tolerance = 1e-10)
  expect_true(all(fit$weights > 0))

  out <- capture.output(res <- print(fit))
  expect_match(out[1L], "ddcm_em_types")
  expect_identical(res, fit)
})