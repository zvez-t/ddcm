# Tests for bellman_opts() S3 config object (R0a)

library(Matrix)

# ── Shared fixtures ───────────────────────────────────────────────────────────

make_P2_opts <- function() {
  P0 <- Matrix::sparseMatrix(
    i = c(1L, 2L), j = c(1L, 2L), x = c(1.0, 1.0), dims = c(2L, 2L)
  )
  P1 <- Matrix::sparseMatrix(
    i = c(1L, 2L), j = c(2L, 1L), x = c(1.0, 1.0), dims = c(2L, 2L)
  )
  structure(
    list("0" = P0, "1" = P1),
    class         = c("ddcm_transitions", "list"),
    n_states      = 2L,
    n_actions     = 2L,
    action_levels = c(0L, 1L)
  )
}

make_util2_opts <- function() matrix(c(0, 0, -1, -1), nrow = 2L, ncol = 2L)

# ── Constructor ───────────────────────────────────────────────────────────────

test_that("bellman_opts() returns an object with class 'bellman_opts'", {
  o <- bellman_opts()
  expect_s3_class(o, "bellman_opts")
})

test_that("bellman_opts() default values are correct", {
  o <- bellman_opts()
  expect_equal(o$tol,        1e-10)
  expect_equal(o$max_iter,   10000L)
  expect_equal(o$inner_algo, "auto")
  expect_equal(o$engine,     "auto")
  expect_equal(o$error_dist, "ev1")
  expect_equal(o$m,          5L)
  expect_equal(o$k_eval,     20L)
  expect_equal(o$omega,      1.5)
  expect_equal(o$frac,       0.3)
  expect_equal(o$seed,       42L)
  expect_null(o$n_coarse)
  expect_null(o$coarse_tol)
})

test_that("bellman_opts() accepts custom values", {
  o <- bellman_opts(tol = 1e-6, max_iter = 500L, inner_algo = "howard",
                    engine = "r", error_dist = "normal", m = 3L)
  expect_equal(o$tol,        1e-6)
  expect_equal(o$max_iter,   500L)
  expect_equal(o$inner_algo, "howard")
  expect_equal(o$engine,     "r")
  expect_equal(o$error_dist, "normal")
  expect_equal(o$m,          3L)
})

# ── Validation ────────────────────────────────────────────────────────────────

test_that("bellman_opts() rejects non-positive tol", {
  expect_error(bellman_opts(tol = 0),   class = "ddcm_error")
  expect_error(bellman_opts(tol = -1),  class = "ddcm_error")
})

test_that("bellman_opts() rejects max_iter < 1", {
  expect_error(bellman_opts(max_iter = 0),  class = "ddcm_error")
  expect_error(bellman_opts(max_iter = -5), class = "ddcm_error")
})

test_that("bellman_opts() rejects omega outside (0, 2)", {
  expect_error(bellman_opts(omega = 0),   class = "ddcm_error")
  expect_error(bellman_opts(omega = 2),   class = "ddcm_error")
  expect_error(bellman_opts(omega = 2.5), class = "ddcm_error")
})

test_that("bellman_opts() rejects frac outside (0, 1]", {
  expect_error(bellman_opts(frac = 0),   class = "ddcm_error")
  expect_error(bellman_opts(frac = 1.5), class = "ddcm_error")
  # frac = 1 is valid ("use full grid")
  expect_no_error(bellman_opts(frac = 1))
})

test_that("bellman_opts() rejects invalid inner_algo", {
  expect_error(bellman_opts(inner_algo = "bogus"))
})

test_that("bellman_opts() rejects invalid engine", {
  expect_error(bellman_opts(engine = "fortran"))
})

# ── is_bellman_opts() ─────────────────────────────────────────────────────────

test_that("is_bellman_opts() returns TRUE for valid opts", {
  expect_true(is_bellman_opts(bellman_opts()))
})

test_that("is_bellman_opts() returns FALSE for non-opts objects", {
  expect_false(is_bellman_opts(list(tol = 1e-10)))
  expect_false(is_bellman_opts(NULL))
  expect_false(is_bellman_opts(42))
})

# ── print.bellman_opts() ──────────────────────────────────────────────────────

test_that("print.bellman_opts() produces output without error", {
  expect_output(print(bellman_opts()), "bellman_opts")
})

test_that("print.bellman_opts() includes optional fields when present", {
  opts <- bellman_opts(n_coarse = 4L, coarse_tol = 1e-6)
  out <- capture.output(res <- print(opts))
  expect_true(any(grepl("n_coarse", out, fixed = TRUE)))
  expect_true(any(grepl("coarse_tol", out, fixed = TRUE)))
  expect_identical(res, opts)
})

test_that("print.bellman_opts() formats structured error_dist objects", {
  opts <- bellman_opts(error_dist = make_error_dist("gev", lambda = 0.8))
  out <- capture.output(print(opts))
  expect_true(any(grepl("<gev>", out, fixed = TRUE)))
})

test_that("bellman_opts() validates n_coarse and coarse_tol", {
  expect_error(bellman_opts(n_coarse = 1L), class = "ddcm_error")
  expect_error(bellman_opts(coarse_tol = 0), class = "ddcm_error")
})

# ── Integration: bellman_operator accepts opts ────────────────────────────────

test_that("bellman_operator() with opts gives same result as individual params", {
  P    <- make_P2_opts()
  util <- make_util2_opts()
  beta <- 0.9

  o    <- bellman_opts(tol = 1e-8, max_iter = 5000L, inner_algo = "vfi", engine = "r")

  bel_opts <- bellman_operator(util, P, beta, opts = o)
  bel_ind  <- bellman_operator(util, P, beta,
                               tol = 1e-8, max_iter = 5000L,
                               inner_algo = "vfi", engine = "r")

  expect_equal(bel_opts$V,   bel_ind$V,   tolerance = 1e-10)
  expect_equal(bel_opts$ccp, bel_ind$ccp, tolerance = 1e-10)
})

test_that("individual params take precedence over opts in bellman_operator()", {
  P    <- make_P2_opts()
  util <- make_util2_opts()
  beta <- 0.9

  # opts says engine = "r", but caller overrides with engine = "auto"
  o   <- bellman_opts(engine = "r", tol = 1e-8)
  bel <- bellman_operator(util, P, beta, opts = o, engine = "auto")
  expect_true(is.list(bel))
  expect_true(!is.null(bel$V))
  expect_true(!is.null(bel$ccp))
})

# ── ddcm stores opts on the fitted object ─────────────────────────────────────

test_that("fitted ddcm object stores opts with correct values", {
  set.seed(1L)
  n <- 60L

  dt <- data.frame(
    id       = rep(1:10, each = n %/% 10),
    period   = rep(1:(n %/% 10), times = 10),
    state_id = sample(1:2, n, replace = TRUE),
    choice   = sample(c("0", "1"), n, replace = TRUE),
    stringsAsFactors = FALSE
  )

  util_fn <- function(theta, S, K) {
    matrix(c(0, 0, theta[1], theta[1]), S, K)
  }

  fit <- tryCatch(
    ddcm(data         = dt,
         formula      = choice ~ state_id | period,
         util_fn      = util_fn,
         theta_init   = c(cost = -1),
         beta         = 0.9,
         id_var       = "id",
         bellman_tol  = 1e-8,
         bellman_iter = 2000L,
         engine       = "r"),
    error = function(e) NULL
  )

  expect_false(is.null(fit), info = "ddcm() failed unexpectedly")
  expect_true(is_bellman_opts(fit$opts))
  expect_equal(fit$opts$tol,      1e-8)
  expect_equal(fit$opts$max_iter, 2000L)
  expect_equal(fit$opts$engine,   "r")
})
