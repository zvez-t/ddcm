test_that("stop_ddcm() throws a condition with the right classes", {
  err <- tryCatch(
    ddcm:::stop_ddcm("something went wrong"),
    error = function(e) e
  )
  expect_s3_class(err, "ddcm_error")
  expect_s3_class(err, "error")
  expect_match(err$message, "something went wrong")
})

test_that("stop_ddcm() pastes positional message parts and preserves fields", {
  call_obj <- quote(ddcm(x = 1))
  err <- tryCatch(
    ddcm:::stop_ddcm("part one ", "part two", call = call_obj, code = "E_TEST"),
    error = function(e) e
  )
  expect_match(err$message, "part one part two", fixed = TRUE)
  expect_identical(err$call, call_obj)
  expect_identical(err$code, "E_TEST")
})

# ── check_formula() ──────────────────────────────────────────────────────────

test_that("check_formula() accepts a standard DDC formula", {
  out <- ddcm:::check_formula(choice ~ x1 + x2)
  expect_equal(out$choice, "choice")
  expect_equal(out$state_vars, c("x1", "x2"))
  expect_null(out$time_var)
})

test_that("check_formula() parses an optional time variable after '|'", {
  out <- ddcm:::check_formula(choice ~ x1 + x2 | t)
  expect_equal(out$choice, "choice")
  expect_equal(out$state_vars, c("x1", "x2"))
  expect_equal(out$time_var, "t")
})

test_that("check_formula() errors on non-formula input", {
  expect_error(ddcm:::check_formula("choice ~ x"), class = "ddcm_error")
  expect_error(ddcm:::check_formula(NULL),          class = "ddcm_error")
})

test_that("check_formula() errors when LHS is missing", {
  expect_error(ddcm:::check_formula(~ x1 + x2), class = "ddcm_error")
})

test_that("check_formula() errors when RHS has no state variables", {
  # ~ 1 is syntactically valid but has no real state var
  expect_error(
    ddcm:::check_formula(choice ~ 0),
    class = "ddcm_error"
  )
})

# ── check_data() ─────────────────────────────────────────────────────────────

test_that("check_data() accepts a data.frame and returns a data.table", {
  df  <- data.frame(x = 1:3, y = 4:6)
  out <- ddcm:::check_data(df, required = c("x", "y"))
  expect_true(data.table::is.data.table(out))
  expect_equal(nrow(out), 3L)
})

test_that("check_data() accepts a data.table directly", {
  dt  <- data.table::data.table(a = 1:5)
  out <- ddcm:::check_data(dt, required = "a")
  expect_true(data.table::is.data.table(out))
  data.table::set(out, j = "a", value = out$a + 1L)
  expect_equal(dt$a, 1:5)
})

test_that("discretize() does not mutate caller-owned data.table input", {
  dt <- data.table::data.table(x = 1:5)
  out <- ddcm::discretize(dt, cols = "x", breaks = list(x = 2L))
  expect_true("x_bin" %in% names(out))
  expect_false("x_bin" %in% names(dt))
})

test_that("check_data() errors on missing required columns", {
  df <- data.frame(x = 1:3)
  expect_error(ddcm:::check_data(df, required = c("x", "y")), class = "ddcm_error")
})

test_that("check_data() errors on non-data.frame input", {
  expect_error(ddcm:::check_data(list(x = 1)), class = "ddcm_error")
  expect_error(ddcm:::check_data(matrix(1:4, 2)), class = "ddcm_error")
})

test_that("check_data() errors on zero-row data", {
  expect_error(
    ddcm:::check_data(data.frame(x = integer(0))),
    class = "ddcm_error"
  )
})

# ── check_discount() ─────────────────────────────────────────────────────────

test_that("check_discount() accepts valid beta values", {
  expect_equal(ddcm:::check_discount(0),    0)
  expect_equal(ddcm:::check_discount(0.95), 0.95)
  expect_equal(ddcm:::check_discount(0.999), 0.999)
})

test_that("check_discount() errors on beta >= 1", {
  expect_error(ddcm:::check_discount(1),    class = "ddcm_error")
  expect_error(ddcm:::check_discount(1.1),  class = "ddcm_error")
})

test_that("check_discount() errors on beta < 0", {
  expect_error(ddcm:::check_discount(-0.1), class = "ddcm_error")
})

test_that("check_discount() errors on non-scalar or non-numeric", {
  expect_error(ddcm:::check_discount(c(0.9, 0.8)), class = "ddcm_error")
  expect_error(ddcm:::check_discount("0.9"),        class = "ddcm_error")
  expect_error(ddcm:::check_discount(NA_real_),     class = "ddcm_error")
})

# ── check_horizon() ──────────────────────────────────────────────────────────

test_that("check_horizon() accepts 'infinite'", {
  expect_equal(ddcm:::check_horizon("infinite"), "infinite")
})

test_that("check_horizon() accepts a positive integer", {
  expect_equal(ddcm:::check_horizon(10L), 10L)
  expect_equal(ddcm:::check_horizon(1),   1L)
})

test_that("check_horizon() errors on zero or negative integers", {
  expect_error(ddcm:::check_horizon(0L),  class = "ddcm_error")
  expect_error(ddcm:::check_horizon(-5L), class = "ddcm_error")
})

test_that("check_horizon() errors on non-numeric, non-'infinite' input", {
  expect_error(ddcm:::check_horizon("finite"), class = "ddcm_error")
  expect_error(ddcm:::check_horizon(TRUE),     class = "ddcm_error")
})

# ── check_positive_integer() ─────────────────────────────────────────────────

test_that("check_positive_integer() accepts valid values", {
  expect_equal(ddcm:::check_positive_integer(1L),  1L)
  expect_equal(ddcm:::check_positive_integer(100), 100L)
})

test_that("check_positive_integer() errors on 0, negatives, non-integers, vectors", {
  expect_error(ddcm:::check_positive_integer(0),        class = "ddcm_error")
  expect_error(ddcm:::check_positive_integer(-1L),      class = "ddcm_error")
  expect_error(ddcm:::check_positive_integer(1.5),      class = "ddcm_error")
  expect_error(ddcm:::check_positive_integer(c(1L, 2L)), class = "ddcm_error")
  expect_error(ddcm:::check_positive_integer(NA_integer_), class = "ddcm_error")
})

# ── check_algorithm() ────────────────────────────────────────────────────────

test_that("check_algorithm() accepts valid names (case-insensitive)", {
  expect_equal(ddcm:::check_algorithm("auto"), "auto")
  expect_equal(ddcm:::check_algorithm("NFXP"), "nfxp")
  expect_equal(ddcm:::check_algorithm("CCP"),  "ccp")
})

test_that("check_algorithm() errors on invalid algorithm name", {
  expect_error(ddcm:::check_algorithm("em"),    class = "ddcm_error")
  expect_error(ddcm:::check_algorithm(""),      class = "ddcm_error")
  expect_error(ddcm:::check_algorithm("nfxp2"), class = "ddcm_error")
})

test_that(".softmax_rows() returns row-stochastic probabilities", {
  v <- matrix(c(0, 0, 2, -2), nrow = 2L, byrow = TRUE)
  p <- ddcm:::.softmax_rows(v)
  expect_equal(rowSums(p), c(1, 1), tolerance = 1e-12)
  expect_equal(p[1, ], c(0.5, 0.5), tolerance = 1e-12)
})

test_that(".as_dense_P() handles zero rows with explicit policies", {
  P <- list(Matrix::Matrix(matrix(c(1, 0, 0, 0), 2L, 2L), sparse = TRUE))
  dense <- ddcm:::.as_dense_P(P)
  expect_equal(dense[[1L]][2L, ], c(0.5, 0.5))

  kept <- ddcm:::.as_dense_P(P, zero = "keep")
  expect_equal(kept[[1L]][2L, ], c(0, 0))

  expect_error(ddcm:::.as_dense_P(P, zero = "error"), class = "ddcm_error")
})

test_that(".ddcm_seed_guard() restores caller RNG state", {
  set.seed(123)
  before <- .Random.seed
  restore <- ddcm:::.ddcm_seed_guard(999)
  stats::runif(5)
  restore()
  expect_identical(.Random.seed, before)
})

test_that(".safe_log() floors zeros at machine epsilon", {
  vals <- ddcm:::.safe_log(c(1, 0, 0.5))
  expect_equal(vals[1L], 0)
  expect_equal(vals[2L], log(.Machine$double.eps))
  expect_true(is.finite(vals[3L]))
})

test_that(".invert_hessian_robust() returns pseudoinverse with NA on degenerate directions", {
  H <- matrix(c(1, 0, 0, 0), 2L, 2L)
  expect_warning(ddcm:::.invert_hessian_robust(H, c("alpha", "beta")), regexp = "near-singular")
  vc <- suppressWarnings(ddcm:::.invert_hessian_robust(H, c("alpha", "beta")))
  expect_true(is.finite(vc[1L, 1L]))
  expect_true(all(is.na(vc[2L, ])))
  expect_true(all(is.na(vc[, 2L])))
})
