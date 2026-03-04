test_that("stop_ddcm() throws a condition with the right classes", {
  err <- tryCatch(
    ddcm:::stop_ddcm("something went wrong"),
    error = function(e) e
  )
  expect_s3_class(err, "ddcm_error")
  expect_s3_class(err, "error")
  expect_match(err$message, "something went wrong")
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
  expect_equal(ddcm:::check_algorithm("mpec"), "mpec")
})

test_that("check_algorithm() errors on invalid algorithm name", {
  expect_error(ddcm:::check_algorithm("em"),    class = "ddcm_error")
  expect_error(ddcm:::check_algorithm(""),      class = "ddcm_error")
  expect_error(ddcm:::check_algorithm("nfxp2"), class = "ddcm_error")
})
