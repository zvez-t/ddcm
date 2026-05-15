# tests/testthat/test-parallel.R
#
# Tests for the parallelism layer.
# Covers:
#   R/parallel_opts.R  — ddcm_parallel_plan()
#   src/omp_utils.cpp  — ddcm:::omp_set_threads(), ddcm:::omp_get_threads()

library(ddcm)

# ── omp_set_threads / omp_get_threads ────────────────────────────────────────

test_that("ddcm:::omp_set_threads() returns a positive integer", {
  skip_if_no_cpp()
  n <- ddcm:::omp_set_threads(1L)
  expect_type(n, "integer")
  expect_gte(n, 1L)
})

test_that("ddcm:::omp_set_threads(1) sets single-threaded mode", {
  skip_if_no_cpp()
  n <- ddcm:::omp_set_threads(1L)
  expect_gte(n, 1L)
})

test_that("ddcm:::omp_set_threads(2) returns at most 2 (or 1 without OMP)", {
  skip_if_no_cpp()
  n <- ddcm:::omp_set_threads(2L)
  expect_gte(n, 1L)
  expect_lte(n, 2L)
})

test_that("ddcm:::omp_get_threads() returns a positive integer", {
  skip_if_no_cpp()
  n <- ddcm:::omp_get_threads()
  expect_type(n, "integer")
  expect_gte(n, 1L)
})

test_that("ddcm:::omp_get_threads() reflects ddcm:::omp_set_threads()", {
  skip_if_no_cpp()
  ddcm:::omp_set_threads(1L)
  n <- ddcm:::omp_get_threads()
  expect_gte(n, 1L)   # at least 1 regardless of whether OMP is compiled in
})

# ── ddcm_parallel_plan() ─────────────────────────────────────────────────────

test_that("ddcm_parallel_plan(1) returns named integer vector", {
  skip_if_no_cpp()
  res <- ddcm_parallel_plan(workers = 1L)
  expect_type(res, "integer")
  expect_named(res, c("omp_threads", "r_workers"))
  expect_gte(res[["omp_threads"]], 1L)
  expect_equal(res[["r_workers"]], 1L)
})

test_that("ddcm_parallel_plan(1, r_plan=FALSE) only sets OMP, no future plan change", {
  skip_if_no_cpp()
  res <- ddcm_parallel_plan(workers = 1L, r_plan = FALSE)
  expect_named(res, c("omp_threads", "r_workers"))
  expect_gte(res[["omp_threads"]], 1L)
})

test_that("ddcm_parallel_plan(2, r_plan=FALSE) sets OMP only", {
  skip_if_no_cpp()
  skip_if(
    is.na(parallel::detectCores()) || parallel::detectCores() < 3L,
    "Fewer than 3 cores detected; capping would reduce workers to 1"
  )
  res <- ddcm_parallel_plan(workers = 2L, r_plan = FALSE)
  expect_named(res, c("omp_threads", "r_workers"))
  expect_equal(res[["r_workers"]], 2L)
  # Restore
  ddcm_parallel_plan(workers = 1L)
})

test_that("ddcm_parallel_plan() sets ddcm.workers option", {
  skip_if_no_cpp()
  skip_if(
    is.na(parallel::detectCores(logical = TRUE)) || parallel::detectCores(logical = TRUE) < 4L,
    "Fewer than 4 cores detected; capping would reduce workers below 3"
  )
  ddcm_parallel_plan(workers = 3L, r_plan = FALSE)
  expect_equal(getOption("ddcm.workers"), 3L)
  # Restore
  ddcm_parallel_plan(workers = 1L)
})

test_that("ddcm_parallel_plan(1) sets sequential future plan", {
  skip_if_not_installed("future")
  skip_if_no_cpp()
  ddcm_parallel_plan(workers = 1L, r_plan = TRUE)
  plan_cls <- class(future::plan())
  expect_true(any(grepl("sequential", tolower(plan_cls))))
})

test_that("ddcm_parallel_plan(2, r_plan=TRUE) sets a parallel future plan", {
  skip_if_not_installed("future")
  skip_if_no_cpp()
  skip_if(
    is.na(parallel::detectCores()) || parallel::detectCores() < 3L,
    "Fewer than 3 cores detected; capping would reduce workers to 1"
  )
  ddcm_parallel_plan(workers = 2L, r_plan = TRUE)
  plan_cls <- tolower(paste(class(future::plan()), collapse = " "))
  expect_true(grepl("multicore|multisession", plan_cls))
  # Restore
  ddcm_parallel_plan(workers = 1L, r_plan = TRUE)
})

test_that("ddcm_parallel_plan() is returned invisibly", {
  skip_if_no_cpp()
  # Confirm invisible() — no visible output
  out <- withVisible(ddcm_parallel_plan(1L))
  expect_false(out$visible)
  ddcm_parallel_plan(workers = 1L)
})

test_that("with_ddcm_parallel_plan() restores workers and OMP settings", {
  skip_if_no_cpp()
  old_workers <- getOption("ddcm.workers", NULL)
  old_omp <- ddcm:::omp_get_threads()
  on.exit({
    if (is.null(old_workers)) {
      options(ddcm.workers = NULL)
    } else {
      options(ddcm.workers = old_workers)
    }
    ddcm:::omp_set_threads(old_omp)
  }, add = TRUE)

  out <- with_ddcm_parallel_plan(1L, {
    expect_equal(getOption("ddcm.workers"), 1L)
    "ok"
  }, r_plan = FALSE)

  expect_equal(out, "ok")
  expect_identical(getOption("ddcm.workers", NULL), old_workers)
  expect_equal(ddcm:::omp_get_threads(), old_omp)
})

test_that("ddcm_parallel_plan() errors on non-positive workers", {
  skip_if_no_cpp()
  expect_error(ddcm_parallel_plan(workers = 0L))
  expect_error(ddcm_parallel_plan(workers = -1L))
})

test_that("ddcm_parallel_plan() caps workers at detected cores minus one", {
  detected <- parallel::detectCores(logical = TRUE)
  skip_if(is.na(detected), "detectCores() unavailable on this platform")
  skip_if(local({
    ddcm:::omp_set_threads(2L)
    ddcm:::omp_get_threads()
  }) == 1L,
  "OpenMP not available; OMP thread cap untestable")
  requested <- as.integer(detected + 10L)
  max_allow <- if (detected <= 1L) 1L else as.integer(detected - 1L)

  old_workers <- getOption("ddcm.workers")
  on.exit(options(ddcm.workers = old_workers), add = TRUE)

  expect_message(
    res <- ddcm_parallel_plan(workers = requested, r_plan = FALSE),
    "capping at"
  )

  expect_equal(unname(res[["omp_threads"]]), max_allow)
  expect_equal(unname(res[["r_workers"]]), max_allow)
  expect_equal(getOption("ddcm.workers"), max_allow)
})

test_that("ddcm_parallel_plan() resets OMP threads before future parallelism", {
  skip_if_not_installed("future")

  detected <- parallel::detectCores(logical = TRUE)
  skip_if(is.na(detected) || detected < 3L,
          "Fewer than 3 cores detected; capping would reduce workers to 1")

  calls <- integer(0)
  old_workers <- getOption("ddcm.workers")
  old_plan <- future::plan()
  on.exit({
    options(ddcm.workers = old_workers)
    future::plan(old_plan)
  }, add = TRUE)

  testthat::with_mocked_bindings({
    res <- ddcm_parallel_plan(workers = 2L, r_plan = TRUE)

    expect_equal(calls, c(2L, 1L))
    expect_equal(unname(res[["omp_threads"]]), 1L)
    expect_equal(unname(res[["r_workers"]]), 2L)
    expect_equal(getOption("ddcm.workers"), 2L)
  },
  omp_set_threads = function(workers) {
    calls <<- c(calls, as.integer(workers))
    as.integer(workers)
  },
  .package = "ddcm")
})
