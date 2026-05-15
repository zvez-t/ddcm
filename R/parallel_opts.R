# R/parallel_opts.R — Parallelism Layer
#
# Provides ddcm_parallel_plan(): a single call to configure both
# OpenMP C++-level threading and R-level future.apply concurrency.

#' Configure parallel execution for ddcm
#'
#' Sets the number of worker threads used by `ddcm` at two levels:
#'
#' \describe{
#'   \item{C++ / OpenMP}{Controls row-parallel Bellman operators
#'     (`emax_ev1_inplace`, `softmax_rows_inplace`, `policy_utility`,
#'     `policy_eval_step`), the Monte Carlo Emax functions
#'     (`emax_mc_cpp`, `emax_normal_cpp`, `ccp_normal_cpp`), and the
#'     HMM panel log-likelihood (`hmm_panel_loglik_cpp`).}
#'   \item{R / future.apply}{Controls type loops in the finite-mixture EM
#'     (`ddcm_mixture()`), iteration loops in `monte_carlo_study()`,
#'     simulation budget in `sbi_simulate()`, and agent loops in
#'     `npl_game()`.}
#' }
#'
#' The default everywhere is `workers = 1L` (single-threaded), which is
#' fully CRAN-compatible and reproducible on all platforms.
#'
#' @section Thread safety:
#' C++ parallel regions use `#pragma omp parallel for` with `#ifdef _OPENMP`
#' guards; on platforms without OpenMP the regions execute serially and the
#' function returns `1L` invisibly.  R-level parallelism uses
#' `future.apply::future_lapply()` with `future::multisession` (or whatever
#' plan the user has already configured via `future::plan()`).
#'
#' @param workers Positive integer.  Number of parallel workers.
#'   `1L` restores single-threaded execution (CRAN-safe default).
#'   The value is silently capped at `detectCores() - 1` to keep at least
#'   one core free for the OS and other processes.
#' @param r_plan Logical.  If `TRUE` (default) and `workers > 1L`, call
#'   `future::plan("multisession", workers = workers)` so that
#'   `future_lapply()` calls use forked/async processes.  Set to `FALSE`
#'   to manage the `future` plan yourself (e.g. when using a cluster or
#'   when `future::plan()` has already been set).
#'
#' @return Invisibly returns a named integer vector
#'   `c(omp_threads = <n>, r_workers = <n>)` reporting the active settings
#'   after the call.
#'
#' @examples
#' # Restore single-threaded default
#' ddcm_parallel_plan(workers = 1L, r_plan = FALSE)
#'
#' @seealso [omp_set_threads()], [omp_get_threads()]
#' @export
ddcm_parallel_plan <- function(workers = 1L, r_plan = TRUE) {
  workers <- check_positive_integer(workers, "workers")

  # Never use all available cores — keep at least one free for the OS/user.
  detected  <- parallel::detectCores(logical = TRUE)
  max_allow <- if (is.na(detected) || detected <= 1L) 1L else detected - 1L
  if (workers > max_allow) {
    message(
      "[ddcm] ddcm_parallel_plan: requested workers = ", workers,
      " but capping at ", max_allow,
      " (detected cores: ", if (is.na(detected)) "unknown" else detected, ")."
    )
    workers <- max_allow
  }

  # ── C++ level (OpenMP) ────────────────────────────────────────────────────
  omp_n <- omp_set_threads(workers)

  # ── R level (future.apply) ────────────────────────────────────────────────
  options("ddcm.workers" = workers)

  if (isTRUE(r_plan) && workers > 1L) {
    if (!requireNamespace("future", quietly = TRUE)) {
      message(
        "[ddcm] Package 'future' is not installed; R-level parallel loops ",
        "will run sequentially.  Install future + future.apply to enable them."
      )
    } else {
      # multicore (fork-based) is available on Linux/macOS and has near-zero
      # startup overhead — critical for tasks that take less than a few seconds.
      # Fall back to multisession on Windows where forking is unavailable.
      use_multicore <- isTRUE(.Platform$OS.type == "unix") &&
                       !isTRUE(getOption("future.fork.enable") == FALSE) &&
                       utils::packageVersion("future") >= "1.20.0"
      # Fork + active OMP threads = deadlock risk.  Reset OMP to 1 thread
      # before forking so child processes run Bellman loops serially.
      # R-level workers provide the parallelism in this configuration.
      omp_n <- omp_set_threads(1L)
      if (use_multicore) {
        future::plan("multicore", workers = workers)
      } else {
        future::plan("multisession", workers = workers)
      }
    }
  } else if (isTRUE(r_plan) && workers == 1L) {
    if (requireNamespace("future", quietly = TRUE)) {
      future::plan("sequential")
    }
  }

  invisible(c(omp_threads = omp_n, r_workers = workers))
}

#' Temporarily configure parallel execution for ddcm
#'
#' Evaluates `expr` with the same settings applied by [ddcm_parallel_plan()],
#' then restores the previous `ddcm.workers` option, OpenMP thread count, and
#' `future` plan on exit.
#'
#' @inheritParams ddcm_parallel_plan
#' @param expr Expression to evaluate under the temporary parallel plan.
#'
#' @return The value of `expr`.
#'
#' @examples
#' with_ddcm_parallel_plan(1L, {
#'   getOption("ddcm.workers")
#' })
#'
#' @export
with_ddcm_parallel_plan <- function(workers = 1L, expr, r_plan = TRUE) {
  old_workers <- getOption("ddcm.workers", NULL)
  old_omp <- tryCatch(omp_get_threads(), error = function(e) NA_integer_)
  old_plan <- if (isTRUE(r_plan) && requireNamespace("future", quietly = TRUE)) {
    future::plan()
  } else {
    NULL
  }

  on.exit({
    if (!is.na(old_omp)) {
      try(omp_set_threads(old_omp), silent = TRUE)
    }
    if (is.null(old_workers)) {
      options(ddcm.workers = NULL)
    } else {
      options(ddcm.workers = old_workers)
    }
    if (!is.null(old_plan) && requireNamespace("future", quietly = TRUE)) {
      try(future::plan(old_plan), silent = TRUE)
    }
  }, add = TRUE)

  ddcm_parallel_plan(workers = workers, r_plan = r_plan)
  force(expr)
}
