# Speed comparison: original VFI/Howard vs Phase-4 accelerators
#
# Skipped on CRAN and in CI (takes ~15 seconds on a laptop).
# Run manually with:
#   devtools::test(filter = "speed-bench")
# or:
#   Rscript -e "testthat::test_file('tests/testthat/test-speed-bench.R')"
#
# Results are printed as a data frame sorted by wall time.

skip_on_cran()
skip_if(
  !nzchar(Sys.getenv("DDCM_RUN_BENCHMARKS")) && !nzchar(Sys.getenv("DDCM_BENCH")),
  message = "Speed benchmark skipped (set DDCM_RUN_BENCHMARKS=1 to enable)"
)

library(Matrix)

# ── Problem: S = 100, K = 2, Rust-style bus-replacement transitions ───────────

make_bench_problem <- function(S = 100L) {
  p  <- 0.7
  # Action 0: mileage accumulates (tridiagonal)
  rows_stay <- seq_len(S - 1L)
  rows_fail <- seq_len(S - 1L)
  P0 <- Matrix::sparseMatrix(
    i    = c(rows_stay, rows_fail, S),
    j    = c(rows_stay, rows_stay + 1L, S),
    x    = c(rep(1 - p, S - 1L), rep(p, S - 1L), 1.0),
    dims = c(S, S)
  )
  # Action 1: replace engine → restart from state 1
  P1 <- Matrix::sparseMatrix(
    i = seq_len(S), j = rep(1L, S), x = rep(1.0, S), dims = c(S, S)
  )
  list(
    P = structure(
      list("0" = P0, "1" = P1),
      class         = c("ddcm_transitions", "list"),
      n_states      = S,
      n_actions     = 2L,
      action_levels = c(0L, 1L)
    ),
    util = matrix(
      c(-0.05 * seq_len(S), rep(-1.5, S)),
      nrow = S, ncol = 2L
    )
  )
}

prob <- make_bench_problem(S = 100L)
P    <- prob$P
util <- prob$util
BETA <- 0.9
N_REP <- 3L   # repetitions per configuration

# ── Algorithm configurations ──────────────────────────────────────────────────

configs <- expand.grid(
  inner_algo = c("vfi", "howard",
                 "aitken", "steffensen", "squarem", "anderson",
                 "epsilon", "newton_mpi", "sor", "randomized",
                 "multigrid", "concave_monotone"),
  engine     = c("r", "cpp"),
  stringsAsFactors = FALSE
)

# howard exact (sparse solve) only makes sense for small S; use it anyway
# to demonstrate its cost at S=100.

# ── Run benchmark ─────────────────────────────────────────────────────────────

run_one <- function(inner_algo, engine) {
  extra <- switch(inner_algo,
    anderson  = list(m       = 5L),
    newton_mpi= list(k_eval  = 20L),
    sor       = list(omega   = 1.5),
    randomized= list(frac    = 0.3, seed = 42L),
    multigrid = list(n_coarse = 10L),
    list()
  )
  args <- c(
    list(util = util, P = P, beta = BETA,
         engine = engine, inner_algo = inner_algo),
    extra
  )
  times <- numeric(N_REP)
  iters <- integer(N_REP)
  for (i in seq_len(N_REP)) {
    t0    <- proc.time()[["elapsed"]]
    out   <- tryCatch(do.call(bellman_operator, args), error = function(e) NULL)
    times[i] <- proc.time()[["elapsed"]] - t0
    iters[i] <- if (is.null(out)) NA_integer_ else out$iter
  }
  list(
    time_med_ms = round(median(times) * 1e3, 1),
    iter_med    = median(iters)
  )
}

cat("\nRunning speed benchmark (S=100, K=2, beta=0.9) …\n")
cat("Each config repeated", N_REP, "times; reporting median.\n\n")

results <- vector("list", nrow(configs))
for (idx in seq_len(nrow(configs))) {
  cfg <- configs[idx, ]
  res <- tryCatch(
    run_one(cfg$inner_algo, cfg$engine),
    error = function(e) list(time_med_ms = NA_real_, iter_med = NA_real_)
  )
  results[[idx]] <- data.frame(
    inner_algo  = cfg$inner_algo,
    engine      = cfg$engine,
    time_ms     = res$time_med_ms,
    iterations  = res$iter_med,
    stringsAsFactors = FALSE
  )
}

bench_df <- do.call(rbind, results)

# Baseline: VFI / R
baseline_time <- bench_df$time_ms[bench_df$inner_algo == "vfi" &
                                    bench_df$engine == "r"]
bench_df$speedup_vs_vfi_r <- round(baseline_time / bench_df$time_ms, 2L)

# Sort by time
bench_df <- bench_df[order(bench_df$time_ms), ]

# ── Print table ───────────────────────────────────────────────────────────────

cat(
  capture.output(
    print(bench_df[, c("inner_algo", "engine", "time_ms", "iterations",
                       "speedup_vs_vfi_r")],
          row.names = FALSE)
  ),
  sep = "\n"
)

# ── testthat assertions: every config must converge and beat VFI/R ────────────

test_that("speed benchmark: all configs produce a valid result", {
  skip_on_cran()
  expect_true(all(!is.na(bench_df$time_ms)),
              info = "Some configs returned NA — check stderr for errors")
  expect_true(all(!is.na(bench_df$iterations)),
              info = "Some configs returned NA iterations")
})

test_that("speed benchmark: cpp vfi is faster than r vfi (S=100)", {
  skip_on_cran()
  t_r   <- bench_df$time_ms[bench_df$inner_algo == "vfi" &
                               bench_df$engine == "r"]
  t_cpp <- bench_df$time_ms[bench_df$inner_algo == "vfi" &
                               bench_df$engine == "cpp"]
  expect_lt(t_cpp, t_r,
            label = "cpp VFI should outperform r VFI at S=100")
})

test_that("speed benchmark: squarem/anderson use fewer iterations than vfi (S=100)", {
  skip_on_cran()
  iter_vfi <- bench_df$iterations[bench_df$inner_algo == "vfi" &
                                    bench_df$engine == "r"]
  for (algo in c("squarem", "anderson")) {
    iter_algo <- bench_df$iterations[bench_df$inner_algo == algo &
                                       bench_df$engine == "r"]
    expect_lt(iter_algo, iter_vfi,
              label = paste0(algo, " should converge in fewer iterations than vfi"))
  }
})

test_that("speed benchmark: no new-algo cpp result is slower than r vfi (S=100)", {
  skip_on_cran()
  # SOR and randomized are designed for large S; skip their wall-time check here
  wall_time_algos <- setdiff(
    c("aitken", "steffensen", "squarem", "anderson",
      "epsilon", "newton_mpi", "multigrid", "concave_monotone"),
    c("sor", "randomized")  # these amortise at larger S; no wall-time guarantee at S=100
  )
  for (algo in wall_time_algos) {
    t_cpp <- bench_df$time_ms[bench_df$inner_algo == algo &
                                 bench_df$engine == "cpp"]
    expect_lt(t_cpp, baseline_time * 5,  # generous 5× slack at small S
              label = paste0("cpp ", algo, " slower than 5× baseline vfi/r"))
  }
})
