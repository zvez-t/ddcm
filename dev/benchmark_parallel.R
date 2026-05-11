# dev/benchmark_parallel.R — Extension 11 parallelism benchmark
#
# Measures wall-clock speedup of the main parallel targets relative to
# single-threaded execution.  Run from the package root after installing
# (or loading via devtools::load_all()).
#
# Usage:
#   Rscript dev/benchmark_parallel.R
#   # or interactively:
#   source("dev/benchmark_parallel.R")
#
# Requirements: future, future.apply (both in Imports)

suppressPackageStartupMessages({
  if (!requireNamespace("ddcm", quietly = TRUE)) {
    if (file.exists("DESCRIPTION")) {
      devtools::load_all(".", quiet = TRUE)
    } else {
      stop("Run from the package root or install the package first.")
    }
  }
  library(ddcm)
  library(data.table)
  library(Matrix)
})

# ── helpers ------------------------------------------------------------------

.bench_time <- function(fn, times = 3L) {
  vals <- numeric(times)
  for (i in seq_len(times)) vals[i] <- system.time(fn())[["elapsed"]]
  median(vals)
}

# mode = "omp"  : vary omp_set_threads(); keep future plan sequential
# mode = "r"    : vary ddcm_parallel_plan(); OMP reset to 1 to avoid fork deadlock
.speedup_table <- function(targets, thread_counts = c(1L, 2L, 4L),
                           mode = c("omp", "r")) {
  mode <- match.arg(mode)
  results <- vector("list", length(targets))
  for (tgt_i in seq_along(targets)) {
    tgt     <- targets[[tgt_i]]
    timings <- numeric(length(thread_counts))
    for (w_i in seq_along(thread_counts)) {
      w <- thread_counts[[w_i]]
      if (mode == "omp") {
        omp_set_threads(w)
        future::plan("sequential")
      } else {
        ddcm_parallel_plan(workers = w, r_plan = TRUE)
      }
      timings[[w_i]] <- .bench_time(tgt$expr, times = tgt$times)
    }
    # restore
    omp_set_threads(1L)
    future::plan("sequential")
    base     <- timings[[1L]]
    speedups <- round(base / timings, 2L)
    results[[tgt_i]] <- data.table(
      target  = tgt$name,
      workers = thread_counts,
      elapsed = round(timings, 3L),
      speedup = speedups
    )
  }
  rbindlist(results)
}

# ── shared DGP setup ─────────────────────────────────────────────────────────
# Simple bus-replacement model with S states and K=2 actions.

.make_transitions <- function(S) {
  P_keep    <- sparseMatrix(i = seq_len(S), j = pmin(seq_len(S) + 1L, S),
                            x = rep(1.0, S), dims = c(S, S))
  P_replace <- sparseMatrix(i = seq_len(S), j = rep(1L, S),
                            x = rep(1.0, S), dims = c(S, S))
  list(keep = P_keep, replace = P_replace)
}

util_bus <- function(theta, S, K) {
  cbind(
    theta[1] * seq_len(S),               # keep: linear mileage cost
    rep(theta[1] + theta[2], S)          # replace: one-shot replacement cost
  )
}

# ── 1. C++ Bellman operators (emax_ev1_inplace / softmax_rows_inplace) -------
cat("\n=== C++ Bellman inner-loop (NFXP, S = 80) ===\n")

S_nfxp <- 80L
P_nfxp <- .make_transitions(S_nfxp)

dgp_nfxp <- new_dgp(
  util_fn     = util_bus,
  theta       = c(-0.3, -2.0),
  transitions = P_nfxp,
  beta        = 0.9
)
dgp_nfxp <- solve_dgp(dgp_nfxp)

# Simulate data so we can time the full estimation loop
set.seed(1L)
sim_nfxp <- simulate_dgp(dgp_nfxp, n_agents = 400L, n_periods = 30L)

bellman_targets <- list(
  list(
    name  = "ddcm (NFXP, S=80, C++ engine)",
    times = 3L,
    expr  = function() {
      ddcm(
        formula    = action ~ state_id | period,
        data       = sim_nfxp,
        util_fn    = util_bus,
        theta_init = c(-0.3, -2.0),
        beta       = 0.9,
        id_var     = "agent_id",
        algorithm  = "nfxp",
        engine     = "cpp"
      )
    }
  )
)
print(.speedup_table(bellman_targets, mode = "omp"))

# ── 2. HMM panel log-likelihood — hmm_panel_loglik_cpp ----------------------
cat("\n=== HMM panel log-likelihood (N = 300 agents, identity obs model) ===\n")

S_hmm <- 10L
P_hmm <- .make_transitions(S_hmm)

dgp_hmm <- new_dgp(
  util_fn     = util_bus,
  theta       = c(-0.3, -2.0),
  transitions = P_hmm,
  beta        = 0.95
)
dgp_hmm <- solve_dgp(dgp_hmm)

set.seed(2L)
sim_hmm <- simulate_dgp(dgp_hmm, n_agents = 300L, n_periods = 20L)
obs_model_id <- new_hmm_obs(type = "identity")

hmm_targets <- list(
  list(
    name  = "ddcm_hmm (N=300 agents, S=10, identity)",
    times = 3L,
    expr  = function() {
      ddcm_hmm(
        formula    = action ~ state_id | period,
        data       = sim_hmm,
        util_fn    = util_bus,
        theta_init = c(-0.3, -2.0),
        beta       = 0.95,
        obs_model  = obs_model_id,
        id_var     = "agent_id",
        engine     = "cpp"
      )
    }
  )
)
print(.speedup_table(hmm_targets, mode = "omp"))

# ── 3. Finite-mixture EM — per-type log-likelihood / M-step -----------------
cat("\n=== Finite-mixture EM (K = 4 types, S = 80) ===\n")

S_mix  <- 80L
K_mix  <- 4L
P_mix  <- .make_transitions(S_mix)
WEIGHTS <- rep(1 / K_mix, K_mix)

dgp_list_mix <- lapply(seq_len(K_mix), function(k) {
  new_dgp(
    util_fn     = util_bus,
    theta       = c(-0.15 * k, -1.5 - 0.4 * k),
    transitions = P_mix,
    beta        = 0.9
  )
})

dgp_mix <- new_mixture_dgp(dgp_list_mix, weights = WEIGHTS)
set.seed(3L)
sim_mix <- simulate_dgp(dgp_mix, n_agents = 400L, n_periods = 25L)

mix_targets <- list(
  list(
    name  = "ddcm_mixture (K=4 types, EM, 5 iter, S=80)",
    times = 2L,
    expr  = function() {
      ddcm_mixture(
        data       = sim_mix,
        formula    = action ~ state_id | period,
        util_fn    = util_bus,
        theta_init = lapply(seq_len(K_mix), function(k) c(-0.3, -2.0)),
        beta       = 0.9,
        id_var     = "agent_id",
        n_types    = K_mix,
        method     = "em",
        em_control = list(max_iter = 5L, tol = 1e-3),
        engine     = "cpp"
      )
    }
  )
)
print(.speedup_table(mix_targets, mode = "r"))

# ── 4. Monte Carlo study ─────────────────────────────────────────────────────
cat("\n=== monte_carlo_study (n_reps = 8) ===\n")

S_mc <- 30L
P_mc <- .make_transitions(S_mc)

dgp_mc <- new_dgp(
  util_fn     = util_bus,
  theta       = c(-0.3, -2.0),
  transitions = P_mc,
  beta        = 0.9
)
dgp_mc <- solve_dgp(dgp_mc)

mc_targets <- list(
  list(
    name  = "monte_carlo_study (n_reps=8, N=100, T=30, S=30)",
    times = 2L,
    expr  = function() {
      monte_carlo_study(
        dgp        = dgp_mc,
        n_reps     = 8L,
        n_agents   = 100L,
        n_periods  = 30L,
        estimators = list(nfxp = list(algorithm = "nfxp", engine = "cpp")),
        seed       = 11L,
        verbose    = FALSE
      )
    }
  )
)
print(.speedup_table(mc_targets, mode = "r"))

# ── 5. SBI simulate ──────────────────────────────────────────────────────────
if (requireNamespace("torch", quietly = TRUE)) {
  cat("\n=== sbi_simulate (n_sim = 100) ===\n")

  S_sbi <- 10L
  P_sbi <- .make_transitions(S_sbi)
  dgp_sbi <- new_dgp(
    util_fn     = util_bus,
    theta       = c(-0.3, -2.0),
    transitions = P_sbi,
    beta        = 0.9
  )
  dgp_sbi <- solve_dgp(dgp_sbi)

  prior_sbi <- list(
    make_prior("theta[1]", "uniform", lower = -1, upper = 0),
    make_prior("theta[2]", "uniform", lower = -5, upper = -0.5)
  )

  sbi_targets <- list(
    list(
      name  = "sbi_simulate (n_sim=200, N=100, T=20)",
      times = 2L,
      expr  = function() {
        sbi_simulate(
          dgp           = dgp_sbi,
          prior         = prior_sbi,
          n_simulations = 200L,
          n_agents      = 100L,
          n_periods     = 20L,
          seed          = 99L,
          verbose       = FALSE
        )
      }
    )
  )
  print(.speedup_table(sbi_targets, mode = "r"))
} else {
  cat("\n[sbi_simulate benchmark skipped — torch not installed]\n")
}

# ── summary ─────────────────────────────────────────────────────────────────
cat("\n=== Benchmark complete ===\n")
cat("Platform:  ", R.version$platform, "\n")
cat("R version: ", R.version$version.string, "\n")
omp_n <- if (exists("omp_get_threads", mode = "function")) omp_get_threads() else 1L
cat("OMP threads (max):", omp_n, "\n")
