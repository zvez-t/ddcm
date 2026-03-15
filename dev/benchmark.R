suppressPackageStartupMessages({
  library(ddcm)
  library(Matrix)
  library(data.table)
  library(bench)
})

# ── helpers ───────────────────────────────────────────────────────────────────

hr  <- function(ch = "─", n = 72L) cat(strrep(ch, n), "\n")
hdr <- function(txt) { cat("\n"); hr(); cat(" ", txt, "\n"); hr() }

run_bm <- function(thunks, iters) {
  results <- lapply(names(thunks), function(nm) {
    bm <- tryCatch(
      bench::mark(thunks[[nm]](), iterations = iters,
                  check = FALSE, memory = FALSE, filter_gc = FALSE),
      error = function(e) NULL
    )
    data.frame(
      expression = nm,
      median_ms  = if (is.null(bm)) NA_real_
                   else as.numeric(bm$median) * 1e3,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, results)
}

fmt_ms  <- function(x)
  if (is.na(x)) sprintf("%12s", "ERR") else sprintf("%12.3f", x)
fmt_spd <- function(base, x)
  if (is.na(x) || is.na(base) || x == 0) "   N/A" else sprintf("%6.2fx", base / x)

# ── algorithm registry ────────────────────────────────────────────────────────
# 24 Bellman configurations (12 inner_algo × 2 engines) plus 2 MPEC engine
# runs. extra = algorithm-specific named parameters forwarded to
# bellman_operator() or MPEC.

ALL_ALGOS <- list(
  # ── Pure-R ────────────────────────────────────────────────────────────────
  list(tag = "VFI-R",         algo = "vfi",             engine = "r",   extra = list()),
  list(tag = "Howard-R",      algo = "howard",          engine = "r",   extra = list()),
  list(tag = "Aitken-R",      algo = "aitken",          engine = "r",   extra = list()),
  list(tag = "Steffensen-R",  algo = "steffensen",      engine = "r",   extra = list()),
  list(tag = "SQUAREM-R",     algo = "squarem",         engine = "r",   extra = list()),
  list(tag = "Anderson-R",    algo = "anderson",        engine = "r",   extra = list(m = 5L)),
  list(tag = "Epsilon-R",     algo = "epsilon",         engine = "r",   extra = list()),
  list(tag = "NewtonMPI-R",   algo = "newton_mpi",      engine = "r",   extra = list(k_eval = 20L)),
  list(tag = "SOR-R",         algo = "sor",             engine = "r",   extra = list(omega = 1.5)),
  list(tag = "Random-R",      algo = "randomized",      engine = "r",   extra = list(frac = 0.5, seed = 42L)),
  list(tag = "Multigrid-R",   algo = "multigrid",       engine = "r",   extra = list(n_coarse = 10L)),
  list(tag = "ConcMono-R",    algo = "concave_monotone",engine = "r",   extra = list()),
  # ── C++ ───────────────────────────────────────────────────────────────────
  list(tag = "VFI-C++",       algo = "vfi",             engine = "cpp", extra = list()),
  list(tag = "Howard-C++",    algo = "howard",          engine = "cpp", extra = list()),
  list(tag = "Aitken-C++",    algo = "aitken",          engine = "cpp", extra = list()),
  list(tag = "Steffensen-C++",algo = "steffensen",      engine = "cpp", extra = list()),
  list(tag = "SQUAREM-C++",   algo = "squarem",         engine = "cpp", extra = list()),
  list(tag = "Anderson-C++",  algo = "anderson",        engine = "cpp", extra = list(m = 5L)),
  list(tag = "Epsilon-C++",   algo = "epsilon",         engine = "cpp", extra = list()),
  list(tag = "NewtonMPI-C++", algo = "newton_mpi",      engine = "cpp", extra = list(k_eval = 20L)),
  list(tag = "SOR-C++",       algo = "sor",             engine = "cpp", extra = list(omega = 1.5)),
  list(tag = "Random-C++",    algo = "randomized",      engine = "cpp", extra = list(frac = 0.5, seed = 42L)),
  list(tag = "Multigrid-C++", algo = "multigrid",       engine = "cpp", extra = list(n_coarse = 10L)),
  list(tag = "ConcMono-C++",  algo = "concave_monotone",engine = "cpp", extra = list()),
  # ── MPEC (full estimation algorithm — not a Bellman inner_algo) ────────────
  list(tag = "MPEC-R",        algo = "mpec",             engine = "r",
       extra = list(mpec_tol = 1e-6, mpec_iter = 2000L, constraint_tol = 1e-6)),
  list(tag = "MPEC-C++",      algo = "mpec",             engine = "cpp",
       extra = list(mpec_tol = 1e-6, mpec_iter = 2000L, constraint_tol = 1e-6))
)

rcpp_ok <- ddcm:::.ddcm_rcpp_loaded()

active_algos  <- Filter(function(a) a$engine == "r" || rcpp_ok, ALL_ALGOS)
bellman_algos <- Filter(function(a) a$algo != "mpec", active_algos)
mpec_algos    <- Filter(function(a) a$algo == "mpec", active_algos)

# ── fixtures ──────────────────────────────────────────────────────────────────

make_bus <- function(S, p_inc = 0.6) {
  rows0 <- cols0 <- vals0 <- c()
  for (s in seq_len(S)) {
    sn <- min(s + 1L, S)
    if (sn == s) {
      rows0 <- c(rows0, s); cols0 <- c(cols0, s); vals0 <- c(vals0, 1.0)
    } else {
      rows0 <- c(rows0, s, s); cols0 <- c(cols0, s, sn)
      vals0 <- c(vals0, 1 - p_inc, p_inc)
    }
  }
  P0 <- Matrix::sparseMatrix(i = rows0, j = cols0, x = vals0, dims = c(S, S))
  P1 <- Matrix::sparseMatrix(i = seq_len(S), j = rep(1L, S),
                             x = rep(1.0, S), dims = c(S, S))
  structure(list("0" = P0, "1" = P1),
            class = c("ddcm_transitions", "list"),
            n_states = S, n_actions = 2L, action_levels = c(0L, 1L))
}

util_fn <- function(theta, S, K = 2L) {
  u       <- matrix(0.0, S, K)
  u[, 1L] <- -theta[1L] * seq_len(S)
  u[, 2L] <- -theta[2L]
  u
}

simulate_bus <- function(P, util_fn, theta, beta,
                         n_agents, n_periods, seed = 1L) {
  set.seed(seed)
  S     <- attr(P, "n_states")
  bel   <- bellman_operator(util_fn(theta, S), P, beta = beta, engine = "r")
  ccp   <- bel$ccp
  p_inc <- P[["0"]][1L, 2L]
  rbindlist(lapply(seq_len(n_agents), function(i) {
    s_cur <- sample(seq_len(S), 1L)
    states  <- integer(n_periods)
    actions <- integer(n_periods)
    for (t in seq_len(n_periods)) {
      states[t]  <- s_cur
      a          <- if (runif(1L) < ccp[s_cur, 2L]) 1L else 0L
      actions[t] <- a
      s_cur <- if (a == 1L) 1L else if (runif(1L) < p_inc) min(s_cur + 1L, S) else s_cur
    }
    data.table(id = i, t = seq_len(n_periods),
               state_id = states, action = actions)
  }))
}

THETA_TRUE <- c(theta1 = 0.05, RC = 1.0)
THETA_INIT <- c(theta1 = 0.10, RC = 0.50)
BETA       <- 0.9
SIZES      <- c(10L, 50L, 100L, 200L)

# ── header ────────────────────────────────────────────────────────────────────

cat("\n"); hr("═")
cat(" ddcm — acceleration algorithms benchmark (v0.6.0)\n")
cat(sprintf(" Date  : %s\n", Sys.time()))
cat(sprintf(" R     : %s\n", R.version$version.string))
cat(sprintf(" Rcpp  : %s\n", if (rcpp_ok) "✔  compiled" else "✗  pure-R build"))
cat(sprintf(" Algos : %d Bellman (%d R, %d C++) + %d MPEC\n",
            length(bellman_algos),
            sum(sapply(bellman_algos, `[[`, "engine") == "r"),
            sum(sapply(bellman_algos, `[[`, "engine") == "cpp"),
            length(mpec_algos)))
hr("═")

# ── 1. Equivalence guard ──────────────────────────────────────────────────────

hdr("1. Equivalence guard — all inner_algos vs VFI-R  (S=50, |Δθ| < 0.05)")

S_eq  <- 50L
P_eq  <- make_bus(S_eq)
dt_eq <- simulate_bus(P_eq, util_fn, THETA_TRUE, BETA,
                      n_agents = 80L, n_periods = 40L)
base_eq <- list(dt = dt_eq, P = P_eq, util_fn = util_fn,
                theta_init = THETA_INIT, beta = BETA,
                action_var = "action", lower = c(1e-4, 1e-4))

ref_fit <- suppressWarnings(
  do.call(nfxp_solve, c(base_eq, list(engine = "r", inner_algo = "vfi")))
)

cat(sprintf("  %-14s  %-10s  %-10s  %-10s  %-10s  %s\n",
            "algo/engine", "θ₁", "RC", "|Δθ₁|", "|ΔRC|", "ok?"))
hr()

eq_results <- lapply(bellman_algos, function(a) {
  args <- c(base_eq, list(engine     = a$engine,
                          inner_algo = a$algo),
            a$extra)
  fit  <- suppressWarnings(tryCatch(do.call(nfxp_solve, args), error = function(e) NULL))
  ok   <- !is.null(fit) && all(abs(fit$theta - ref_fit$theta) < 0.05)
  d1   <- if (!is.null(fit)) abs(fit$theta[1L] - ref_fit$theta[1L]) else NA
  d2   <- if (!is.null(fit)) abs(fit$theta[2L] - ref_fit$theta[2L]) else NA
  cat(sprintf("  %-14s  %-10.4f  %-10.4f  %-10.5f  %-10.5f  %s\n",
              a$tag,
              if (!is.null(fit)) fit$theta[1L] else NA,
              if (!is.null(fit)) fit$theta[2L] else NA,
              d1, d2,
              if (ok) "✔" else "✗ FAIL"))
  list(tag = a$tag, ok = ok)
})

n_fail <- sum(!sapply(eq_results, `[[`, "ok"))
cat(sprintf("\n  %d / %d passed equivalence check.\n",
            length(eq_results) - n_fail, length(eq_results)))

# ── 2. Inner-loop benchmark ───────────────────────────────────────────────────

hdr("2. Inner-loop — bellman_operator()  (20 reps, median ms)")

cat(sprintf("  %-14s", "algo/engine"))
for (S in SIZES) cat(sprintf("  %9s", paste0("S=", S)))
cat("  (vs VFI-R at each S)\n"); hr()

inner_medians <- list()

for (a in bellman_algos) {
  tag_meds <- numeric(length(SIZES))
  for (i in seq_along(SIZES)) {
    S    <- SIZES[[i]]
    P    <- make_bus(S)
    util <- util_fn(THETA_TRUE, S)
    args <- c(list(util = util, P = P, beta = BETA,
                   inner_algo = a$algo, engine = a$engine),
              a$extra)
    bm   <- run_bm(setNames(list(function() do.call(bellman_operator, args)),
                            a$tag),
                   iters = 20L)
    tag_meds[[i]] <- bm$median_ms
  }
  inner_medians[[a$tag]] <- tag_meds
}

vfi_r_meds <- inner_medians[["VFI-R"]]

for (a in bellman_algos) {
  meds <- inner_medians[[a$tag]]
  cat(sprintf("  %-14s", a$tag))
  for (i in seq_along(SIZES)) cat(fmt_ms(meds[[i]]))
  cat(sprintf("  [%s]\n",
              paste(sapply(seq_along(SIZES), function(i)
                fmt_spd(vfi_r_meds[[i]], meds[[i]])),
              collapse = " ")))
}

cat("\n  Columns = median ms.  [brackets] = speedup vs VFI-R at that S.\n")

# ── 3. NFXP benchmark ─────────────────────────────────────────────────────────

hdr("3. NFXP — full MLE outer loop  (10 reps, median ms)")

cat(sprintf("  %-14s  %-7s", "algo/engine", "N_obs"))
for (S in SIZES) cat(sprintf("  %9s", paste0("S=", S)))
cat("\n"); hr()

nfxp_medians <- list()

for (a in bellman_algos) {
  tag_meds <- numeric(length(SIZES))
  N_total  <- 0L
  for (i in seq_along(SIZES)) {
    S  <- SIZES[[i]]
    P  <- make_bus(S)
    dt <- simulate_bus(P, util_fn, THETA_TRUE, BETA,
                       n_agents = 100L, n_periods = 50L)
    N_total <- N_total + nrow(dt)
    args <- c(list(dt = dt, P = P, util_fn = util_fn,
                   theta_init = THETA_INIT, beta = BETA,
                   action_var = "action", lower = c(1e-4, 1e-4),
                   engine     = a$engine,
                   inner_algo = a$algo),
              a$extra)
    bm <- run_bm(setNames(list(function() suppressWarnings(do.call(nfxp_solve, args))),
                          a$tag),
                 iters = 10L)
    tag_meds[[i]] <- bm$median_ms
  }
  nfxp_medians[[a$tag]] <- tag_meds
  cat(sprintf("  %-14s  %-7d", a$tag, N_total))
  for (i in seq_along(SIZES)) cat(fmt_ms(tag_meds[[i]]))
  cat("\n")
}

vfi_r_nfxp <- nfxp_medians[["VFI-R"]]

cat("\n  Speedup vs NFXP-VFI-R:\n")
for (a in bellman_algos) {
  meds <- nfxp_medians[[a$tag]]
  cat(sprintf("  %-14s  [%s]\n", a$tag,
              paste(sapply(seq_along(SIZES), function(i)
                fmt_spd(vfi_r_nfxp[[i]], meds[[i]])),
              collapse = " ")))
}

# ── 4. CCP benchmark ──────────────────────────────────────────────────────────

hdr("4. CCP (Hotz-Miller two-step)  (10 reps, median ms)")

ccp_engines <- c("r", if (rcpp_ok) "cpp")
ccp_tags    <- c("engine-r", if (rcpp_ok) "engine-cpp")

cat(sprintf("  %-12s  %-7s", "engine", "N_obs"))
for (S in SIZES) cat(sprintf("  %9s", paste0("S=", S)))
cat("\n"); hr()

ccp_medians <- list()

for (j in seq_along(ccp_engines)) {
  eng      <- ccp_engines[[j]]
  tag      <- ccp_tags[[j]]
  tag_meds <- numeric(length(SIZES))
  N_total  <- 0L
  for (i in seq_along(SIZES)) {
    S  <- SIZES[[i]]
    P  <- make_bus(S)
    dt <- simulate_bus(P, util_fn, THETA_TRUE, BETA,
                       n_agents = 100L, n_periods = 50L)
    N_total <- N_total + nrow(dt)
    args <- list(dt = dt, P = P, util_fn = util_fn,
                 theta_init = THETA_INIT, beta = BETA,
                 action_var = "action", lower = c(1e-4, 1e-4),
                 engine = eng)
    bm <- run_bm(setNames(list(function() do.call(ccp_solve, args)), tag),
                 iters = 10L)
    tag_meds[[i]] <- bm$median_ms
  }
  ccp_medians[[tag]] <- tag_meds
  cat(sprintf("  %-12s  %-7d", tag, N_total))
  for (i in seq_along(SIZES)) cat(fmt_ms(tag_meds[[i]]))
  if (rcpp_ok && eng == "cpp")
    cat(sprintf("  (%.1fx avg)",
                mean(ccp_medians[["engine-r"]] / ccp_medians[["engine-cpp"]],
                     na.rm = TRUE)))
  cat("\n")
}

# ── 5. Finite-horizon benchmark ───────────────────────────────────────────────

hdr("5. bellman_finite()  T = 20  (20 reps, median ms)")

fin_engines <- c("r", if (rcpp_ok) "cpp")
fin_labels  <- c("R",  if (rcpp_ok) "C++")

cat(sprintf("  %-6s", "engine"))
for (S in SIZES) cat(sprintf("  %9s", paste0("S=", S)))
cat("\n"); hr()

fin_medians <- list()

for (j in seq_along(fin_engines)) {
  eng      <- fin_engines[[j]]
  tag      <- fin_labels[[j]]
  tag_meds <- numeric(length(SIZES))
  for (i in seq_along(SIZES)) {
    S    <- SIZES[[i]]
    P    <- make_bus(S)
    util <- util_fn(THETA_TRUE, S)
    args <- list(util = util, P = P, beta = BETA, T = 20L, engine = eng)
    bm   <- run_bm(setNames(list(function() do.call(bellman_finite, args)), tag),
                   iters = 20L)
    tag_meds[[i]] <- bm$median_ms
  }
  fin_medians[[tag]] <- tag_meds
  cat(sprintf("  %-6s", tag))
  for (i in seq_along(SIZES)) cat(fmt_ms(tag_meds[[i]]))
  if (rcpp_ok && tag == "C++")
    cat(sprintf("  (%.1fx avg)",
                mean(fin_medians[["R"]] / fin_medians[["C++"]],
                     na.rm = TRUE)))
  cat("\n")
}

# ── 6. Scaling analysis ───────────────────────────────────────────────────────

hdr("6. Scaling — inner-loop time ratio  S_large / S_small")

cat(sprintf("  %-14s  %s\n",
            "algo/engine",
            paste(sprintf(" %3d/%3d", SIZES[-1L], SIZES[-length(SIZES)]),
                  collapse = "  ")))
hr()

for (a in bellman_algos) {
  meds   <- inner_medians[[a$tag]]
  ratios <- sapply(seq_along(SIZES[-1L]), function(i)
    meds[[i + 1L]] / meds[[i]])
  cat(sprintf("  %-14s  %s\n", a$tag,
              paste(sprintf("   %5.1fx", ratios), collapse = "  ")))
}

cat("\n  A ratio ≈ S_ratio² suggests O(S²) scaling.\n")
cat(sprintf("  Reference: %.1fx / %.1fx / %.1fx for S ratios of 5x / 2x / 2x.\n",
            (SIZES[2L]/SIZES[1L])^2,
            (SIZES[3L]/SIZES[2L])^2,
            (SIZES[4L]/SIZES[3L])^2))

# ── 7. Convergence quality ────────────────────────────────────────────────────

hdr("7. Convergence quality — iterations and final sup-norm  (S=100)")

S_cv    <- 100L
P_cv    <- make_bus(S_cv)
util_cv <- util_fn(THETA_TRUE, S_cv)

cat(sprintf("  %-14s  %10s  %14s  %s\n",
            "algo/engine", "iters", "sup-norm", "converged?"))
hr()

for (a in bellman_algos) {
  args <- c(list(util = util_cv, P = P_cv, beta = BETA,
                 inner_algo = a$algo, engine = a$engine),
            a$extra)
  res  <- suppressWarnings(tryCatch(do.call(bellman_operator, args), error = function(e) NULL))
  if (is.null(res)) {
    cat(sprintf("  %-14s  %10s  %14s  %s\n", a$tag, "ERR", "ERR", "✗"))
  } else {
    cat(sprintf("  %-14s  %10d  %14.2e  %s\n",
                a$tag,
                res$iter,
                res$tol_achieved,
                if (isTRUE(res$converged)) "✔" else "✗"))
  }
}

# ── 8. Leaderboard ────────────────────────────────────────────────────────────

hdr("8. Leaderboard — median ms at S=200 (inner-loop)")

S_idx <- which(SIZES == 200L)
board <- lapply(bellman_algos, function(a) {
  list(tag = a$tag, ms = inner_medians[[a$tag]][[S_idx]])
})
board <- board[order(sapply(board, `[[`, "ms"))]

vfi_r_200  <- inner_medians[["VFI-R"]][[S_idx]]
rank_width <- nchar(length(board))

cat(sprintf("  %*s  %-14s  %10s  %8s\n",
            rank_width, "#", "algo/engine", "median ms", "vs VFI-R"))
hr()
for (i in seq_along(board)) {
  b <- board[[i]]
  cat(sprintf("  %*d  %-14s  %10.3f  %8s\n",
              rank_width, i, b$tag, b$ms,
              fmt_spd(vfi_r_200, b$ms)))
}

# ── 9. C++ vs R speedup matrix ────────────────────────────────────────────────

if (rcpp_ok) {
  hdr("9. C++ vs R speedup matrix  (inner-loop, median ms)")

  r_algos   <- Filter(function(a) a$engine == "r",   bellman_algos)
  cpp_algos <- Filter(function(a) a$engine == "cpp", bellman_algos)

  cat(sprintf("  %-12s", "algorithm"))
  for (S in SIZES) cat(sprintf("  %9s", paste0("S=", S)))
  cat("\n"); hr()

  for (k in seq_along(r_algos)) {
    rt  <- r_algos[[k]]$tag
    ct  <- cpp_algos[[k]]$tag
    cat(sprintf("  %-12s", r_algos[[k]]$algo))
    for (i in seq_along(SIZES))
      cat(sprintf("  %9s",
                  fmt_spd(inner_medians[[rt]][[i]],
                          inner_medians[[ct]][[i]])))
    cat("\n")
  }
  cat("\n  Each cell = C++ speedup over R for that algorithm and state-space size.\n")
}

# ── 9. MPEC vs NFXP ──────────────────────────────────────────────────────────

hdr("9. MPEC vs NFXP — theta recovery and timing  (S=10, 50, 100, 200)")

if (length(mpec_algos) == 0L || !requireNamespace("nloptr", quietly = TRUE)) {
  cat("  [skipped] nloptr not installed or no MPEC entries active.\n\n")
} else {

  mpec_sizes <- c(10L, 50L, 100L, 200L)

  for (S_m in mpec_sizes) {
    set.seed(999L)
    # Build a minimal Rust-style fixture at this state size
    p_inc  <- 0.7; beta_m <- 0.9; n_b <- 100L; n_t_m <- 30L
    rows0 <- integer(0); cols0 <- integer(0); vals0 <- numeric(0)
    for (s in seq_len(S_m)) {
      sn <- min(s + 1L, S_m)
      if (sn == s) {
        rows0 <- c(rows0, s); cols0 <- c(cols0, s); vals0 <- c(vals0, 1.0)
      } else {
        rows0 <- c(rows0, s, s); cols0 <- c(cols0, s, sn)
        vals0 <- c(vals0, 1 - p_inc, p_inc)
      }
    }
    P_m <- structure(
      list(
        "0" = Matrix::sparseMatrix(i=rows0,j=cols0,x=vals0,dims=c(S_m,S_m)),
        "1" = Matrix::sparseMatrix(i=seq_len(S_m),j=rep(1L,S_m),
                                   x=rep(1.0,S_m),dims=c(S_m,S_m))
      ),
      class = c("ddcm_transitions","list"),
      n_states = S_m, n_actions = 2L, action_levels = c(0L, 1L)
    )
    util_m <- function(theta, S, K) {
      u <- matrix(0.0, S, K)
      u[,1L] <- -theta[1L]*seq_len(S); u[,2L] <- -theta[2L]-theta[1L]
      u
    }
    util_t <- util_m(c(0.05, 1.0), S_m, 2L)
    bel_t  <- bellman_operator(util_t, P_m, beta=beta_m, engine="r")
    ccp_t  <- bel_t$ccp
    sim_m  <- vector("list", n_b)
    for (i in seq_len(n_b)) {
      s_cur <- 1L; sts <- integer(n_t_m); acs <- integer(n_t_m)
      for (tt in seq_len(n_t_m)) {
        sts[tt] <- s_cur
        a <- if (runif(1L) < ccp_t[s_cur,2L]) 1L else 0L
        acs[tt] <- a
        s_cur <- if (a==1L) 1L else if (runif(1L)<p_inc) min(s_cur+1L,S_m) else s_cur
      }
      sim_m[[i]] <- data.table::data.table(id=i, t=seq_len(n_t_m),
                                            state_id=sts, action=acs)
    }
    dt_m <- data.table::rbindlist(sim_m)
    th0  <- c(theta1=0.10, RC=0.50); lb_m <- c(1e-4, 1e-4)

    t_nfxp <- system.time(
      fit_n <- suppressWarnings(nfxp_solve(dt=dt_m, P=P_m, util_fn=util_m,
               theta_init=th0, beta=beta_m, action_var="action",
               lower=lb_m, engine="r"))
    )["elapsed"]

    for (a_m in mpec_algos) {
      args_m <- c(list(dt=dt_m, P=P_m, util_fn=util_m,
                       theta_init=th0, beta=beta_m, action_var="action",
                       lower=lb_m, engine=a_m$engine),
                  a_m$extra)
      t_mpec <- system.time(
        fit_p <- tryCatch(do.call(mpec_solve, args_m), error = function(e) NULL)
      )["elapsed"]

      if (is.null(fit_p)) {
        cat(sprintf("  S=%3d  %-8s  NFXP: %5.2fs  MPEC: ERR\n",
                    S_m, a_m$tag, t_nfxp))
      } else {
        delta_theta <- max(abs(fit_p$theta - fit_n$theta))
        cat(sprintf(
          "  S=%3d  %-8s  NFXP: %5.2fs  MPEC: %5.2fs  ratio: %4.2fx  |Δθ|_inf: %.4f  constraint_norm: %.2e  cvg: %s\n",
          S_m, a_m$tag, t_nfxp, t_mpec, t_mpec/t_nfxp,
          delta_theta, fit_p$constraint_norm,
          if (fit_p$converged) "✔" else "✗"))
      }
    }
  }
}

# ── footer ────────────────────────────────────────────────────────────────────

cat("\n"); hr("═")
cat(" Benchmark complete.\n")
cat(sprintf(" Total configurations tested : %d (%d Bellman + %d MPEC)\n",
            length(active_algos), length(bellman_algos), length(mpec_algos)))
cat(sprintf(" State space sizes           : %s\n", paste(SIZES, collapse = ", ")))
cat(sprintf(" Rcpp engine                 : %s\n",
            if (rcpp_ok) "✔" else "✗  (recompile to enable C++ columns)"))
hr("═")
cat("\n")
