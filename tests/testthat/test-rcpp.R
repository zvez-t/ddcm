# Tests for the Rcpp/C++ acceleration layer.
#
# Test philosophy:
#   1. Numerical equivalence  — every C++ function must reproduce the pure-R
#      reference to within floating-point tolerance (< 1e-8 sup-norm).
#   2. API parity            — C++ path returns the same list structure and
#      element names as the pure-R path.
#   3. Engine routing        — .resolve_engine() and .ddcm_rcpp_loaded() work.
#   4. Graceful fallback     — engine = "cpp" on a pure-R build falls back
#      silently rather than erroring.
#   5. Howard's PI           — inner_algo = "howard" converges to the same
#      fixed point as VFI.
#   6. Integration           — nfxp_solve() / ccp_solve() accept engine param.
#
# All numerical tests use the 2-state / 2-action toy model defined in
# test-bellman.R so results are analytically tractable.

library(Matrix)

# Fixtures provided by tests/testthat/helper-fixtures.R


# ── Engine detection helpers ──────────────────────────────────────────────────

test_that(".ddcm_rcpp_loaded() returns a logical scalar", {
  val <- ddcm:::.ddcm_rcpp_loaded()
  expect_type(val, "logical")
  expect_length(val, 1L)
})

test_that(".resolve_engine('auto') returns 'cpp' or 'r'", {
  val <- ddcm:::.resolve_engine("auto")
  expect_true(val %in% c("cpp", "r"))
})

test_that(".resolve_engine('r') always returns 'r'", {
  expect_equal(ddcm:::.resolve_engine("r"), "r")
})

test_that(".resolve_engine('cpp') returns 'cpp' when Rcpp loaded, else 'r'", {
  val <- ddcm:::.resolve_engine("cpp")
  if (ddcm:::.ddcm_rcpp_loaded()) {
    expect_equal(val, "cpp")
  } else {
    expect_equal(val, "r")   # graceful fallback on pure-R build
  }
})

test_that(".resolve_engine() errors on unknown engine string", {
  expect_error(ddcm:::.resolve_engine("turbo"), class = "error")
})


# ── C++ engine: numerical equivalence ────────────────────────────────────────

test_that("bellman_iterate_cpp() returns same V as pure-R VFI (sup-norm < 1e-8)", {
  skip_if_no_cpp()
  P    <- make_P2()
  util <- make_util2()
  V0   <- rep(0.0, 2L)

  r_out  <- ddcm:::bellman_iterate_r_ref(util, P, 0.9, 1e-10, 10000L, V0)
  cpp_out <- bellman_iterate_cpp(
    P_list   = unclass(P),
    util     = util,
    V_init   = V0,
    beta     = 0.9,
    tol      = 1e-10,
    max_iter = 10000L
  )
  expect_equal(cpp_out$V, r_out$V, tolerance = 1e-8)
})

test_that("bellman_iterate_cpp() returns same EV as pure-R", {
  skip_if_no_cpp()
  P    <- make_P2()
  util <- make_util2()
  V0   <- rep(0.0, 2L)
  r_out   <- ddcm:::bellman_iterate_r_ref(util, P, 0.9, 1e-10, 10000L, V0)
  cpp_out <- bellman_iterate_cpp(unclass(P), util, V0, 0.9, 1e-10, 10000L)
  expect_equal(cpp_out$EV, r_out$EV, tolerance = 1e-8)
})

test_that("bellman_iterate_cpp() CCP rows sum to 1", {
  skip_if_no_cpp()
  P    <- make_P2()
  util <- make_util2()
  cpp_out <- bellman_iterate_cpp(unclass(P), util, rep(0.0, 2L), 0.9, 1e-10, 10000L)
  expect_equal(rowSums(cpp_out$ccp), c(1, 1), tolerance = 1e-12)
})

test_that("bellman_iterate_cpp() returns named list with correct elements", {
  skip_if_no_cpp()
  cpp_out <- bellman_iterate_cpp(
    unclass(make_P2()), make_util2(), rep(0.0, 2L), 0.9, 1e-10, 10000L
  )
  expect_named(cpp_out,
               c("V", "EV", "ccp", "iter", "tol_achieved", "converged"))
  expect_true(cpp_out$converged)
})

test_that("emax_ev1_cpp() matches emax_logsum() on known case", {
  skip_if_no_cpp()
  v   <- matrix(c(0, 0, 0, 0), nrow = 2L)
  r   <- ddcm:::emax_logsum(v)
  cpp <- emax_ev1_cpp(v)
  expect_equal(as.numeric(cpp), r, tolerance = 1e-12)
})

test_that("ddcm_loglik_cpp() matches pure-R log-lik on a 2-state / 2-action case", {
  skip_if_no_cpp()
  P    <- make_P2()
  util <- make_util2()
  V0   <- rep(0.0, 2L)

  bel <- bellman_operator(util, P, beta = 0.9, engine = "r")
  EV  <- bel$EV
  v   <- util + 0.9 * EV   # choice-specific values  2 × 2

  # Pretend N = 4 observations: (s=1,a=1), (s=1,a=2), (s=2,a=1), (s=2,a=2)
  state_idx  <- c(1L, 1L, 2L, 2L)
  action_idx <- c(1L, 2L, 1L, 2L)

  # Pure-R reference
  rm    <- apply(v, 1L, max)
  ev    <- exp(v - rm)
  ccp   <- ev / rowSums(ev)
  ll_r  <- sum(log(pmax(ccp[cbind(state_idx, action_idx)], .Machine$double.eps)))

  ll_cpp <- ddcm_loglik_cpp(v, state_idx, action_idx)
  expect_equal(ll_cpp, ll_r, tolerance = 1e-10)
})


# ── engine = "cpp" dispatches correctly through bellman_operator() ────────────

test_that("bellman_operator(engine='cpp') matches engine='r'", {
  skip_if_no_cpp()
  P    <- make_P2()
  util <- make_util2()

  r_out   <- bellman_operator(util, P, beta = 0.9, engine = "r")
  cpp_out <- bellman_operator(util, P, beta = 0.9, engine = "cpp")
  expect_equal(cpp_out$V, r_out$V, tolerance = 1e-8)
  expect_equal(cpp_out$ccp, r_out$ccp, tolerance = 1e-8)
})

test_that("bellman_operator(engine='auto') converges and returns correct structure", {
  P    <- make_P2()
  util <- make_util2()
  out  <- bellman_operator(util, P, beta = 0.9, engine = "auto")
  expect_true(out$converged)
  expect_named(out, c("V", "EV", "ccp", "iter", "tol_achieved", "converged"))
})


# ── Howard's policy iteration ─────────────────────────────────────────────────

test_that("inner_algo='howard' converges to same fixed point as 'vfi'", {
  P    <- make_P2()
  util <- make_util2()

  vfi   <- bellman_operator(util, P, beta = 0.9, inner_algo = "vfi",    engine = "r")
  how   <- bellman_operator(util, P, beta = 0.9, inner_algo = "howard", engine = "r")
  expect_equal(how$V,   vfi$V,   tolerance = 1e-7)
  expect_equal(how$ccp, vfi$ccp, tolerance = 1e-7)
})

test_that("inner_algo='howard' converges (converged = TRUE)", {
  P   <- make_P2()
  out <- bellman_operator(make_util2(), P, beta = 0.9, inner_algo = "howard")
  expect_true(out$converged)
})

test_that("inner_algo='howard' uses fewer iterations than 'vfi' on 10-state problem", {
  # Build a 10-state deterministic ring: s -> s+1 mod 10 (wraps)
  S <- 10L
  P0_sp <- Matrix::sparseMatrix(
    i = seq_len(S), j = c(seq(2L, S), 1L), x = rep(1.0, S), dims = c(S, S)
  )
  P1_sp <- Matrix::sparseMatrix(
    i = seq_len(S), j = rep(1L, S), x = rep(1.0, S), dims = c(S, S)
  )
  P10 <- structure(
    list("0" = P0_sp, "1" = P1_sp),
    class = c("ddcm_transitions", "list"), n_states = S, n_actions = 2L,
    action_levels = c(0L, 1L)
  )
  util10 <- cbind(-seq_len(S) * 0.05, rep(-1.0, S))

  vfi <- bellman_operator(util10, P10, beta = 0.9, inner_algo = "vfi",    engine = "r")
  how <- bellman_operator(util10, P10, beta = 0.9, inner_algo = "howard", engine = "r")

  expect_true(how$converged)
  expect_lt(how$iter, vfi$iter)   # Howard should win (fewer outer iters)
  expect_equal(how$V, vfi$V, tolerance = 1e-7)
})

# ── howard_iterate_cpp direct tests ──────────────────────────────────────────

test_that("howard_iterate_cpp matches R Howard fixed-point (2-state model)", {
  skip_if_not(ddcm:::.ddcm_rcpp_loaded(), "Rcpp not available")
  P    <- make_P2()
  util <- make_util2()
  how_r   <- bellman_operator(util, P, beta = 0.9, inner_algo = "howard", engine = "r")
  how_cpp <- bellman_operator(util, P, beta = 0.9, inner_algo = "howard", engine = "cpp")
  expect_equal(how_cpp$V,   how_r$V,   tolerance = 1e-7)
  expect_equal(how_cpp$ccp, how_r$ccp, tolerance = 1e-7)
  expect_true(how_cpp$converged)
})

test_that("howard_iterate_cpp converges faster than VFI cpp (10-state model)", {
  skip_if_not(ddcm:::.ddcm_rcpp_loaded(), "Rcpp not available")
  S <- 10L
  P0_sp <- Matrix::sparseMatrix(
    i = seq_len(S), j = c(seq(2L, S), 1L), x = rep(1.0, S), dims = c(S, S)
  )
  P1_sp <- Matrix::sparseMatrix(
    i = seq_len(S), j = rep(1L, S), x = rep(1.0, S), dims = c(S, S)
  )
  P10 <- structure(
    list("0" = P0_sp, "1" = P1_sp),
    class = c("ddcm_transitions", "list"), n_states = S, n_actions = 2L,
    action_levels = c(0L, 1L)
  )
  util10 <- cbind(-seq_len(S) * 0.05, rep(-1.0, S))

  vfi_cpp <- bellman_operator(util10, P10, beta = 0.9, inner_algo = "vfi",    engine = "cpp")
  how_cpp <- bellman_operator(util10, P10, beta = 0.9, inner_algo = "howard", engine = "cpp")

  expect_true(how_cpp$converged)
  expect_lt(how_cpp$iter, vfi_cpp$iter)
  expect_equal(how_cpp$V, vfi_cpp$V, tolerance = 1e-7)
})

test_that("howard_iterate_cpp returns correct list structure", {
  skip_if_not(ddcm:::.ddcm_rcpp_loaded(), "Rcpp not available")
  P   <- make_P2()
  out <- ddcm:::howard_iterate_cpp(
    P_list = unclass(P), util = make_util2(),
    V_init = rep(0, 2), beta = 0.9
  )
  expect_named(out, c("V", "EV", "ccp", "iter", "tol_achieved", "converged"))
  expect_length(out$V, 2L)
  expect_equal(dim(out$EV),  c(2L, 2L))
  expect_equal(dim(out$ccp), c(2L, 2L))
  expect_true(is.integer(out$iter) || is.numeric(out$iter))
  expect_true(out$converged)
})


# ── bellman_finite() engine dispatch ─────────────────────────────────────────

test_that("bellman_finite(engine='auto') returns correct structure", {
  P    <- make_P2()
  util <- make_util2()
  out  <- bellman_finite(util, P, beta = 0.9, T = 5L, engine = "auto")
  expect_named(out, c("V", "ccp", "EV"))
  expect_equal(dim(out$V), c(2L, 5L))
  expect_length(out$ccp, 5L)
})

test_that("bellman_finite(engine='cpp') matches engine='r'", {
  skip_if_no_cpp()
  P    <- make_P2()
  util <- make_util2()
  r_out   <- bellman_finite(util, P, beta = 0.9, T = 5L, engine = "r")
  cpp_out <- bellman_finite(util, P, beta = 0.9, T = 5L, engine = "cpp")
  expect_equal(cpp_out$V,      r_out$V,      tolerance = 1e-8)
  expect_equal(cpp_out$ccp[[1]], r_out$ccp[[1]], tolerance = 1e-8)
})


# ── Solver integration: engine param threads through to nfxp/ccp ──────────────

# Minimal Rust-style fixture (5 states, faster than the full 10-state test)
rust5 <- local({
  set.seed(42L)
  S <- 5L; beta <- 0.9; th1 <- 0.05; RC <- 1.0; p_inc <- 0.6
  rows0 <- c(); cols0 <- c(); vals0 <- c()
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
  P  <- structure(list("0" = P0, "1" = P1),
                  class = c("ddcm_transitions", "list"),
                  n_states = S, n_actions = 2L, action_levels = c(0L, 1L))
  util_fn <- function(theta, S, K) {
    u <- matrix(0.0, S, K)
    u[, 1L] <- -theta[1L] * seq_len(S)
    u[, 2L] <- -theta[2L] - theta[1L]
    u
  }
  bel  <- bellman_operator(
    util_fn(c(th1, RC), S, 2L), P, beta, engine = "r"
  )
  ccp_true <- bel$ccp
  sim <- lapply(seq_len(30L), function(i) {
    s_cur <- 1L
    states <- integer(20L); actions <- integer(20L)
    for (t in seq_len(20L)) {
      states[t]  <- s_cur
      p_rep      <- ccp_true[s_cur, 2L]
      a_cur      <- if (stats::runif(1L) < p_rep) 1L else 0L
      actions[t] <- a_cur
      if (a_cur == 1L) s_cur <- 1L else
        s_cur <- if (stats::runif(1L) < p_inc) min(s_cur + 1L, S) else s_cur
    }
    data.table::data.table(id = i, t = seq_len(20L),
                           state_id = states, action = actions)
  })
  list(dt = data.table::rbindlist(sim), P = P, S = S, beta = beta,
       util_fn = util_fn, theta_init = c(theta1 = 0.1, RC = 0.5))
})

test_that("nfxp_solve() accepts engine='r' and converges", {
  out <- nfxp_solve(
    dt         = rust5$dt,
    P          = rust5$P,
    util_fn    = rust5$util_fn,
    theta_init = rust5$theta_init,
    beta       = rust5$beta,
    action_var = "action",
    lower      = c(0.001, 0.001),
    opts       = bellman_opts(engine = "r")
  )
  expect_s3_class(out, "ddcm_nfxp")
  expect_true(out$converged)
})

test_that("nfxp_solve() accepts engine='auto'", {
  out <- nfxp_solve(
    dt         = rust5$dt,
    P          = rust5$P,
    util_fn    = rust5$util_fn,
    theta_init = rust5$theta_init,
    beta       = rust5$beta,
    action_var = "action",
    lower      = c(0.001, 0.001),
    opts       = bellman_opts(engine = "auto")
  )
  expect_s3_class(out, "ddcm_nfxp")
})

test_that("nfxp_solve(engine='cpp') and engine='r' agree on theta (tol 0.05)", {
  skip_if_no_cpp()
  r_out <- nfxp_solve(
    dt = rust5$dt, P = rust5$P, util_fn = rust5$util_fn,
    theta_init = rust5$theta_init, beta = rust5$beta,
    action_var = "action", lower = c(0.001, 0.001),
    opts = bellman_opts(engine = "r")
  )
  cpp_out <- nfxp_solve(
    dt = rust5$dt, P = rust5$P, util_fn = rust5$util_fn,
    theta_init = rust5$theta_init, beta = rust5$beta,
    action_var = "action", lower = c(0.001, 0.001),
    opts = bellman_opts(engine = "cpp")
  )
  expect_equal(cpp_out$theta, r_out$theta, tolerance = 0.05)
})

test_that("ccp_solve() accepts engine='auto'", {
  out <- ccp_solve(
    dt         = rust5$dt,
    P          = rust5$P,
    util_fn    = rust5$util_fn,
    theta_init = rust5$theta_init,
    beta       = rust5$beta,
    action_var = "action",
    lower      = c(0.001, 0.001),
    engine     = "auto"
  )
  expect_s3_class(out, "ddcm_ccp")
})

test_that("nfxp_solve() accepts inner_algo='howard'", {
  out <- nfxp_solve(
    dt         = rust5$dt,
    P          = rust5$P,
    util_fn    = rust5$util_fn,
    theta_init = rust5$theta_init,
    beta       = rust5$beta,
    action_var = "action",
    lower      = c(0.001, 0.001),
    opts       = bellman_opts(inner_algo = "howard", engine = "r")
  )
  expect_s3_class(out, "ddcm_nfxp")
  expect_true(out$converged)
})


# ── pack_transitions_cpp / bellman_prebuilt_cpp / howard_prebuilt_cpp ─────────

test_that("pack_transitions_cpp() returns an externalptr", {
  skip_if_no_cpp()
  P     <- make_P2()
  cache <- ddcm:::pack_transitions_cpp(unclass(P))
  expect_type(cache, "externalptr")
})

test_that("bellman_prebuilt_cpp() matches bellman_iterate_cpp() (V and EV)", {
  skip_if_no_cpp()
  P     <- make_P2()
  util  <- make_util2()
  V0    <- rep(0.0, 2L)
  cache <- ddcm:::pack_transitions_cpp(unclass(P))

  res_pre <- ddcm:::bellman_prebuilt_cpp(cache, util, V0, beta = 0.9,
                                   tol = 1e-10, max_iter = 10000L)
  res_reg <- ddcm:::bellman_iterate_cpp(unclass(P), util, V0, 0.9, 1e-10, 10000L)
  expect_equal(res_pre$V,  res_reg$V,  tolerance = 1e-8)
  expect_equal(res_pre$EV, res_reg$EV, tolerance = 1e-8)
  expect_true(res_pre$converged)
})

test_that("howard_prebuilt_cpp() matches howard_iterate_cpp() (V)", {
  skip_if_no_cpp()
  P     <- make_P2()
  util  <- make_util2()
  V0    <- rep(0.0, 2L)
  cache <- ddcm:::pack_transitions_cpp(unclass(P))

  res_pre <- ddcm:::howard_prebuilt_cpp(cache, util, V0, beta = 0.9,
                                  tol = 1e-10, max_iter = 500L)
  res_reg <- ddcm:::howard_iterate_cpp(unclass(P), util, V0, 0.9, 1e-10, 500L)
  expect_equal(res_pre$V, res_reg$V, tolerance = 1e-8)
  expect_true(res_pre$converged)
})

test_that("bellman_prebuilt_cpp() large-state (S>50) path converges", {
  skip_if_no_cpp()
  S    <- 60L
  P_sp <- Matrix::sparseMatrix(
    i = seq_len(S), j = c(seq(2L, S), 1L), x = rep(1.0, S), dims = c(S, S)
  )
  P60 <- structure(
    list("0" = P_sp, "1" = P_sp * 0.5 + Matrix::Diagonal(S, 0.5)),
    class = c("ddcm_transitions", "list"), n_states = S, n_actions = 2L,
    action_levels = c(0L, 1L)
  )
  util60 <- cbind(-seq_len(S) * 0.02, rep(-2.0, S))
  cache  <- ddcm:::pack_transitions_cpp(unclass(P60))
  res    <- ddcm:::bellman_prebuilt_cpp(cache, util60, rep(0.0, S),
                                  beta = 0.9, tol = 1e-6, max_iter = 5000L)
  expect_length(res$V, S)
  expect_true(res$converged)
})

test_that("howard_prebuilt_cpp() large-state (S>50) path converges", {
  skip_if_no_cpp()
  S    <- 60L
  P_sp <- Matrix::sparseMatrix(
    i = seq_len(S), j = c(seq(2L, S), 1L), x = rep(1.0, S), dims = c(S, S)
  )
  P60 <- structure(
    list("0" = P_sp, "1" = P_sp * 0.5 + Matrix::Diagonal(S, 0.5)),
    class = c("ddcm_transitions", "list"), n_states = S, n_actions = 2L,
    action_levels = c(0L, 1L)
  )
  util60 <- cbind(-seq_len(S) * 0.02, rep(-2.0, S))
  cache  <- ddcm:::pack_transitions_cpp(unclass(P60))
  res    <- ddcm:::howard_prebuilt_cpp(cache, util60, rep(0.0, S),
                                 beta = 0.9, tol = 1e-6, max_iter = 500L)
  expect_length(res$V, S)
  expect_true(res$converged)
})


# ── emax_normal_cpp / emax_mc_cpp / ccp_normal_cpp ───────────────────────────

test_that("emax_normal_cpp() returns numeric vector of correct length", {
  skip_if_no_cpp()
  set.seed(1L)
  K <- 3L; S <- 5L
  v <- matrix(rnorm(S * K), nrow = S, ncol = K)
  em <- ddcm:::emax_normal_cpp(v, R = 500L, sigma = 1.0, seed = 42L)
  expect_length(em, S)
  expect_true(is.numeric(em))
  expect_true(all(em >= apply(v, 1L, max)))  # Emax >= max utility
})

test_that("emax_normal_cpp() is monotone in sigma", {
  skip_if_no_cpp()
  set.seed(2L)
  K <- 2L; S <- 4L
  v  <- matrix(rnorm(S * K), nrow = S, ncol = K)
  em_lo <- ddcm:::emax_normal_cpp(v, R = 1000L, sigma = 0.5, seed = 10L)
  em_hi <- ddcm:::emax_normal_cpp(v, R = 1000L, sigma = 2.0, seed = 10L)
  # Higher sigma → larger expected maximum
  expect_true(all(em_hi >= em_lo - 1e-6))
})

test_that("emax_mc_cpp() with pre-supplied draws returns correct-length output", {
  skip_if_no_cpp()
  set.seed(3L)
  K <- 2L; S <- 4L; R <- 200L
  v     <- matrix(rnorm(S * K), nrow = S, ncol = K)
  draws <- matrix(rnorm(R * K), nrow = R, ncol = K)
  em    <- ddcm:::emax_mc_cpp(v, draws)
  expect_length(em, S)
  expect_true(is.numeric(em))
  expect_true(all(em >= apply(v, 1L, max) - 1e-6))
})

test_that("emax_mc_cpp() agrees with emax_normal_cpp() within MC tolerance", {
  skip_if_no_cpp()
  set.seed(4L)
  K <- 2L; S <- 3L; R <- 5000L
  v     <- matrix(c(0.5, -0.5, 0.2, -0.3, 0.1, 0.0), nrow = S)
  draws <- matrix(rnorm(R * K), nrow = R, ncol = K)
  em_mc     <- ddcm:::emax_mc_cpp(v, draws)
  em_normal <- ddcm:::emax_normal_cpp(v, R = R, sigma = 1.0, seed = 4L)
  # Both are MC estimates — should agree within ~0.15
  expect_equal(em_mc, em_normal, tolerance = 0.15)
})

test_that("ccp_normal_cpp() returns row-stochastic matrix", {
  skip_if_no_cpp()
  set.seed(5L)
  K <- 3L; S <- 5L
  v <- matrix(rnorm(S * K), nrow = S, ncol = K)
  p <- ddcm:::ccp_normal_cpp(v, R = 500L, sigma = 1.0, seed = 42L)
  expect_equal(dim(p), c(S, K))
  expect_equal(rowSums(p), rep(1.0, S), tolerance = 1e-6)
  expect_true(all(p >= 0))
})
