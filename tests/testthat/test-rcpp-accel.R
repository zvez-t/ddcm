# Tests for the Phase-4 acceleration methods — C++ (Rcpp) implementations.
#
# Mirror of test-bellman-accel.R but calling *_iterate_cpp() directly plus
# checking that bellman_operator(..., engine="cpp") routes correctly.

library(Matrix)

# ── Skip if C++ is unavailable ────────────────────────────────────────────────

skip_if_no_cpp <- function() {
  skip_if_not(
    exists("bellman_iterate_cpp", where = asNamespace("ddcm")),
    message = "Rcpp symbols not available — skipping C++ acceleration tests"
  )
}

# ── Shared fixtures (identical to test-bellman-accel.R) ─────────────────────

make_P2 <- function() {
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
make_util2 <- function() matrix(c(0, 0, -1, -1), nrow = 2L, ncol = 2L)

make_P20 <- function() {
  S  <- 20L
  p  <- 0.7
  P0 <- Matrix::sparseMatrix(
    i = c(seq_len(S - 1L), seq_len(S - 1L), S),
    j = c(seq_len(S - 1L), 2L:S, S),
    x = c(rep(1 - p, S - 1L), rep(p, S - 1L), 1.0),
    dims = c(S, S)
  )
  P1 <- Matrix::sparseMatrix(
    i = seq_len(S), j = rep(1L, S), x = rep(1.0, S), dims = c(S, S)
  )
  structure(
    list("0" = P0, "1" = P1),
    class         = c("ddcm_transitions", "list"),
    n_states      = S,
    n_actions     = 2L,
    action_levels = c(0L, 1L)
  )
}
make_util20 <- function() {
  S <- 20L
  matrix(c(-0.05 * seq_len(S), rep(-1.05, S)), nrow = S, ncol = 2L)
}

# Reference: VFI via C++ backend
ref2_cpp <- function() {
  bellman_operator(make_util2(), make_P2(), beta = 0.9, engine = "cpp",
                   inner_algo = "vfi")
}
ref20_cpp <- function() {
  bellman_operator(make_util20(), make_P20(), beta = 0.9, engine = "cpp",
                   inner_algo = "vfi")
}

# Helper: call a *_iterate_cpp function and return check info
check_cpp_fn <- function(fn, util, P, V_ref, beta = 0.9, tol = 1e-9, ...) {
  P_raw <- unclass(P)
  V_init <- numeric(nrow(util))
  out <- fn(P_list = P_raw, util = util, V_init = V_init,
            beta = beta, tol = tol, max_iter = 10000L, warn = TRUE, ...)
  list(
    converged = out$converged,
    sup_norm  = max(abs(out$V - V_ref)),
    row_sums  = all(abs(rowSums(out$ccp) - 1) < 1e-10),
    iter      = out$iter
  )
}

# ── 1. Aitken (C++) ───────────────────────────────────────────────────────────

test_that("aitken_iterate_cpp() converges to VFI fixed point (2-state)", {
  skip_if_no_cpp()
  ref <- ref2_cpp()
  res <- check_cpp_fn(ddcm:::aitken_iterate_cpp,
                      make_util2(), make_P2(), ref$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
  expect_true(res$row_sums)
})

test_that("aitken_iterate_cpp() converges on 20-state problem", {
  skip_if_no_cpp()
  ref <- ref20_cpp()
  res <- check_cpp_fn(ddcm:::aitken_iterate_cpp,
                      make_util20(), make_P20(), ref$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
})

test_that("aitken_iterate_cpp() matches R aitken to 1e-8", {
  skip_if_no_cpp()
  P2 <- make_P2(); U2 <- make_util2()
  out_r   <- ddcm:::bellman_aitken_r(U2, P2, beta = 0.9)
  out_cpp <- ddcm:::aitken_iterate_cpp(
    P_list = unclass(P2), util = U2, V_init = numeric(2L),
    beta = 0.9, tol = 1e-9, max_iter = 10000L, warn = TRUE)
  expect_equal(out_r$V, out_cpp$V, tolerance = 1e-8)
})

# ── 2. Steffensen (C++) ───────────────────────────────────────────────────────

test_that("steffensen_iterate_cpp() converges to VFI fixed point (2-state)", {
  skip_if_no_cpp()
  ref <- ref2_cpp()
  res <- check_cpp_fn(ddcm:::steffensen_iterate_cpp,
                      make_util2(), make_P2(), ref$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
  expect_true(res$row_sums)
})

test_that("steffensen_iterate_cpp() converges on 20-state problem", {
  skip_if_no_cpp()
  ref <- ref20_cpp()
  res <- check_cpp_fn(ddcm:::steffensen_iterate_cpp,
                      make_util20(), make_P20(), ref$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
})

test_that("steffensen_iterate_cpp() matches R steffensen to 1e-8", {
  skip_if_no_cpp()
  P2 <- make_P2(); U2 <- make_util2()
  out_r   <- ddcm:::bellman_steffensen_r(U2, P2, beta = 0.9)
  out_cpp <- ddcm:::steffensen_iterate_cpp(
    P_list = unclass(P2), util = U2, V_init = numeric(2L),
    beta = 0.9, tol = 1e-9, max_iter = 10000L, warn = TRUE)
  expect_equal(out_r$V, out_cpp$V, tolerance = 1e-8)
})

# ── 3. SQUAREM (C++) ─────────────────────────────────────────────────────────

test_that("squarem_iterate_cpp() converges to VFI fixed point (2-state)", {
  skip_if_no_cpp()
  ref <- ref2_cpp()
  res <- check_cpp_fn(ddcm:::squarem_iterate_cpp,
                      make_util2(), make_P2(), ref$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
  expect_true(res$row_sums)
})

test_that("squarem_iterate_cpp() converges on 20-state problem", {
  skip_if_no_cpp()
  ref <- ref20_cpp()
  res <- check_cpp_fn(ddcm:::squarem_iterate_cpp,
                      make_util20(), make_P20(), ref$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
})

test_that("squarem_iterate_cpp() fewer iterations than plain VFI C++ (20-state)", {
  skip_if_no_cpp()
  P20 <- make_P20(); U20 <- make_util20()
  P_raw <- unclass(P20); V0 <- numeric(20L)
  out_vfi <- ddcm:::bellman_iterate_cpp(P_list = P_raw, util = U20,
               V_init = V0, beta = 0.9, tol = 1e-9, max_iter = 10000L,
               warn = TRUE)
  out_sqr <- ddcm:::squarem_iterate_cpp(P_list = P_raw, util = U20,
               V_init = V0, beta = 0.9, tol = 1e-9, max_iter = 10000L,
               warn = TRUE)
  expect_lt(out_sqr$iter, out_vfi$iter)
})

test_that("squarem_iterate_cpp() matches R squarem to 1e-8", {
  skip_if_no_cpp()
  P2 <- make_P2(); U2 <- make_util2()
  out_r   <- ddcm:::bellman_squarem_r(U2, P2, beta = 0.9)
  out_cpp <- ddcm:::squarem_iterate_cpp(
    P_list = unclass(P2), util = U2, V_init = numeric(2L),
    beta = 0.9, tol = 1e-9, max_iter = 10000L, warn = TRUE)
  expect_equal(out_r$V, out_cpp$V, tolerance = 1e-8)
})

# ── 4. Anderson mixing (C++) ──────────────────────────────────────────────────

test_that("anderson_iterate_cpp() converges to VFI fixed point (2-state)", {
  skip_if_no_cpp()
  ref <- ref2_cpp()
  res <- check_cpp_fn(ddcm:::anderson_iterate_cpp,
                      make_util2(), make_P2(), ref$V, m = 5L)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
  expect_true(res$row_sums)
})

test_that("anderson_iterate_cpp() converges on 20-state problem (m=5)", {
  skip_if_no_cpp()
  ref <- ref20_cpp()
  res <- check_cpp_fn(ddcm:::anderson_iterate_cpp,
                      make_util20(), make_P20(), ref$V, m = 5L)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
})

test_that("anderson_iterate_cpp() accepts m=1 (secant) without error", {
  skip_if_no_cpp()
  P2 <- make_P2(); U2 <- make_util2()
  expect_no_error(
    ddcm:::anderson_iterate_cpp(P_list = unclass(P2), util = U2,
      V_init = numeric(2L), beta = 0.9, tol = 1e-9, max_iter = 5000L,
      warn = TRUE, m = 1L)
  )
})

# ── 5. Epsilon / Shanks (C++) ─────────────────────────────────────────────────

test_that("epsilon_iterate_cpp() converges to VFI fixed point (2-state)", {
  skip_if_no_cpp()
  ref <- ref2_cpp()
  res <- check_cpp_fn(ddcm:::epsilon_iterate_cpp,
                      make_util2(), make_P2(), ref$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
  expect_true(res$row_sums)
})

test_that("epsilon_iterate_cpp() converges on 20-state problem", {
  skip_if_no_cpp()
  ref <- ref20_cpp()
  res <- check_cpp_fn(ddcm:::epsilon_iterate_cpp,
                      make_util20(), make_P20(), ref$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
})

# ── 6. Newton-MPI (C++) ───────────────────────────────────────────────────────

test_that("newton_mpi_iterate_cpp() converges to VFI fixed point (2-state)", {
  skip_if_no_cpp()
  ref <- ref2_cpp()
  res <- check_cpp_fn(ddcm:::newton_mpi_iterate_cpp,
                      make_util2(), make_P2(), ref$V, k_eval = 20L)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
  expect_true(res$row_sums)
})

test_that("newton_mpi_iterate_cpp() converges on 20-state problem", {
  skip_if_no_cpp()
  ref <- ref20_cpp()
  res <- check_cpp_fn(ddcm:::newton_mpi_iterate_cpp,
                      make_util20(), make_P20(), ref$V, k_eval = 20L)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
})

test_that("newton_mpi_iterate_cpp() k_eval=1 matches VFI (same operations)", {
  skip_if_no_cpp()
  P20 <- make_P20(); U20 <- make_util20()
  P_raw <- unclass(P20); V0 <- numeric(20L)
  out_mpi <- ddcm:::newton_mpi_iterate_cpp(P_list = P_raw, util = U20,
               V_init = V0, beta = 0.9, tol = 1e-9, max_iter = 10000L,
               warn = TRUE, k_eval = 1L)
  out_vfi <- ddcm:::bellman_iterate_cpp(P_list = P_raw, util = U20,
               V_init = V0, beta = 0.9, tol = 1e-9, max_iter = 10000L,
               warn = TRUE)
  expect_equal(out_mpi$V, out_vfi$V, tolerance = 1e-6)
})

# ── 7. SOR / Gauss-Seidel (C++) ───────────────────────────────────────────────

test_that("sor_iterate_cpp() converges to VFI fixed point (2-state)", {
  skip_if_no_cpp()
  ref <- ref2_cpp()
  res <- check_cpp_fn(ddcm:::sor_iterate_cpp,
                      make_util2(), make_P2(), ref$V, omega = 1.0)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
  expect_true(res$row_sums)
})

test_that("sor_iterate_cpp() converges with omega=1.5 on 20-state problem", {
  skip_if_no_cpp()
  ref <- ref20_cpp()
  res <- check_cpp_fn(ddcm:::sor_iterate_cpp,
                      make_util20(), make_P20(), ref$V, omega = 1.5)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
})

test_that("sor_iterate_cpp() matches R SOR to 1e-8 (omega=1.0)", {
  skip_if_no_cpp()
  P2 <- make_P2(); U2 <- make_util2()
  out_r <- ddcm:::bellman_sor_r(U2, P2, beta = 0.9, omega = 1.0)
  out_c <- ddcm:::sor_iterate_cpp(P_list = unclass(P2), util = U2,
             V_init = numeric(2L), beta = 0.9, tol = 1e-9, max_iter = 10000L,
             warn = TRUE, omega = 1.0)
  expect_equal(out_r$V, out_c$V, tolerance = 1e-8)
})

# ── 8. Randomised async (C++) ─────────────────────────────────────────────────

test_that("randomized_iterate_cpp() converges to VFI fixed point (frac=1)", {
  skip_if_no_cpp()
  ref <- ref2_cpp()
  res <- check_cpp_fn(ddcm:::randomized_iterate_cpp,
                      make_util2(), make_P2(), ref$V, frac = 1.0, seed = 1L)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
  expect_true(res$row_sums)
})

test_that("randomized_iterate_cpp() converges on 20-state problem (frac=0.5)", {
  skip_if_no_cpp()
  ref <- ref20_cpp()
  res <- check_cpp_fn(ddcm:::randomized_iterate_cpp,
                      make_util20(), make_P20(), ref$V, frac = 0.5, seed = 42L)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
})

test_that("randomized_iterate_cpp() reproducible with same seed", {
  skip_if_no_cpp()
  P20 <- make_P20(); U20 <- make_util20()
  P_raw <- unclass(P20); V0 <- numeric(20L)
  out1 <- ddcm:::randomized_iterate_cpp(P_list = P_raw, util = U20,
            V_init = V0, beta = 0.9, tol = 1e-9, max_iter = 10000L,
            warn = TRUE, frac = 0.3, seed = 123L)
  out2 <- ddcm:::randomized_iterate_cpp(P_list = P_raw, util = U20,
            V_init = V0, beta = 0.9, tol = 1e-9, max_iter = 10000L,
            warn = TRUE, frac = 0.3, seed = 123L)
  expect_equal(out1$V, out2$V, tolerance = 1e-12)
})

# ── 9. Multigrid (C++) ────────────────────────────────────────────────────────

test_that("multigrid_iterate_cpp() converges to VFI fixed point (2-state)", {
  skip_if_no_cpp()
  ref <- ref2_cpp()
  res <- check_cpp_fn(ddcm:::multigrid_iterate_cpp,
                      make_util2(), make_P2(), ref$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
  expect_true(res$row_sums)
})

test_that("multigrid_iterate_cpp() converges on 20-state problem", {
  skip_if_no_cpp()
  ref <- ref20_cpp()
  res <- check_cpp_fn(ddcm:::multigrid_iterate_cpp,
                      make_util20(), make_P20(), ref$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
})

test_that("multigrid_iterate_cpp() accepts n_coarse parameter", {
  skip_if_no_cpp()
  P20 <- make_P20(); U20 <- make_util20()
  expect_no_error(
    ddcm:::multigrid_iterate_cpp(P_list = unclass(P20), util = U20,
      V_init = numeric(20L), beta = 0.9, tol = 1e-9, max_iter = 10000L,
      warn = TRUE, n_coarse = 4L, coarse_tol = 1e-6)
  )
})

# ── 10. Monotone Concavity (C++) ─────────────────────────────────────────────

test_that("concave_monotone_iterate_cpp() converges to VFI fixed point (2-state)", {
  skip_if_no_cpp()
  ref <- ref2_cpp()
  res <- check_cpp_fn(ddcm:::concave_monotone_iterate_cpp,
                      make_util2(), make_P2(), ref$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
  expect_true(res$row_sums)
})

test_that("concave_monotone_iterate_cpp() converges on 20-state problem", {
  skip_if_no_cpp()
  ref <- ref20_cpp()
  res <- check_cpp_fn(ddcm:::concave_monotone_iterate_cpp,
                      make_util20(), make_P20(), ref$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
})

# ── bellman_operator(..., engine="cpp") dispatch ──────────────────────────────

test_that("bellman_operator() routes to every new inner_algo without error (cpp)", {
  skip_if_no_cpp()
  new_algos <- c("aitken", "steffensen", "squarem", "anderson",
                 "epsilon", "newton_mpi", "sor", "randomized",
                 "multigrid", "concave_monotone")
  ref <- ref20_cpp()
  for (algo in new_algos) {
    out <- bellman_operator(make_util20(), make_P20(), beta = 0.9,
                             engine = "cpp", inner_algo = algo)
    expect_named(out, c("V", "EV", "ccp", "iter", "tol_achieved", "converged"),
                 label = paste0("cpp: inner_algo = ", algo))
    expect_true(out$converged, label = paste0("cpp converged: ", algo))
    expect_lt(max(abs(out$V - ref$V)), 1e-5,
              label = paste0("cpp fixed-point: ", algo))
  }
})

test_that("bellman_operator() cpp and r engines agree to 1e-8 for every algo", {
  skip_if_no_cpp()
  comparable_algos <- c("aitken", "steffensen", "squarem", "anderson",
                        "epsilon", "newton_mpi", "sor", "concave_monotone")
  for (algo in comparable_algos) {
    out_r <- bellman_operator(make_util20(), make_P20(), beta = 0.9,
                               engine = "r", inner_algo = algo)
    out_c <- bellman_operator(make_util20(), make_P20(), beta = 0.9,
                               engine = "cpp", inner_algo = algo)
    expect_equal(out_r$V, out_c$V, tolerance = 1e-8,
                 label = paste0("r vs cpp V: ", algo))
  }
})

# ── Return structure invariants ───────────────────────────────────────────────

test_that("all cpp acceleration functions return the required named list", {
  skip_if_no_cpp()
  cpp_fns <- list(
    aitken_iterate_cpp           = ddcm:::aitken_iterate_cpp,
    steffensen_iterate_cpp       = ddcm:::steffensen_iterate_cpp,
    squarem_iterate_cpp          = ddcm:::squarem_iterate_cpp,
    anderson_iterate_cpp         = function(...) ddcm:::anderson_iterate_cpp(..., m = 5L),
    epsilon_iterate_cpp          = ddcm:::epsilon_iterate_cpp,
    newton_mpi_iterate_cpp       = function(...) ddcm:::newton_mpi_iterate_cpp(..., k_eval = 20L),
    sor_iterate_cpp              = function(...) ddcm:::sor_iterate_cpp(..., omega = 1.0),
    randomized_iterate_cpp       = function(...) ddcm:::randomized_iterate_cpp(..., frac = 1.0, seed = 1L),
    multigrid_iterate_cpp        = ddcm:::multigrid_iterate_cpp,
    concave_monotone_iterate_cpp = ddcm:::concave_monotone_iterate_cpp
  )
  required <- c("V", "EV", "ccp", "iter", "tol_achieved", "converged")
  P2 <- make_P2(); U2 <- make_util2()
  for (nm in names(cpp_fns)) {
    out <- cpp_fns[[nm]](P_list = unclass(P2), util = U2, V_init = numeric(2L),
                         beta = 0.9, tol = 1e-9, max_iter = 10000L, warn = TRUE)
    expect_named(out, required, info = nm)
    expect_equal(length(out$V), 2L,       info = paste0(nm, ": V length"))
    expect_equal(dim(out$ccp), c(2L, 2L), info = paste0(nm, ": ccp dim"))
    expect_type(out$converged, "logical")
  }
})
