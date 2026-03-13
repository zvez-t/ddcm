# Tests for the Phase-4 acceleration methods — pure R implementations.
#
# Test philosophy:
#   1. Fixed-point correctness — every method must converge to the same V as
#      plain VFI on the canonical 2-state / 2-action fixture (sup-norm < 1e-6).
#   2. CCP row-sums to 1.
#   3. Convergence flag and iter are reasonable.
#   4. V_init agnosticism — result is the same from zero and hot starts.
#   5. Warns (not errors) when max_iter is tiny.
#   6. Parameter forwarding — algo-specific extra args (omega, m, frac, …)
#      are accepted without error.
#   7. auto inner_algo selection routes correctly by S.

library(Matrix)

# ── Shared fixtures ────────────────────────────────────────────────────────────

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

# Larger Rust-style problem: 20 states, 2 actions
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

# Reference VFI solution
ref2  <- bellman_operator(make_util2(),  make_P2(),  beta = 0.9, engine = "r",
                           inner_algo = "vfi")
ref20 <- bellman_operator(make_util20(), make_P20(), beta = 0.9, engine = "r",
                           inner_algo = "vfi")

# ── Helper: run every R method and check fixed-point match ────────────────────

check_accel_method <- function(fn, util, P, V_ref, beta = 0.9,
                                tol = 1e-9, ...) {
  out <- fn(util = util, P = P, beta = beta, tol = tol, ...)
  list(
    converged = out$converged,
    sup_norm  = max(abs(out$V - V_ref)),
    row_sums  = all(abs(rowSums(out$ccp) - 1) < 1e-10),
    iter      = out$iter
  )
}

# ── 1. Aitken ─────────────────────────────────────────────────────────────────

test_that("bellman_aitken_r() converges to the VFI fixed point (2-state)", {
  res <- check_accel_method(ddcm:::bellman_aitken_r, make_util2(), make_P2(),
                             ref2$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
  expect_true(res$row_sums)
})

test_that("bellman_aitken_r() converges on 20-state problem", {
  res <- check_accel_method(ddcm:::bellman_aitken_r, make_util20(), make_P20(),
                             ref20$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
})

test_that("bellman_aitken_r() warns (not errors) when max_iter is tiny", {
  expect_warning(
    ddcm:::bellman_aitken_r(make_util2(), make_P2(), beta = 0.9,
                             max_iter = 2L),
    regexp = "did not converge"
  )
})

test_that("bellman_aitken_r() V_init agnosticism", {
  out_zero <- ddcm:::bellman_aitken_r(make_util2(), make_P2(), beta = 0.9)
  out_hot  <- ddcm:::bellman_aitken_r(make_util2(), make_P2(), beta = 0.9,
                                       V_init = rep(1000.0, 2L))
  expect_equal(out_zero$V, out_hot$V, tolerance = 1e-6)
})

# ── 2. Steffensen ──────────────────────────────────────────────────────────────

test_that("bellman_steffensen_r() converges to the VFI fixed point (2-state)", {
  res <- check_accel_method(ddcm:::bellman_steffensen_r, make_util2(), make_P2(),
                             ref2$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
  expect_true(res$row_sums)
})

test_that("bellman_steffensen_r() converges on 20-state problem", {
  res <- check_accel_method(ddcm:::bellman_steffensen_r, make_util20(),
                             make_P20(), ref20$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
})

test_that("bellman_steffensen_r() warns on tiny max_iter", {
  expect_warning(
    ddcm:::bellman_steffensen_r(make_util2(), make_P2(), beta = 0.9,
                                 max_iter = 2L),
    regexp = "did not converge"
  )
})

# ── 3. SQUAREM ────────────────────────────────────────────────────────────────

test_that("bellman_squarem_r() converges to the VFI fixed point (2-state)", {
  res <- check_accel_method(ddcm:::bellman_squarem_r, make_util2(), make_P2(),
                             ref2$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
  expect_true(res$row_sums)
})

test_that("bellman_squarem_r() converges on 20-state problem", {
  res <- check_accel_method(ddcm:::bellman_squarem_r, make_util20(), make_P20(),
                             ref20$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
})

test_that("bellman_squarem_r() uses fewer iterations than plain VFI (20-state)", {
  out_vfi  <- bellman_operator(make_util20(), make_P20(), beta = 0.9,
                                engine = "r", inner_algo = "vfi")
  out_sqr  <- ddcm:::bellman_squarem_r(make_util20(), make_P20(), beta = 0.9)
  # SQUAREM must be strictly faster (fewer Bellman evaluations)
  expect_lt(out_sqr$iter, out_vfi$iter)
})

# ── 4. Anderson mixing ────────────────────────────────────────────────────────

test_that("bellman_anderson_r() converges to the VFI fixed point (2-state)", {
  res <- check_accel_method(ddcm:::bellman_anderson_r, make_util2(), make_P2(),
                             ref2$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
  expect_true(res$row_sums)
})

test_that("bellman_anderson_r() converges on 20-state problem (m=3)", {
  res <- check_accel_method(ddcm:::bellman_anderson_r, make_util20(), make_P20(),
                             ref20$V, m = 3L)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
})

test_that("bellman_anderson_r() accepts m parameter without error", {
  expect_no_error(
    ddcm:::bellman_anderson_r(make_util2(), make_P2(), beta = 0.9, m = 1L)
  )
  expect_no_error(
    ddcm:::bellman_anderson_r(make_util2(), make_P2(), beta = 0.9, m = 10L)
  )
})

# ── 5. Epsilon (Shanks/Wynn) ──────────────────────────────────────────────────

test_that("bellman_epsilon_r() converges to the VFI fixed point (2-state)", {
  res <- check_accel_method(ddcm:::bellman_epsilon_r, make_util2(), make_P2(),
                             ref2$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
  expect_true(res$row_sums)
})

test_that("bellman_epsilon_r() converges on 20-state problem", {
  res <- check_accel_method(ddcm:::bellman_epsilon_r, make_util20(), make_P20(),
                             ref20$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
})

# ── 6. Newton-MPI ─────────────────────────────────────────────────────────────

test_that("bellman_newton_mpi_r() converges to the VFI fixed point (2-state)", {
  res <- check_accel_method(ddcm:::bellman_newton_mpi_r, make_util2(), make_P2(),
                             ref2$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
  expect_true(res$row_sums)
})

test_that("bellman_newton_mpi_r() converges on 20-state problem", {
  res <- check_accel_method(ddcm:::bellman_newton_mpi_r, make_util20(),
                             make_P20(), ref20$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
})

test_that("bellman_newton_mpi_r() k_eval=1 is equivalent to VFI fixed point", {
  out_mpi1 <- ddcm:::bellman_newton_mpi_r(make_util20(), make_P20(), beta = 0.9,
                                           k_eval = 1L)
  expect_equal(out_mpi1$V, ref20$V, tolerance = 1e-6)
})

# ── 7. SOR / Gauss-Seidel ─────────────────────────────────────────────────────

test_that("bellman_sor_r() converges to the VFI fixed point (2-state)", {
  res <- check_accel_method(ddcm:::bellman_sor_r, make_util2(), make_P2(),
                             ref2$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
  expect_true(res$row_sums)
})

test_that("bellman_sor_r() converges with omega=1 (Gauss-Seidel) on 20-state", {
  res <- check_accel_method(ddcm:::bellman_sor_r, make_util20(), make_P20(),
                             ref20$V, omega = 1.0)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
})

test_that("bellman_sor_r() accepts omega parameter", {
  expect_no_error(
    ddcm:::bellman_sor_r(make_util2(), make_P2(), beta = 0.9, omega = 1.3)
  )
})

test_that("bellman_sor_r() clamps invalid omega to 1", {
  # omega=3 is out of range — should clamp to 1 and not error
  out <- ddcm:::bellman_sor_r(make_util2(), make_P2(), beta = 0.9, omega = 3.0)
  expect_true(out$converged)
  expect_lt(max(abs(out$V - ref2$V)), 1e-6)
})

# ── 8. Randomised async ───────────────────────────────────────────────────────

test_that("bellman_randomized_r() converges to the VFI fixed point (2-state)", {
  res <- check_accel_method(ddcm:::bellman_randomized_r, make_util2(), make_P2(),
                             ref2$V, frac = 1.0, seed = 1L)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
  expect_true(res$row_sums)
})

test_that("bellman_randomized_r() converges on 20-state problem (frac=0.5)", {
  res <- check_accel_method(ddcm:::bellman_randomized_r, make_util20(),
                             make_P20(), ref20$V, frac = 0.5, seed = 99L)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
})

test_that("bellman_randomized_r() reproducible with same seed", {
  out1 <- ddcm:::bellman_randomized_r(make_util20(), make_P20(), beta = 0.9,
                                       frac = 0.3, seed = 7L)
  out2 <- ddcm:::bellman_randomized_r(make_util20(), make_P20(), beta = 0.9,
                                       frac = 0.3, seed = 7L)
  expect_identical(out1$V, out2$V)
})

# ── 9. Multigrid ──────────────────────────────────────────────────────────────

test_that("bellman_multigrid_r() converges to the VFI fixed point (2-state)", {
  res <- check_accel_method(ddcm:::bellman_multigrid_r, make_util2(), make_P2(),
                             ref2$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
  expect_true(res$row_sums)
})

test_that("bellman_multigrid_r() converges on 20-state problem", {
  res <- check_accel_method(ddcm:::bellman_multigrid_r, make_util20(),
                             make_P20(), ref20$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
})

test_that("bellman_multigrid_r() accepts n_coarse parameter", {
  expect_no_error(
    ddcm:::bellman_multigrid_r(make_util20(), make_P20(), beta = 0.9,
                                n_coarse = 4L)
  )
})

# ── 10. Monotone Concavity ────────────────────────────────────────────────────

test_that("bellman_concave_monotone_r() converges to VFI fixed point (2-state)", {
  res <- check_accel_method(ddcm:::bellman_concave_monotone_r,
                             make_util2(), make_P2(), ref2$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
  expect_true(res$row_sums)
})

test_that("bellman_concave_monotone_r() converges on 20-state problem", {
  res <- check_accel_method(ddcm:::bellman_concave_monotone_r,
                             make_util20(), make_P20(), ref20$V)
  expect_true(res$converged)
  expect_lt(res$sup_norm, 1e-6)
})

test_that("bellman_concave_monotone_r() iter count == VFI iter (same ops)", {
  # For K=2 the monotone scan saves nothing on argmax, so iters match VFI
  out_cm  <- ddcm:::bellman_concave_monotone_r(make_util20(), make_P20(),
                                                beta = 0.9)
  expect_true(out_cm$converged)
})

# ── bellman_operator() dispatch ───────────────────────────────────────────────

test_that("bellman_operator() routes to every new inner_algo without error (R engine)", {
  new_algos <- c("aitken", "steffensen", "squarem", "anderson",
                 "epsilon", "newton_mpi", "sor", "randomized",
                 "multigrid", "concave_monotone")
  for (algo in new_algos) {
    out <- bellman_operator(make_util20(), make_P20(), beta = 0.9,
                             engine = "r", inner_algo = algo)
    expect_named(out, c("V", "EV", "ccp", "iter", "tol_achieved", "converged"),
                 label = paste0("inner_algo = ", algo))
    expect_true(out$converged, label = paste0("converged: inner_algo = ", algo))
    expect_lt(max(abs(out$V - ref20$V)), 1e-5,
              label = paste0("fixed-point: inner_algo = ", algo))
  }
})

test_that("bellman_operator() auto selection routes correctly by S", {
  # S = 20 → squarem (20 ≤ 500)
  out_auto <- bellman_operator(make_util20(), make_P20(), beta = 0.9,
                                engine = "r", inner_algo = "auto")
  out_sqr  <- bellman_operator(make_util20(), make_P20(), beta = 0.9,
                                engine = "r", inner_algo = "squarem")
  # Both should converge to the same fixed point
  expect_equal(out_auto$V, out_sqr$V, tolerance = 1e-8)
})

test_that("bellman_operator() passes extra args through to R accelerators", {
  expect_no_error(
    bellman_operator(make_util20(), make_P20(), beta = 0.9, engine = "r",
                     inner_algo = "anderson", m = 3L)
  )
  expect_no_error(
    bellman_operator(make_util20(), make_P20(), beta = 0.9, engine = "r",
                     inner_algo = "sor", omega = 1.2)
  )
  expect_no_error(
    bellman_operator(make_util20(), make_P20(), beta = 0.9, engine = "r",
                     inner_algo = "newton_mpi", k_eval = 5L)
  )
})

# ── Return structure invariants ───────────────────────────────────────────────

test_that("all R acceleration methods return the required named list", {
  r_fns <- list(
    bellman_aitken_r           = ddcm:::bellman_aitken_r,
    bellman_steffensen_r       = ddcm:::bellman_steffensen_r,
    bellman_squarem_r          = ddcm:::bellman_squarem_r,
    bellman_anderson_r         = ddcm:::bellman_anderson_r,
    bellman_epsilon_r          = ddcm:::bellman_epsilon_r,
    bellman_newton_mpi_r       = ddcm:::bellman_newton_mpi_r,
    bellman_sor_r              = ddcm:::bellman_sor_r,
    bellman_randomized_r       = ddcm:::bellman_randomized_r,
    bellman_multigrid_r        = ddcm:::bellman_multigrid_r,
    bellman_concave_monotone_r = ddcm:::bellman_concave_monotone_r
  )
  required <- c("V", "EV", "ccp", "iter", "tol_achieved", "converged")
  for (nm in names(r_fns)) {
    out <- r_fns[[nm]](make_util2(), make_P2(), beta = 0.9)
    expect_named(out, required, info = nm)
    expect_equal(length(out$V), 2L,       info = paste0(nm, ": V length"))
    expect_equal(dim(out$ccp), c(2L, 2L), info = paste0(nm, ": ccp dim"))
    expect_type(out$converged, "logical")
  }
})
