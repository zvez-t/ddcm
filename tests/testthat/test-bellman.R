# Tests for the Bellman operator layer:
#   emax_logsum(), compute_ev(), bellman_operator(), bellman_finite()
#
# All tests use a tiny, analytically tractable 2-state / 2-action problem
# so expected values can be verified by hand or by independent derivations.

library(Matrix)

# ── Shared fixtures ───────────────────────────────────────────────────────────

# 2 states, 2 actions.
# Action 0: stay in current state with probability 1.
# Action 1: move to the *other* state with probability 1.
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

# Utility: u(s=1,a=0)=0, u(s=1,a=1)=-1, u(s=2,a=0)=0, u(s=2,a=1)=-1
# (symmetric: the optimal policy is "stay")
make_util2 <- function() matrix(c(0, 0, -1, -1), nrow = 2L, ncol = 2L)

# ── emax_logsum() ─────────────────────────────────────────────────────────────

test_that("emax_logsum() satisfies the logit Emax identity on a known case", {
  # v = [0, 0]: emax = log(2) + gamma
  v <- matrix(c(0, 0, 0, 0), nrow = 2L)
  em <- ddcm:::emax_logsum(v)
  expected <- log(2) + 0.5772156649015329
  expect_equal(em, c(expected, expected), tolerance = 1e-12)
})

test_that("emax_logsum() is strictly greater than the column-wise max", {
  v  <- matrix(c(1, 3, 2, 4), nrow = 2L)
  em <- ddcm:::emax_logsum(v)
  expect_true(all(em > apply(v, 1L, max)))
})

test_that("emax_logsum() is numerically stable for large v differences", {
  v  <- matrix(c(0, 0, 1000, 1000), nrow = 2L)
  em <- ddcm:::emax_logsum(v)
  expect_false(any(is.infinite(em)))
  expect_false(anyNA(em))
})

# ── compute_ev() ─────────────────────────────────────────────────────────────

test_that("compute_ev() gives correct EV for identity-transition matrices", {
  P <- make_P2()
  V <- c(10.0, 20.0)
  EV <- ddcm:::compute_ev(P, V)
  # P[[0]] = identity  → EV[s,0] = V[s]
  expect_equal(EV[1, 1], 10.0)
  expect_equal(EV[2, 1], 20.0)
  # P[[1]] = swap      → EV[s,1] = V[other]
  expect_equal(EV[1, 2], 20.0)
  expect_equal(EV[2, 2], 10.0)
})

test_that("compute_ev() returns an S x K matrix", {
  P  <- make_P2()
  V  <- c(1.0, 2.0)
  EV <- ddcm:::compute_ev(P, V)
  expect_true(is.matrix(EV))
  expect_equal(dim(EV), c(2L, 2L))
})

# ── bellman_operator() ────────────────────────────────────────────────────────

test_that("bellman_operator() converges on a simple 2-state problem", {
  out <- bellman_operator(make_util2(), make_P2(), beta = 0.9)
  expect_true(out$converged)
  expect_lt(out$tol_achieved, 1e-9)
})

test_that("bellman_operator() returns correct structure", {
  out <- bellman_operator(make_util2(), make_P2(), beta = 0.9)
  expect_named(out, c("V", "EV", "ccp", "iter", "tol_achieved", "converged"))
  expect_length(out$V, 2L)
  expect_equal(dim(out$ccp), c(2L, 2L))
  expect_equal(dim(out$EV),  c(2L, 2L))
})

test_that("bellman_operator() CCP rows sum to 1", {
  out <- bellman_operator(make_util2(), make_P2(), beta = 0.9)
  expect_equal(rowSums(out$ccp), c(1, 1), tolerance = 1e-12)
})

test_that("bellman_operator() satisfies the fixed-point property V = T(V)", {
  # After convergence, applying T once more should not change V
  out  <- bellman_operator(make_util2(), make_P2(), beta = 0.9)
  out2 <- bellman_operator(make_util2(), make_P2(), beta = 0.9,
                            V_init = out$V, tol = 1e-14)
  expect_equal(out2$V, out$V, tolerance = 1e-8)
})

test_that("bellman_operator() V is symmetric for a symmetric problem", {
  # The 2-state problem is fully symmetric: V(1) must equal V(2)
  out <- bellman_operator(make_util2(), make_P2(), beta = 0.9)
  expect_equal(out$V[1], out$V[2], tolerance = 1e-8)
})

test_that("bellman_operator() V is monotone in beta (higher beta -> higher V)", {
  out_lo <- bellman_operator(make_util2(), make_P2(), beta = 0.5)
  out_hi <- bellman_operator(make_util2(), make_P2(), beta = 0.95)
  # With non-negative utilities, higher beta means higher value everywhere
  # (the 'stay' action gives u=0 forever — V = emax([0, -1 + beta*V[2]]))
  # Just check the ordering holds for both states
  expect_true(all(out_hi$V >= out_lo$V))
})

test_that("bellman_operator() V_init does not affect the fixed point", {
  out_zero <- bellman_operator(make_util2(), make_P2(), beta = 0.9)
  out_hot  <- bellman_operator(make_util2(), make_P2(), beta = 0.9,
                                V_init = rep(1000.0, 2L))
  expect_equal(out_zero$V, out_hot$V, tolerance = 1e-6)
})

test_that("bellman_operator() warns and still returns when max_iter is tiny", {
  expect_warning(
    out <- bellman_operator(make_util2(), make_P2(), beta = 0.9,
                             max_iter = 2L, inner_algo = "vfi"),
    regexp = "did not converge"
  )
  expect_false(out$converged)
})

test_that("bellman_operator() errors on dimension mismatch between util and P", {
  util_bad <- matrix(0.0, nrow = 3L, ncol = 2L)   # 3 states != P's 2
  expect_error(
    bellman_operator(util_bad, make_P2(), beta = 0.9),
    class = "ddcm_error"
  )
})

test_that("bellman_operator() errors on wrong number of action matrices", {
  util_bad <- matrix(0.0, nrow = 2L, ncol = 3L)   # 3 actions != P's 2
  expect_error(
    bellman_operator(util_bad, make_P2(), beta = 0.9),
    class = "ddcm_error"
  )
})

# ── bellman_finite() ──────────────────────────────────────────────────────────

test_that("bellman_finite() returns correct structure for T=5", {
  out <- bellman_finite(make_util2(), make_P2(), beta = 0.9, T = 5L)
  expect_named(out, c("V", "ccp", "EV"))
  expect_equal(dim(out$V), c(2L, 5L))
  expect_length(out$ccp, 5L)
  expect_length(out$EV,  5L)
})

test_that("bellman_finite() CCP rows sum to 1 at every period", {
  out <- bellman_finite(make_util2(), make_P2(), beta = 0.9, T = 4L)
  for (t in seq_len(4L)) {
    expect_equal(rowSums(out$ccp[[t]]), c(1, 1), tolerance = 1e-12,
                 label = paste0("rowSums(ccp[[", t, "]])"))
  }
})

test_that("bellman_finite() with T=1 equals a single Bellman application", {
  # With T=1 and V_terminal=0, V_1 = emax(util + 0)
  out  <- bellman_finite(make_util2(), make_P2(), beta = 0.9, T = 1L)
  util <- make_util2()
  # EV at terminal = 0, so v = util + 0
  expected_V1 <- ddcm:::emax_logsum(util)
  expect_equal(out$V[, 1L], expected_V1, tolerance = 1e-12)
})

test_that("bellman_finite() V converges toward infinite-horizon V as T grows", {
  # For large T, the period-1 value should approach the infinite-horizon value
  out_inf    <- bellman_operator(make_util2(), make_P2(), beta = 0.9)
  out_finite <- bellman_finite(make_util2(), make_P2(), beta = 0.9, T = 300L)
  # Column 1 of out_finite$V is V_1, the earliest period
  expect_equal(out_finite$V[, 1L], out_inf$V,
               tolerance = 1e-4)   # loose tol: T=300 is close but not exact
})

test_that("bellman_finite() accepts a list of utilities", {
  util_list <- replicate(3L, make_util2(), simplify = FALSE)
  out <- bellman_finite(util_list, make_P2(), beta = 0.9, T = 3L)
  expect_equal(dim(out$V), c(2L, 3L))
})

test_that("bellman_finite() errors on wrong T for list util", {
  util_list <- replicate(3L, make_util2(), simplify = FALSE)
  expect_error(
    bellman_finite(util_list, make_P2(), beta = 0.9, T = 5L),
    class = "ddcm_error"
  )
})

test_that("bellman_finite() errors on invalid T", {
  expect_error(bellman_finite(make_util2(), make_P2(), beta = 0.9, T = 0L),
               class = "ddcm_error")
  expect_error(bellman_finite(make_util2(), make_P2(), beta = 0.9, T = -1L),
               class = "ddcm_error")
})
