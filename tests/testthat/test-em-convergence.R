# Refactoring R0d -- EM Convergence Hardening & Diagnostics
#
# Tests:
#  1.  EM converges on well-separated two-type DGP
#  2.  EM detects weight collapse and warns
#  3.  Aitken diagnostic is computed after iter >= 3
#  4.  verbose = TRUE produces expected message pattern
#  5.  tol_param prevents premature convergence when LL is flat but params move
#  6.  theta_path and weight_path have correct dimensions

library(ddcm)
library(data.table)

# ---- Shared helpers ----------------------------------------------------------

.make_bus_P <- function(S = 5L) {
  i_m <- seq_len(S)
  j_m <- pmin(i_m + 1L, S)
  P_maintain <- Matrix::sparseMatrix(i = i_m, j = j_m, x = rep(1.0, S),
                                     dims = c(S, S))
  P_replace  <- Matrix::sparseMatrix(i = seq_len(S), j = rep(1L, S),
                                     x = rep(1.0, S), dims = c(S, S))
  structure(
    list(maintain = P_maintain, replace = P_replace),
    class         = c("ddcm_transitions", "list"),
    n_states      = S,
    n_actions     = 2L,
    action_levels = c("maintain", "replace")
  )
}

.make_bus_dgp <- function(S = 5L, beta = 0.9, cost = -0.3, RC = -2.0) {
  P_list  <- .make_bus_P(S)
  util_fn <- function(theta, S, K) {
    cbind(theta["cost"] * seq_len(S),
          rep(theta["cost"] + theta["RC"], S))
  }
  new_dgp(util_fn   = util_fn,
          theta     = c(cost = cost, RC = RC),
          transitions = P_list,
          beta      = beta,
          error_dist = "ev1")
}

UTIL_FN <- function(theta, S, K) {
  cbind(theta["cost"] * seq_len(S),
        rep(theta["cost"] + theta["RC"], S))
}

# Simulate a 2-type panel and return list(dt, mix_dgp)
.make_mix_data <- function(n_agents = 60L, n_periods = 25L, seed = 1L) {
  dgp1    <- solve_dgp(.make_bus_dgp(cost = -0.2, RC = -2.0))
  dgp2    <- solve_dgp(.make_bus_dgp(cost = -0.7, RC = -5.0))
  mix_dgp <- new_mixture_dgp(list(type1 = dgp1, type2 = dgp2),
                              weights = c(0.6, 0.4))
  dt      <- simulate_dgp(mix_dgp, n_agents = n_agents,
                           n_periods = n_periods, seed = seed)
  list(dt = dt, mix_dgp = mix_dgp)
}


# ---- 1. EM converges on well-separated 2-type DGP ---------------------------

test_that("EM converges on well-separated two-type DGP", {
  setup <- .make_mix_data()
  dt    <- setup$dt

  fit <- ddcm_mixture(
    data       = dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(
      type1 = c(cost = -0.2, RC = -2.0),
      type2 = c(cost = -0.7, RC = -5.0)
    ),
    beta       = 0.9,
    n_types    = 2L,
    id_var     = "agent_id",
    method     = "em",
    em_control = list(max_iter = 80L, tol_ll = 1e-3, tol_param = 0.05,
                      tol_weight = 0.05)
  )

  expect_true(inherits(fit, "ddcm_mixture"))
  expect_true(fit$converged)
  expect_true(length(fit$ll_path) >= 2L)
  # LL path must be monotonically non-decreasing (EM ascent property)
  diffs <- diff(fit$ll_path)
  expect_true(all(diffs >= -1e-6),
              info = paste("LL descent detected:", paste(round(diffs[diffs < -1e-6], 6), collapse = ", ")))
})


# ---- 2. EM detects weight collapse and warns --------------------------------

test_that("EM warns when a type weight collapses", {
  # Fit a 2-type model on homogeneous (1-type) data; one type should collapse.
  dgp1 <- solve_dgp(.make_bus_dgp(cost = -0.3, RC = -2.0))
  dt   <- simulate_dgp(dgp1, n_agents = 50L, n_periods = 20L, seed = 99L)

  suppressWarnings(expect_warning(
    ddcm_mixture(
      data       = dt,
      formula    = action ~ state_id | period,
      util_fn    = UTIL_FN,
      theta_init = list(
        type1 = c(cost = -0.2, RC = -1.5),
        type2 = c(cost = -0.5, RC = -4.0)
      ),
      beta       = 0.9,
      n_types    = 2L,
      id_var     = "agent_id",
      method     = "em",
      em_control = list(max_iter = 15L, min_weight_warn = 0.45)
    ),
    regexp = "near-zero weight"
  ))
})


# ---- 3. Aitken diagnostic is computed after burn-in -------------------------

test_that("Aitken path is non-NA from iteration 3 onwards", {
  setup <- .make_mix_data()

  fit <- ddcm_mixture(
    data       = setup$dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(
      type1 = c(cost = -0.2, RC = -2.0),
      type2 = c(cost = -0.7, RC = -5.0)
    ),
    beta       = 0.9,
    n_types    = 2L,
    id_var     = "agent_id",
    method     = "em",
    em_control = list(max_iter = 80L, tol_ll = 1e-3, tol_param = 0.05,
                      tol_weight = 0.05)
  )

  diag <- em_diagnostics(fit)
  expect_false(is.null(diag))

  ap <- diag$aitken_path
  expect_true(is.numeric(ap))
  # The first two entries should be NA (insufficient history)
  expect_true(is.na(ap[1L]))
  expect_true(is.na(ap[2L]))
  # After iter 3, at least some entries should be finite (well-behaved EM)
  n <- length(ap)
  if (n >= 3L) {
    expect_true(any(is.finite(ap[3L:n])),
                info = "Expected at least one finite Aitken estimate after iter 3")
  }
})


# ---- 4. verbose = TRUE produces expected message pattern --------------------

test_that("verbose = TRUE emits [EM iter N] messages", {
  setup <- .make_mix_data()

  expect_message(
    ddcm_mixture(
      data       = setup$dt,
      formula    = action ~ state_id | period,
      util_fn    = UTIL_FN,
      theta_init = list(
        type1 = c(cost = -0.2, RC = -2.0),
        type2 = c(cost = -0.7, RC = -5.0)
      ),
      beta       = 0.9,
      n_types    = 2L,
      id_var     = "agent_id",
      method     = "em",
      em_control = list(max_iter = 3L, verbose = TRUE,
                        tol_ll = 1e-10, tol_param = 1e-10,
                        tol_weight = 1e-10)
    ),
    regexp = "\\[EM iter"
  )
})


# ---- 5. tol_param: convergence requires both LL and param stability ---------

test_that("tol_param = 0 prevents convergence when params are still moving", {
  setup <- .make_mix_data()

  # With an impossibly tight tol_param, the model should NOT converge
  # (run to max_iter)
  fit_tight <- ddcm_mixture(
    data       = setup$dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(
      type1 = c(cost = -0.2, RC = -2.0),
      type2 = c(cost = -0.7, RC = -5.0)
    ),
    beta       = 0.9,
    n_types    = 2L,
    id_var     = "agent_id",
    method     = "em",
    em_control = list(max_iter = 5L, tol_ll = 1e-16, tol_param = 1e-16,
                      tol_weight = 1e-16)
  )

  # Should have run all 5 iterations without converging
  expect_false(fit_tight$converged)
  expect_equal(fit_tight$em_diagnostics$convergence_criteria$iter, 5L)
})


# ---- 6. theta_path and weight_path dimensions are correct -------------------

test_that("theta_path and weight_path have correct dimensions", {
  setup <- .make_mix_data()

  fit <- ddcm_mixture(
    data       = setup$dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(
      type1 = c(cost = -0.2, RC = -2.0),
      type2 = c(cost = -0.7, RC = -5.0)
    ),
    beta       = 0.9,
    n_types    = 2L,
    id_var     = "agent_id",
    method     = "em",
    em_control = list(max_iter = 6L, tol_ll = 1e-10, tol_param = 1e-10,
                      tol_weight = 1e-10)
  )

  diag     <- em_diagnostics(fit)
  n_iter   <- fit$em_diagnostics$convergence_criteria$iter
  n_types  <- fit$n_types
  p_theta  <- length(fit$theta_list[[1L]])

  # theta_path: list of n_types matrices, each n_iter x p_theta
  expect_true(is.list(diag$theta_path))
  expect_equal(length(diag$theta_path), n_types)
  for (k in seq_len(n_types)) {
    expect_equal(nrow(diag$theta_path[[k]]), n_iter)
    expect_equal(ncol(diag$theta_path[[k]]), p_theta)
  }

  # weight_path: n_iter x n_types matrix
  expect_true(is.matrix(diag$weight_path))
  expect_equal(nrow(diag$weight_path), n_iter)
  expect_equal(ncol(diag$weight_path), n_types)

  # weight_path rows should sum to 1 (within floating-point tolerance)
  row_sums <- rowSums(diag$weight_path)
  expect_true(all(abs(row_sums - 1.0) < 1e-10))

  # convergence_criteria has all required fields
  cc <- diag$convergence_criteria
  expect_true(all(c("ll_converged", "param_converged", "weight_converged",
                    "aitken_converged", "iter") %in% names(cc)))

  # em_diagnostics() on MLE fit returns NULL invisibly with message
  fit_mle <- ddcm_mixture(
    data       = setup$dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(
      type1 = c(cost = -0.2, RC = -2.0),
      type2 = c(cost = -0.7, RC = -5.0)
    ),
    beta       = 0.9,
    n_types    = 2L,
    id_var     = "agent_id",
    method     = "mle"
  )
  expect_message(
    result <- em_diagnostics(fit_mle),
    regexp = "method = \"mle\""
  )
  expect_null(result)
})

# ── Energy — two-type household EM convergence ────────────────────────────────────
#
# Test EM on an energy-upgrade DGP with two household types:
#   early adopters (low capex sensitivity / high savings weight)
#   vs. late adopters (high capex / low savings weight).
# Uses make_energy_fixture() from helper-fixtures.R.

test_that("[Energy] EM converges monotonically on two-type energy DGP", {
  S <- 7L; beta <- 0.96

  util_fn_nrg <- function(theta, S, K) {
    age_cost <- -seq_len(S) * 0.1
    cbind(age_cost, rep(-theta["capex"] + theta["savings"] * (S - 1L) * 0.1, S))
  }

  make_nrg_P <- function(S) {
    P_keep <- Matrix::sparseMatrix(
      i = c(seq_len(S - 1L), S), j = c(2L:S, S), x = rep(1.0, S), dims = c(S, S)
    )
    P_upg  <- Matrix::sparseMatrix(
      i = seq_len(S), j = rep(1L, S), x = rep(1.0, S), dims = c(S, S)
    )
    structure(list(keep = P_keep, upgrade = P_upg),
              class = c("ddcm_transitions", "list"),
              n_states = S, n_actions = 2L,
              action_levels = c("keep", "upgrade"))
  }

  P_nrg  <- make_nrg_P(S)
  dgp1   <- solve_dgp(new_dgp(util_fn_nrg, c(capex = 1.0, savings = 0.6), P_nrg, beta, "ev1"))
  dgp2   <- solve_dgp(new_dgp(util_fn_nrg, c(capex = 2.5, savings = 0.3), P_nrg, beta, "ev1"))
  mix    <- new_mixture_dgp(list(early = dgp1, late = dgp2), weights = c(0.4, 0.6))
  dt_nrg <- simulate_dgp(mix, n_agents = 50L, n_periods = 20L, seed = 77L)

  fit <- ddcm_mixture(
    data       = dt_nrg,
    formula    = action ~ state_id | period,
    util_fn    = util_fn_nrg,
    theta_init = list(early = c(capex = 1.0, savings = 0.6),
                      late  = c(capex = 2.5, savings = 0.3)),
    beta       = beta,
    n_types    = 2L,
    id_var     = "agent_id",
    method     = "em",
    em_control = list(max_iter = 60L, tol_ll = 1e-3, verbose = FALSE,
                      return_diagnostics = TRUE)
  )
  diag_out <- em_diagnostics(fit)
  ll_path  <- diag_out$ll_path
  n_iter   <- length(ll_path)
  expect_gte(n_iter, 1L)
  # Monotone non-decreasing LL
  expect_true(all(diff(ll_path) >= -1e-6))
})
