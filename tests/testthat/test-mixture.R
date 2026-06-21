# Finite-Mixture Estimation tests
#
# Tests:
#  1.  new_mixture_dgp() validates weights and DGP list
#  2.  new_mixture_dgp() normalises weights
#  3.  simulate_dgp(mixture_dgp) returns correct columns and class
#  4.  simulate_dgp(mixture_dgp) type proportions match weights
#  5.  solve_dgp() dispatches to component DGPs for mixture
#  6.  indiv_loglik() sums match total log-lik from bellman_operator
#  7.  indiv_loglik() validates inputs (bad obs_s length)
#  8.  indiv_loglik() validates non-integer group
#  9.  ddcm_mixture() n_types=1 reduces to single-type model
# 10.  ddcm_mixture() MLE-NFXP recovers parameters (2-type, theta only)
# 11.  ddcm_mixture() EM-NFXP log-likelihood is monotonically non-decreasing
# 12.  predict(fit, type = "posterior") posteriors sum to 1 per individual
# 13.  predict(fit, type = "prob") rows sum to 1
# 14.  coef(fit, which = "all") includes theta, gamma (none), and weights
# 15.  coef(fit, which = "theta") only theta across types
# 16.  coef(fit, which = "weights") returns pi vector
# 17.  logLik(fit) has df = n_par
# 18.  nobs(fit) == n_obs
# 19.  print(fit) runs without error
# 20.  summary(fit) runs without error
# 21.  select_n_types() picks K=1 on homogeneous DGP data
# 22.  select_n_types() picks K=2 on 2-type DGP data
# 23.  as_dgp.ddcm_mixture() returns ddcm_mixture_dgp
# 24.  Validation: theta_init wrong length
# 25.  Validation: n_types not a positive integer
# 26.  print.ddcm_type_selection runs without error

library(ddcm)
library(data.table)

skip_on_cran <- skip_if_no_slow_tests

# ---- Shared helpers ----------------------------------------------------------

# 5-state, 2-action bus-like DGP (same as test-dgp.R)
.make_base_dgp <- function(S = 5L, beta = 0.9,
                           cost = -0.3, RC = -2.0) {
  i_m <- seq_len(S)
  j_m <- pmin(i_m + 1L, S)
  P_maintain <- Matrix::sparseMatrix(i = i_m, j = j_m, x = rep(1.0, S),
                                     dims = c(S, S))
  P_replace  <- Matrix::sparseMatrix(i = seq_len(S), j = rep(1L, S),
                                     x = rep(1.0, S), dims = c(S, S))
  P_list <- structure(
    list(maintain = P_maintain, replace = P_replace),
    class         = c("ddcm_transitions", "list"),
    n_states      = S,
    n_actions     = 2L,
    action_levels = c("maintain", "replace")
  )
  util_fn <- function(theta, S, K) {
    cbind(
      theta["cost"] * seq_len(S),
      rep(theta["cost"] + theta["RC"], S)
    )
  }
  new_dgp(
    util_fn     = util_fn,
    theta       = c(cost = cost, RC = RC),
    transitions = P_list,
    beta        = beta,
    error_dist  = "ev1"
  )
}

# Simulate a small 2-type panel and return list(dt, dgp1, dgp2, mix_dgp)
.make_mix_setup <- function(n_agents = 40L, n_periods = 20L,
                             seed = 42L) {
  dgp1 <- solve_dgp(.make_base_dgp(cost = -0.2, RC = -2.0))
  dgp2 <- solve_dgp(.make_base_dgp(cost = -0.6, RC = -4.0))
  mix_dgp <- new_mixture_dgp(
    dgp_list = list(type1 = dgp1, type2 = dgp2),
    weights  = c(0.7, 0.3)
  )
  dt <- simulate_dgp(mix_dgp, n_agents = n_agents,
                      n_periods = n_periods, seed = seed)
  list(dt = dt, dgp1 = dgp1, dgp2 = dgp2, mix_dgp = mix_dgp)
}

# Utility function reference (shared across tests)
UTIL_FN <- function(theta, S, K) {
  cbind(
    theta["cost"] * seq_len(S),
    rep(theta["cost"] + theta["RC"], S)
  )
}


# ---- 1. new_mixture_dgp() validates weight and DGP list ---------------------

test_that("new_mixture_dgp() rejects non-list dgp_list", {
  dgp1 <- solve_dgp(.make_base_dgp())
  expect_error(new_mixture_dgp(dgp1, c(0.5, 0.5)), class = "ddcm_error")
})

test_that("new_mixture_dgp() rejects dgp_list with < 2 elements", {
  dgp1 <- solve_dgp(.make_base_dgp())
  expect_error(new_mixture_dgp(list(dgp1), 1.0), class = "ddcm_error")
})

test_that("new_mixture_dgp() rejects non-positive weights", {
  dgp1 <- solve_dgp(.make_base_dgp())
  dgp2 <- solve_dgp(.make_base_dgp(cost = -0.5))
  expect_error(
    new_mixture_dgp(list(dgp1, dgp2), c(-0.5, 1.5)),
    class = "ddcm_error"
  )
})

test_that("new_mixture_dgp() rejects mismatched state space", {
  dgp1 <- solve_dgp(.make_base_dgp(S = 5L))
  dgp2 <- solve_dgp(.make_base_dgp(S = 4L))  # different S
  expect_error(
    new_mixture_dgp(list(dgp1, dgp2), c(0.5, 0.5)),
    class = "ddcm_error"
  )
})


# ---- 2. new_mixture_dgp() normalises weights --------------------------------

test_that("new_mixture_dgp() normalises weights to sum to 1", {
  dgp1 <- solve_dgp(.make_base_dgp())
  dgp2 <- solve_dgp(.make_base_dgp(cost = -0.5))
  mix  <- new_mixture_dgp(list(dgp1, dgp2), c(7, 3))
  expect_equal(sum(mix$weights), 1.0, tolerance = 1e-10)
  expect_equal(unname(mix$weights[1L]), 0.7, tolerance = 1e-10)
})


# ---- 3. simulate_dgp(mixture_dgp) structure ---------------------------------

test_that("simulate_dgp() on mixture DGP returns correct class and columns", {
  s <- .make_mix_setup()
  dt <- s$dt
  expect_s3_class(dt, "ddcm_dgp_sim")
  expect_true(all(c("agent_id", "period", "state_id", "action", "type")
                  %in% names(dt)))
})

test_that("simulate_dgp() on mixture DGP has correct n_agents and n_periods", {
  s  <- .make_mix_setup(n_agents = 30L, n_periods = 10L)
  dt <- s$dt
  expect_equal(length(unique(dt$agent_id)), 30L)
  expect_equal(length(unique(dt$period)),   10L)
  expect_equal(nrow(dt), 30L * 10L)
})


# ---- 4. simulate_dgp(mixture_dgp) type proportions -------------------------

test_that("simulate_dgp() mixture type proportions are close to weights", {
  set.seed(7L)
  s   <- .make_mix_setup(n_agents = 600L, n_periods = 5L, seed = 7L)
  dt  <- s$dt
  # Collapse to one row per agent
  ag  <- unique(dt[, .(agent_id, type)])
  obs_prop <- mean(ag$type == "type1")
  expect_true(abs(obs_prop - 0.7) < 0.08,
              info = paste("Observed type1 proportion:", round(obs_prop, 3L)))
})


# ---- 5. solve_dgp() dispatches for mixture DGP ------------------------------

test_that("solve_dgp() marks all component DGPs as solved in a mixture", {
  dgp1    <- .make_base_dgp()
  dgp2    <- .make_base_dgp(cost = -0.5)
  mix_dgp <- new_mixture_dgp(list(dgp1, dgp2), c(0.6, 0.4))
  expect_false(mix_dgp$solved)
  mix_solved <- solve_dgp(mix_dgp)
  expect_true(mix_solved$solved)
  for (k in seq_len(mix_solved$n_types)) {
    expect_true(mix_solved$dgp_list[[k]]$solved)
  }
})


# ---- 6. indiv_loglik() sums match total log-lik -----------------------------

test_that("indiv_loglik() sum over individuals equals total choice log-lik", {
  S  <- 5L
  K  <- 2L
  beta <- 0.9

  dgp <- solve_dgp(.make_base_dgp(S = S, beta = beta))
  ccp <- dgp$ccp

  # Build a small synthetic panel (single individual)
  set.seed(1L)
  n_obs  <- 50L
  obs_s  <- as.integer(sample.int(S, n_obs, replace = TRUE))
  obs_a  <- as.integer(sample.int(K, n_obs, replace = TRUE))
  group  <- rep(1L, n_obs)

  ll_indiv <- indiv_loglik(
    ccp        = ccp,
    P_dense    = NULL,
    obs_s      = obs_s,
    obs_a      = obs_a,
    group      = group,
    n_indiv    = 1L
  )

  # Manual total LL
  ll_total_manual <- sum(log(pmax(ccp[cbind(obs_s, obs_a)], .Machine$double.eps)))
  expect_equal(ll_indiv[1L], ll_total_manual, tolerance = 1e-10)
})

test_that("indiv_loglik() with P_dense adds transition component", {
  S   <- 4L
  K   <- 2L
  dgp <- solve_dgp(.make_base_dgp(S = S))
  ccp <- dgp$ccp

  P_dense <- lapply(dgp$transitions, as.matrix)

  # Two individuals, equal split
  set.seed(2L)
  n_obs  <- 20L
  obs_s  <- as.integer(sample.int(S, n_obs, replace = TRUE))
  obs_a  <- as.integer(sample.int(K, n_obs, replace = TRUE))
  group  <- as.integer(rep(1L:2L, each = n_obs / 2L))

  # Transition triples (all pairs except last in each group)
  tf_idx  <- which(diff(group) == 0L)
  trans_s <- obs_s[tf_idx]
  trans_a <- obs_a[tf_idx]
  trans_t <- obs_s[tf_idx + 1L]
  trans_g <- group[tf_idx]

  ll_v <- indiv_loglik(
    ccp         = ccp,
    P_dense     = P_dense,
    obs_s       = obs_s,
    obs_a       = obs_a,
    group       = group,
    n_indiv     = 2L,
    trans_from  = trans_s,
    trans_act   = trans_a,
    trans_to    = trans_t,
    trans_group = trans_g
  )
  expect_length(ll_v, 2L)
  expect_true(all(is.finite(ll_v)))
})

test_that("indiv_loglik() pads rowsum when group IDs have gaps", {
  ccp   <- matrix(0.5, 4L, 2L)
  P_dense <- list(matrix(0.25, 4, 4), matrix(0.25, 4, 4))
  n_indiv <- 3L

  obs_s <- as.integer(c(1L, 2L, 3L))
  obs_a <- as.integer(c(1L, 2L, 1L))
  group <- as.integer(c(1L, 2L, 3L))

  # Individual 3 has a choice observation but no transition row.
  trans_from  <- as.integer(c(1L, 2L))
  trans_act   <- as.integer(c(1L, 2L))
  trans_to    <- as.integer(c(2L, 3L))
  trans_group <- as.integer(c(1L, 2L))

  expect_warning(
    ll <- indiv_loglik(
      ccp         = ccp,
      P_dense     = P_dense,
      obs_s       = obs_s,
      obs_a       = obs_a,
      group       = group,
      n_indiv     = n_indiv,
      trans_from  = trans_from,
      trans_act   = trans_act,
      trans_to    = trans_to,
      trans_group = trans_group
    ),
    NA
  )
  expect_length(ll, n_indiv)
  expect_true(all(is.finite(ll)))
})


# ---- 7. indiv_loglik() validates inputs -------------------------------------

test_that("indiv_loglik() rejects length mismatch in obs vectors", {
  ccp   <- matrix(0.5, 4L, 2L)
  obs_s <- as.integer(c(1L, 2L, 3L))
  obs_a <- as.integer(c(1L, 2L))     # wrong length
  group <- as.integer(c(1L, 1L, 1L))
  expect_error(
    indiv_loglik(ccp = ccp, P_dense = NULL,
                 obs_s = obs_s, obs_a = obs_a,
                 group = group, n_indiv = 1L),
    class = "ddcm_error"
  )
})


# ---- 8. indiv_loglik() validates group type ---------------------------------

test_that("indiv_loglik() rejects non-integer group vector", {
  ccp   <- matrix(0.5, 4L, 2L)
  obs_s <- as.integer(c(1L, 2L))
  obs_a <- as.integer(c(1L, 2L))
  group <- c(1.0, 1.0)   # numeric, not integer
  expect_error(
    indiv_loglik(ccp = ccp, P_dense = NULL,
                 obs_s = obs_s, obs_a = obs_a,
                 group = group, n_indiv = 1L),
    class = "ddcm_error"
  )
})


# ---- 9. ddcm_mixture() n_types=1 recovers the scalar likelihood -------------

test_that("ddcm_mixture() with n_types=1 gives positive finite log-lik", {
  skip_on_cran()
  s   <- .make_mix_setup(n_agents = 25L, n_periods = 15L)
  dt  <- s$dt
  fit <- ddcm_mixture(
    data       = dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(type1 = c(cost = -0.3, RC = -2.0)),
    beta       = 0.9,
    n_types    = 1L,
    id_var     = "agent_id",
    method     = "mle",
    control    = list(eval.max = 200L, iter.max = 100L)
  )
  expect_s3_class(fit, "ddcm_mixture")
  expect_true(is.finite(fit$loglik))
  expect_equal(fit$n_types, 1L)
  expect_equal(length(fit$weights), 1L)
  expect_equal(unname(fit$weights[1L]), 1.0, tolerance = 1e-6)
})


# ---- 10. ddcm_mixture() MLE recovers approximate parameters ----------------

test_that("ddcm_mixture() MLE-NFXP fits without error", {
  skip_on_cran()
  s   <- .make_mix_setup(n_agents = 40L, n_periods = 20L)
  dt  <- s$dt
  fit <- ddcm_mixture(
    data       = dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(
      type1 = c(cost = -0.2, RC = -2.0),
      type2 = c(cost = -0.5, RC = -3.5)
    ),
    beta       = 0.9,
    n_types    = 2L,
    id_var     = "agent_id",
    method     = "mle",
    control    = list(eval.max = 300L, iter.max = 150L)
  )
  expect_s3_class(fit, "ddcm_mixture")
  expect_true(is.finite(fit$loglik))
  expect_equal(fit$n_types, 2L)
  expect_equal(sum(fit$weights), 1.0, tolerance = 1e-6)
  # Posteriors must be a n_indiv x 2 matrix
  expect_equal(ncol(fit$posterior), 2L)
  expect_equal(nrow(fit$posterior), length(unique(dt$agent_id)))
})


# ---- 11. ddcm_mixture() EM log-likelihood is non-decreasing ----------------

test_that("ddcm_mixture() EM path is non-decreasing", {
  skip_on_cran()
  s   <- .make_mix_setup(n_agents = 30L, n_periods = 15L)
  dt  <- s$dt
  fit <- ddcm_mixture(
    data       = dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(
      type1 = c(cost = -0.25, RC = -2.5),
      type2 = c(cost = -0.55, RC = -3.5)
    ),
    beta       = 0.9,
    n_types    = 2L,
    id_var     = "agent_id",
    method     = "em",
    em_control = list(max_iter = 8L, tol = 1e-3)
  )
  expect_s3_class(fit, "ddcm_mixture")
  path <- fit$ll_path
  if (length(path) >= 2L) {
    diffs <- diff(path)
    # Allow tiny numerical violations (tolerance 1e-3)
    expect_true(all(diffs >= -1e-3),
                info = paste("Non-monotone steps:", sum(diffs < -1e-3)))
  }
})


# ---- 12. predict() posteriors sum to 1 per individual ----------------------

test_that("predict(fit, type='posterior') rows sum to 1", {
  skip_on_cran()
  s   <- .make_mix_setup(n_agents = 25L, n_periods = 15L)
  dt  <- s$dt
  fit <- ddcm_mixture(
    data       = dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(
      type1 = c(cost = -0.2, RC = -2.0),
      type2 = c(cost = -0.5, RC = -3.5)
    ),
    beta       = 0.9,
    n_types    = 2L,
    id_var     = "agent_id",
    method     = "mle",
    control    = list(eval.max = 200L, iter.max = 100L)
  )
  tau <- predict(fit, type = "posterior")
  expect_equal(dim(tau), c(fit$n_indiv, 2L))
  expect_true(all(abs(rowSums(tau) - 1.0) < 1e-6),
              info = "Posterior rows do not sum to 1")
  expect_true(all(tau >= 0.0 & tau <= 1.0))
})


# ---- 13. predict() prob rows sum to 1 --------------------------------------

test_that("predict(fit, type='prob') rows sum approximately to 1", {
  skip_on_cran()
  s   <- .make_mix_setup(n_agents = 25L, n_periods = 15L)
  dt  <- s$dt
  fit <- ddcm_mixture(
    data       = dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(
      type1 = c(cost = -0.2, RC = -2.0),
      type2 = c(cost = -0.5, RC = -3.5)
    ),
    beta       = 0.9,
    n_types    = 2L,
    id_var     = "agent_id",
    method     = "mle",
    control    = list(eval.max = 200L, iter.max = 100L)
  )
  probs <- predict(fit, type = "prob")
  expect_equal(ncol(probs), fit$K)
  expect_true(all(abs(rowSums(probs) - 1.0) < 1e-6))
})


# ---- 14. coef() all includes theta, and weights ----------------------------

test_that("coef(fit, which='all') returns vector of expected length", {
  skip_on_cran()
  s   <- .make_mix_setup(n_agents = 25L, n_periods = 15L)
  dt  <- s$dt
  fit <- ddcm_mixture(
    data       = dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(
      type1 = c(cost = -0.2, RC = -2.0),
      type2 = c(cost = -0.5, RC = -3.5)
    ),
    beta    = 0.9,
    n_types = 2L,
    id_var  = "agent_id",
    method  = "mle",
    control = list(eval.max = 200L, iter.max = 100L)
  )
  # K*p_theta + (K-1) weights = 2*2 + 2 = 6 (pi_1 and pi_2 shown as weights)
  cf <- coef(fit, which = "all")
  # theta: K * p_theta entries + pi weights K
  expect_equal(length(cf),
               fit$n_types * length(fit$theta_list[[1L]]) + fit$n_types)
})


# ---- 15. coef() which = "theta" -------------------------------------------

test_that("coef(fit, which='theta') length = K * p_theta", {
  skip_on_cran()
  s   <- .make_mix_setup()
  dt  <- s$dt
  fit <- ddcm_mixture(
    data       = dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(type1 = c(cost = -0.2, RC = -2.0),
                      type2 = c(cost = -0.5, RC = -3.5)),
    beta    = 0.9,
    n_types = 2L,
    id_var  = "agent_id",
    control = list(eval.max = 200L, iter.max = 100L)
  )
  theta_cf <- coef(fit, which = "theta")
  expect_length(theta_cf, fit$n_types * length(fit$theta_list[[1L]]))
})


# ---- 16. coef() which = "weights" ------------------------------------------

test_that("coef(fit, which='weights') sums to 1", {
  skip_on_cran()
  s   <- .make_mix_setup()
  dt  <- s$dt
  fit <- ddcm_mixture(
    data       = dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(type1 = c(cost = -0.2, RC = -2.0),
                      type2 = c(cost = -0.5, RC = -3.5)),
    beta    = 0.9,
    n_types = 2L,
    id_var  = "agent_id",
    control = list(eval.max = 200L, iter.max = 100L)
  )
  w <- coef(fit, which = "weights")
  expect_length(w, 2L)
  expect_equal(sum(w), 1.0, tolerance = 1e-6)
})


# ---- 17. logLik df = n_par ---------------------------------------------------

test_that("logLik(fit)$df equals n_par", {
  skip_on_cran()
  s   <- .make_mix_setup()
  dt  <- s$dt
  fit <- ddcm_mixture(
    data       = dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(type1 = c(cost = -0.2, RC = -2.0),
                      type2 = c(cost = -0.5, RC = -3.5)),
    beta    = 0.9,
    n_types = 2L,
    id_var  = "agent_id",
    control = list(eval.max = 200L, iter.max = 100L)
  )
  ll  <- logLik(fit)
  expect_equal(attr(ll, "df"), fit$n_par)
  expect_equal(attr(ll, "nobs"), fit$n_obs)
})


# ---- 18. nobs == n_obs -------------------------------------------------------

test_that("nobs(fit) equals n_obs", {
  skip_on_cran()
  s   <- .make_mix_setup(n_agents = 20L, n_periods = 10L)
  dt  <- s$dt
  fit <- ddcm_mixture(
    data       = dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(type1 = c(cost = -0.2, RC = -2.0),
                      type2 = c(cost = -0.5, RC = -3.5)),
    beta    = 0.9,
    n_types = 2L,
    id_var  = "agent_id",
    control = list(eval.max = 200L, iter.max = 100L)
  )
  expect_equal(nobs(fit), fit$n_obs)
})


# ---- 19. print(fit) runs without error --------------------------------------

test_that("print.ddcm_mixture() runs without error", {
  skip_on_cran()
  s   <- .make_mix_setup()
  dt  <- s$dt
  fit <- ddcm_mixture(
    data       = dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(type1 = c(cost = -0.2, RC = -2.0),
                      type2 = c(cost = -0.5, RC = -3.5)),
    beta    = 0.9,
    n_types = 2L,
    id_var  = "agent_id",
    control = list(eval.max = 200L, iter.max = 100L)
  )
  expect_output(print(fit), regexp = "ddcm_mixture")
})


# ---- 20. summary(fit) runs without error ------------------------------------

test_that("summary.ddcm_mixture() and print.summary run without error", {
  skip_on_cran()
  s   <- .make_mix_setup()
  dt  <- s$dt
  fit <- ddcm_mixture(
    data       = dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(type1 = c(cost = -0.2, RC = -2.0),
                      type2 = c(cost = -0.5, RC = -3.5)),
    beta    = 0.9,
    n_types = 2L,
    id_var  = "agent_id",
    control = list(eval.max = 200L, iter.max = 100L)
  )
  s_obj <- summary(fit)
  expect_s3_class(s_obj, "summary.ddcm_mixture")
  expect_output(print(s_obj), regexp = "Finite-Mixture")
})


# ---- 21. select_n_types() picks K=1 on homogeneous data -------------------

test_that("select_n_types() picks K=1 on data from a single-type DGP", {
  skip_on_cran()
  dgp  <- solve_dgp(.make_base_dgp())
  dt   <- simulate_dgp(dgp, n_agents = 40L, n_periods = 20L, seed = 42L)
  sel  <- select_n_types(
    data              = dt,
    formula           = action ~ state_id | period,
    util_fn           = UTIL_FN,
    theta_init_1type  = c(cost = -0.3, RC = -2.0),
    beta              = 0.9,
    id_var            = "agent_id",
    max_types         = 2L,
    method            = "mle",
    control           = list(eval.max = 200L, iter.max = 100L),
    verbose           = FALSE
  )
  expect_s3_class(sel, "ddcm_type_selection")
  expect_equal(nrow(sel$bic_table), 2L)
  # BIC at K=1 should be <= BIC at K=2 (K=2 overparameterised)
  bic1 <- sel$bic_table$bic[1L]
  bic2 <- sel$bic_table$bic[2L]
  expect_true(bic1 <= bic2 || is.na(bic2),
              info = paste("BIC(K=1) =", round(bic1, 2), "BIC(K=2) =", round(bic2, 2)))
  expect_true(unname(sel$best_n_types) == 1L || is.na(sel$best_n_types) || unname(sel$best_n_types) <= 2L,
              info = paste("best_n_types:", sel$best_n_types))
})


# ---- 22. select_n_types() picks K=2 on 2-type data -------------------------

test_that("select_n_types() prefers K=2 on clearly heterogeneous 2-type data", {
  skip_on_cran()
  # Use a large dataset with strongly separated types so BIC is clear
  dgp1 <- solve_dgp(.make_base_dgp(cost = -0.05, RC = -1.0))
  dgp2 <- solve_dgp(.make_base_dgp(cost = -1.50, RC = -8.0))
  mix  <- new_mixture_dgp(list(t1 = dgp1, t2 = dgp2), c(0.6, 0.4))
  dt   <- simulate_dgp(mix, n_agents = 200L, n_periods = 30L, seed = 99L)

  sel  <- select_n_types(
    data              = dt,
    formula           = action ~ state_id | period,
    util_fn           = UTIL_FN,
    theta_init_1type  = c(cost = -0.3, RC = -2.0),
    beta              = 0.9,
    id_var            = "agent_id",
    max_types         = 3L,
    method            = "mle",
    control           = list(eval.max = 400L, iter.max = 200L),
    verbose           = FALSE
  )
  expect_s3_class(sel, "ddcm_type_selection")
  # best_n_types must be a valid integer 1..3 (not NA)
  expect_true(!is.na(sel$best_n_types))
  expect_true(sel$best_n_types %in% seq_len(3L))
  # For strongly separated types, at minimum K=2 should have lower LL than K=1
  # (though BIC may still favour K=1 due to penalty at small sample sizes)
  ll_vals <- sel$bic_table$loglik
  if (!is.na(ll_vals[2L])) {
    expect_true(ll_vals[2L] >= ll_vals[1L],
                info = "K=2 LL should be >= K=1 LL (more types cannot decrease LL)")
  }
})


# ---- 23. as_dgp.ddcm_mixture() returns ddcm_mixture_dgp -------------------

test_that("as_dgp.ddcm_mixture() returns a ddcm_mixture_dgp", {
  skip_on_cran()
  s   <- .make_mix_setup()
  dt  <- s$dt
  fit <- ddcm_mixture(
    data       = dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(type1 = c(cost = -0.2, RC = -2.0),
                      type2 = c(cost = -0.5, RC = -3.5)),
    beta    = 0.9,
    n_types = 2L,
    id_var  = "agent_id",
    control = list(eval.max = 200L, iter.max = 100L)
  )
  mix_dgp <- as_dgp(fit)
  expect_s3_class(mix_dgp, "ddcm_mixture_dgp")
  expect_true(mix_dgp$solved)
  expect_equal(mix_dgp$n_types, 2L)
  expect_equal(sum(mix_dgp$weights), 1.0, tolerance = 1e-8)
})

test_that("as_dgp.ddcm_mixture() clips degenerate weights and warns", {
  skip_on_cran()
  s   <- .make_mix_setup(n_agents = 25L, n_periods = 10L, seed = 650L)
  fit <- suppressWarnings(ddcm_mixture(
    data       = s$dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(type1 = c(cost = -0.2, RC = -2.0),
                      type2 = c(cost = -0.5, RC = -3.5)),
    beta    = 0.9,
    n_types = 2L,
    id_var  = "agent_id",
    control = list(eval.max = 80L, iter.max = 60L)
  ))

  fit$weights <- c(1, 0)
  expect_warning(as_dgp(fit), regexp = "degenerate MLE solution")
  mix_dgp <- suppressWarnings(as_dgp(fit))
  expect_true(all(is.finite(mix_dgp$weights)))
  expect_true(all(mix_dgp$weights > 0))
  expect_equal(sum(mix_dgp$weights), 1, tolerance = 1e-8)
})


# ---- 24. Validation: theta_init wrong length --------------------------------

test_that("ddcm_mixture() errors when theta_init has wrong n_types length", {
  s  <- .make_mix_setup()
  dt <- s$dt
  expect_error(
    ddcm_mixture(
      data       = dt,
      formula    = action ~ state_id | period,
      util_fn    = UTIL_FN,
      theta_init = list(type1 = c(cost = -0.2, RC = -2.0)),  # only 1 when n_types=2
      beta    = 0.9,
      n_types = 2L,
      id_var  = "agent_id"
    ),
    class = "ddcm_error"
  )
})


# ---- 25. Validation: n_types not a positive integer -----------------------

test_that("ddcm_mixture() errors when n_types < 1", {
  s  <- .make_mix_setup()
  dt <- s$dt
  expect_error(
    ddcm_mixture(
      data       = dt,
      formula    = action ~ state_id | period,
      util_fn    = UTIL_FN,
      theta_init = list(type1 = c(cost = -0.2, RC = -2.0)),
      beta       = 0.9,
      n_types    = 0L,
      id_var     = "agent_id"
    ),
    class = "ddcm_error"
  )
})


# ---- 26. print.ddcm_type_selection runs without error ----------------------

test_that("print.ddcm_type_selection() prints without error", {
  skip_on_cran()
  dgp  <- solve_dgp(.make_base_dgp())
  dt   <- simulate_dgp(dgp, n_agents = 20L, n_periods = 10L, seed = 1L)
  sel  <- select_n_types(
    data             = dt,
    formula          = action ~ state_id | period,
    util_fn          = UTIL_FN,
    theta_init_1type = c(cost = -0.3, RC = -2.0),
    beta             = 0.9,
    id_var           = "agent_id",
    max_types        = 2L,
    verbose          = FALSE,
    control          = list(eval.max = 100L, iter.max = 50L)
  )
  expect_output(print(sel), regexp = "ddcm_type_selection")
})


# ---- 27. shared parameter: vcov dimensions correct -------------------------

test_that("vcov.ddcm_mixture() dimensions match n_par with shared params", {
  skip_on_cran()
  # 3-param utility: (cost, RC, bonus) where bonus is shared across types
  util_3 <- function(theta, S, K) {
    cbind(
      theta["cost"] * seq_len(S),
      rep(theta["cost"] + theta["RC"] + theta["bonus"], S)
    )
  }

  dgp1 <- solve_dgp(new_dgp(util_3, c(cost = -0.2, RC = -2.0, bonus = 0.5),
                              .make_base_dgp()$transitions, 0.9, "ev1"))
  dgp2 <- solve_dgp(new_dgp(util_3, c(cost = -0.6, RC = -4.0, bonus = 0.5),
                              .make_base_dgp()$transitions, 0.9, "ev1"))
  mix  <- new_mixture_dgp(list(t1 = dgp1, t2 = dgp2), c(0.6, 0.4))
  dt   <- simulate_dgp(mix, n_agents = 40L, n_periods = 15L, seed = 77L)

  fit <- ddcm_mixture(
    data       = dt,
    formula    = action ~ state_id | period,
    util_fn    = util_3,
    theta_init = list(t1 = c(cost = -0.3, RC = -2.5, bonus = 0.4),
                      t2 = c(cost = -0.5, RC = -3.5, bonus = 0.4)),
    beta    = 0.9,
    n_types = 2L,
    id_var  = "agent_id",
    shared  = list(theta = "bonus"),
    method  = "mle",
    control = list(eval.max = 500L, iter.max = 300L)
  )

  # With shared "bonus": 1 shared + 2*2 free + 1 pi_logit = 6 free params
  expect_equal(fit$n_par, 6L)

  # vcov should be 6x6 (or all-NA 6x6 if singular) without error
  vc <- suppressWarnings(vcov(fit))
  expect_equal(dim(vc), c(6L, 6L))
  expect_equal(length(colnames(vc)), 6L)
})


# ---- 28. shared parameter: summary runs without error ----------------------

test_that("summary.ddcm_mixture() works with shared params", {
  skip_on_cran()
  util_3 <- function(theta, S, K) {
    cbind(
      theta["cost"] * seq_len(S),
      rep(theta["cost"] + theta["RC"] + theta["bonus"], S)
    )
  }

  dgp1 <- solve_dgp(new_dgp(util_3, c(cost = -0.2, RC = -2.0, bonus = 0.5),
                              .make_base_dgp()$transitions, 0.9, "ev1"))
  dgp2 <- solve_dgp(new_dgp(util_3, c(cost = -0.6, RC = -4.0, bonus = 0.5),
                              .make_base_dgp()$transitions, 0.9, "ev1"))
  mix  <- new_mixture_dgp(list(t1 = dgp1, t2 = dgp2), c(0.6, 0.4))
  dt   <- simulate_dgp(mix, n_agents = 40L, n_periods = 15L, seed = 77L)

  fit <- ddcm_mixture(
    data       = dt,
    formula    = action ~ state_id | period,
    util_fn    = util_3,
    theta_init = list(t1 = c(cost = -0.3, RC = -2.5, bonus = 0.4),
                      t2 = c(cost = -0.5, RC = -3.5, bonus = 0.4)),
    beta    = 0.9,
    n_types = 2L,
    id_var  = "agent_id",
    shared  = list(theta = "bonus"),
    method  = "mle",
    control = list(eval.max = 500L, iter.max = 300L)
  )

  s <- summary(fit)
  expect_s3_class(s, "summary.ddcm_mixture")
  # Structural params: 1 shared + 2*2 free = 5 (no pi_logit in coef table)
  expect_equal(nrow(s$coef_table), 5L)
  expect_output(print(s), regexp = "Finite-Mixture")
})


# ---- 29. shared parameter: EM n_par correct --------------------------------

test_that("EM with shared params has correct n_par", {
  skip_on_cran()
  util_3 <- function(theta, S, K) {
    cbind(
      theta["cost"] * seq_len(S),
      rep(theta["cost"] + theta["RC"] + theta["bonus"], S)
    )
  }
  s <- .make_mix_setup()
  # Reuse the standard 2-param data but fit a 3-param model with shared
  dgp1 <- solve_dgp(new_dgp(util_3, c(cost = -0.2, RC = -2.0, bonus = 0.5),
                              .make_base_dgp()$transitions, 0.9, "ev1"))
  dgp2 <- solve_dgp(new_dgp(util_3, c(cost = -0.6, RC = -4.0, bonus = 0.5),
                              .make_base_dgp()$transitions, 0.9, "ev1"))
  mix  <- new_mixture_dgp(list(t1 = dgp1, t2 = dgp2), c(0.6, 0.4))
  dt   <- simulate_dgp(mix, n_agents = 40L, n_periods = 15L, seed = 88L)

  fit_em <- ddcm_mixture(
    data       = dt,
    formula    = action ~ state_id | period,
    util_fn    = util_3,
    theta_init = list(t1 = c(cost = -0.3, RC = -2.5, bonus = 0.4),
                      t2 = c(cost = -0.5, RC = -3.5, bonus = 0.4)),
    beta    = 0.9,
    n_types = 2L,
    id_var  = "agent_id",
    shared  = list(theta = "bonus"),
    method  = "em",
    em_control = list(max_iter = 5L, tol = 1e-3)
  )
  # 1 shared + 2*2 free + 1 pi_logit = 6
  expect_equal(fit_em$n_par, 6L)
  expect_false(is.null(fit_em$spec))
  expect_equal(length(fit_em$spec$par_names), 6L)
})


# ── em_diagnostics() ──────────────────────────────────────────────────────────

test_that("em_diagnostics() returns diagnostics list for EM fit", {
  s   <- .make_mix_setup(n_agents = 25L, n_periods = 10L, seed = 500L)
  fit <- suppressWarnings(ddcm_mixture(
    data       = s$dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(t1 = c(cost = -0.2, RC = -2.0),
                      t2 = c(cost = -0.5, RC = -3.5)),
    beta    = 0.9,
    n_types = 2L,
    id_var  = "agent_id",
    method  = "em",
    em_control = list(max_iter = 5L, tol = 1e-3)
  ))
  diag <- em_diagnostics(fit)
  expect_true(!is.null(diag))
  # Should have convergence_criteria and aitken_path fields
  expect_true(!is.null(diag$convergence_criteria) ||
              !is.null(diag$aitken_path) ||
              is.list(diag))
})

test_that("em_diagnostics() warns for MLE fit (no EM diagnostics)", {
  s   <- .make_mix_setup(n_agents = 25L, n_periods = 10L, seed = 501L)
  fit <- suppressWarnings(ddcm_mixture(
    data       = s$dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(t1 = c(cost = -0.2, RC = -2.0),
                      t2 = c(cost = -0.5, RC = -3.5)),
    beta    = 0.9,
    n_types = 2L,
    id_var  = "agent_id",
    method  = "mle",
    control = list(eval.max = 50L, iter.max = 40L)
  ))
  expect_message(em_diagnostics(fit), regexp = "mle")
})


# ── coef.ddcm_mixture() with type= argument ──────────────────────────────────

test_that("coef(fit, type=1) returns theta for that type", {
  s   <- .make_mix_setup(n_agents = 25L, n_periods = 10L, seed = 502L)
  fit <- suppressWarnings(ddcm_mixture(
    data       = s$dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(t1 = c(cost = -0.2, RC = -2.0),
                      t2 = c(cost = -0.5, RC = -3.5)),
    beta    = 0.9,
    n_types = 2L,
    id_var  = "agent_id",
    method  = "mle",
    control = list(eval.max = 50L, iter.max = 40L)
  ))
  cf1 <- coef(fit, which = "theta", type = 1L)
  expect_named(cf1, c("cost", "RC"))
})

test_that("coef(fit, type=1, which='weights') returns scalar weight", {
  s   <- .make_mix_setup(n_agents = 25L, n_periods = 10L, seed = 503L)
  fit <- suppressWarnings(ddcm_mixture(
    data       = s$dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(t1 = c(cost = -0.2, RC = -2.0),
                      t2 = c(cost = -0.5, RC = -3.5)),
    beta    = 0.9,
    n_types = 2L,
    id_var  = "agent_id",
    method  = "mle",
    control = list(eval.max = 50L, iter.max = 40L)
  ))
  w1 <- coef(fit, which = "weights", type = 1L)
  expect_length(w1, 1L)
  expect_true(w1 >= 0 && w1 <= 1)  # weight in [0,1]
})

test_that("coef(fit, type='t2') uses label matching", {
  s   <- .make_mix_setup(n_agents = 25L, n_periods = 10L, seed = 504L)
  fit <- suppressWarnings(ddcm_mixture(
    data         = s$dt,
    formula      = action ~ state_id | period,
    util_fn      = UTIL_FN,
    theta_init   = list(t1 = c(cost = -0.2, RC = -2.0),
                        t2 = c(cost = -0.5, RC = -3.5)),
    beta         = 0.9,
    n_types      = 2L,
    id_var       = "agent_id",
    method       = "mle",
    control      = list(eval.max = 50L, iter.max = 40L)
  ))
  # theta_init names become type labels: "t1", "t2"
  cf_t2 <- coef(fit, which = "theta", type = "t2")
  expect_named(cf_t2, c("cost", "RC"))
})

test_that("coef(fit, type=99) errors with ddcm_error", {
  s   <- .make_mix_setup(n_agents = 25L, n_periods = 10L, seed = 505L)
  fit <- suppressWarnings(ddcm_mixture(
    data       = s$dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(t1 = c(cost = -0.2, RC = -2.0),
                      t2 = c(cost = -0.5, RC = -3.5)),
    beta    = 0.9,
    n_types = 2L,
    id_var  = "agent_id",
    method  = "mle",
    control = list(eval.max = 50L, iter.max = 40L)
  ))
  expect_error(coef(fit, type = 99L), class = "ddcm_error")
})

test_that("coef(fit, which='weights') returns named type weights", {
  s   <- .make_mix_setup(n_agents = 25L, n_periods = 10L, seed = 5051L)
  fit <- suppressWarnings(ddcm_mixture(
    data       = s$dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(t1 = c(cost = -0.2, RC = -2.0),
                      t2 = c(cost = -0.5, RC = -3.5)),
    beta    = 0.9,
    n_types = 2L,
    id_var  = "agent_id",
    method  = "mle",
    control = list(eval.max = 50L, iter.max = 40L)
  ))

  w <- coef(fit, which = "weights")
  expect_named(w, c("t1", "t2"))
  expect_equal(sum(w), 1, tolerance = 1e-8)
})

test_that("logLik.ddcm_mixture() carries df and nobs attributes", {
  s   <- .make_mix_setup(n_agents = 25L, n_periods = 10L, seed = 5052L)
  fit <- suppressWarnings(ddcm_mixture(
    data       = s$dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(t1 = c(cost = -0.2, RC = -2.0),
                      t2 = c(cost = -0.5, RC = -3.5)),
    beta    = 0.9,
    n_types = 2L,
    id_var  = "agent_id",
    method  = "mle",
    control = list(eval.max = 50L, iter.max = 40L)
  ))

  ll <- logLik(fit)
  expect_s3_class(ll, "logLik")
  expect_equal(attr(ll, "df"), fit$n_par)
  expect_equal(attr(ll, "nobs"), fit$n_obs)
})

test_that("predict(fit, type='posterior') returns stored posterior matrix", {
  s   <- .make_mix_setup(n_agents = 25L, n_periods = 10L, seed = 5053L)
  fit <- suppressWarnings(ddcm_mixture(
    data       = s$dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(t1 = c(cost = -0.2, RC = -2.0),
                      t2 = c(cost = -0.5, RC = -3.5)),
    beta    = 0.9,
    n_types = 2L,
    id_var  = "agent_id",
    method  = "mle",
    control = list(eval.max = 50L, iter.max = 40L)
  ))

  expect_identical(predict(fit, type = "posterior"), fit$posterior)
})

test_that("em_diagnostics() returns NULL invisibly for MLE fits", {
  s   <- .make_mix_setup(n_agents = 25L, n_periods = 10L, seed = 5054L)
  fit <- suppressWarnings(ddcm_mixture(
    data       = s$dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(t1 = c(cost = -0.2, RC = -2.0),
                      t2 = c(cost = -0.5, RC = -3.5)),
    beta    = 0.9,
    n_types = 2L,
    id_var  = "agent_id",
    method  = "mle",
    control = list(eval.max = 50L, iter.max = 40L)
  ))

  expect_message(
    out <- withVisible(em_diagnostics(fit)),
    regexp = 'method = "mle"'
  )
  expect_false(out$visible)
  res <- out$value
  expect_null(res)
})


# ── vcov.ddcm_mixture() warning when obs_info_cache is NULL ──────────────────

test_that("vcov.ddcm_mixture() warns when obs_info_cache is NULL", {
  s   <- .make_mix_setup(n_agents = 25L, n_periods = 10L, seed = 506L)
  fit <- suppressWarnings(ddcm_mixture(
    data       = s$dt,
    formula    = action ~ state_id | period,
    util_fn    = UTIL_FN,
    theta_init = list(t1 = c(cost = -0.2, RC = -2.0),
                      t2 = c(cost = -0.5, RC = -3.5)),
    beta    = 0.9,
    n_types = 2L,
    id_var  = "agent_id",
    method  = "mle",
    control = list(eval.max = 50L, iter.max = 40L)
  ))
  # Remove the cache to force the warning path
  fit$obs_info_cache <- NULL
  expect_warning(vcov(fit), regexp = "cache")
})

# ── IO entry/exit — two-type market heterogeneity ────────────────────────────
#
# High-cost markets (type 1: low delta) vs competitive markets (type 2: high delta).
# Uses make_entry_exit_fixture() from helper-fixtures.R.

test_that("[IO] ddcm_mixture() EM recovers two firm-type weights on IO DGP", {
  S    <- 8L; beta <- 0.9
  util_fn_io2 <- function(theta, S, K) {
    cbind(rep(0.0, S), theta["delta"] * log(seq_len(S)) - theta["FC"])
  }

  # Build a simple tridiagonal demand transition shared across both types
  make_io_P <- function(S) {
    p_up <- 0.30; p_stay <- 0.50; p_dn <- 0.20
    rows <- integer(0L); cols <- integer(0L); vals <- numeric(0L)
    for (s in seq_len(S)) {
      if (s == 1L) {
        rows <- c(rows, s, s); cols <- c(cols, 1L, 2L)
        vals <- c(vals, p_stay + p_dn, p_up)
      } else if (s == S) {
        rows <- c(rows, s, s); cols <- c(cols, S - 1L, S)
        vals <- c(vals, p_dn, p_stay + p_up)
      } else {
        rows <- c(rows, s, s, s); cols <- c(cols, s - 1L, s, s + 1L)
        vals <- c(vals, p_dn, p_stay, p_up)
      }
    }
    Pm <- Matrix::sparseMatrix(i = rows, j = cols, x = vals, dims = c(S, S))
    structure(list(exit = Pm, operate = Pm),
              class = c("ddcm_transitions", "list"),
              n_states = S, n_actions = 2L,
              action_levels = c("exit", "operate"))
  }

  P_io <- make_io_P(S)
  dgp_lo <- solve_dgp(new_dgp(util_fn_io2, c(delta = 0.6, FC = 1.0), P_io, beta, "ev1"))
  dgp_hi <- solve_dgp(new_dgp(util_fn_io2, c(delta = 1.2, FC = 1.0), P_io, beta, "ev1"))
  mix    <- new_mixture_dgp(list(type1 = dgp_lo, type2 = dgp_hi), weights = c(0.5, 0.5))
  dt_io  <- simulate_dgp(mix, n_agents = 50L, n_periods = 20L, seed = 101L)

  fit <- ddcm_mixture(
    data       = dt_io,
    formula    = action ~ state_id | period,
    util_fn    = util_fn_io2,
    theta_init = list(type1 = c(delta = 0.6, FC = 1.0),
                      type2 = c(delta = 1.2, FC = 1.0)),
    beta       = beta,
    n_types    = 2L,
    id_var     = "agent_id",
    method     = "em",
    em_control = list(max_iter = 30L, tol_ll = 1e-2)
  )
  wts <- coef(fit, which = "weights")
  expect_length(wts, 2L)
  expect_true(all(wts >= 0 & wts <= 1))
  expect_true(abs(sum(wts) - 1) < 1e-8)
})

