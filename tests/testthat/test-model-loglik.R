# Tests for R0b shared model-likelihood helpers
# .as_dense_P(), .solve_model(), .obs_loglik() in R/model_loglik.R

library(Matrix)

# ── Local fixtures ─────────────────────────────────────────────────────────────

make_P2_ml <- function() {
  P0 <- Matrix::sparseMatrix(
    i = c(1L, 1L, 2L, 2L), j = c(1L, 2L, 1L, 2L),
    x = c(0.8, 0.2, 0.3, 0.7), dims = c(2L, 2L)
  )
  P1 <- Matrix::sparseMatrix(
    i = c(1L, 1L, 2L, 2L), j = c(1L, 2L, 1L, 2L),
    x = c(0.4, 0.6, 0.5, 0.5), dims = c(2L, 2L)
  )
  structure(
    list("0" = P0, "1" = P1),
    class         = c("ddcm_transitions", "list"),
    n_states      = 2L,
    n_actions     = 2L,
    action_levels = c(0L, 1L)
  )
}

make_util_fn_ml <- function() {
  # Action-1 intercept utility: action 0 (index 1) gets theta[1], action 1 gets 0
  function(theta, S, K) {
    util <- matrix(0.0, nrow = S, ncol = K)
    util[, 1L] <- theta[1L]
    util
  }
}

# ── .as_dense_P() ─────────────────────────────────────────────────────────────

test_that(".as_dense_P() returns a list of plain base matrices", {
  P      <- make_P2_ml()
  result <- ddcm:::.as_dense_P(P)

  expect_type(result, "list")
  expect_length(result, 2L)
  expect_true(is.matrix(result[[1L]]))
  expect_true(is.matrix(result[[2L]]))
  expect_false(is(result[[1L]], "Matrix"))
})

test_that(".as_dense_P() strips the ddcm_transitions S3 class from the list", {
  P      <- make_P2_ml()
  result <- ddcm:::.as_dense_P(P)

  expect_false(inherits(result, "ddcm_transitions"))
})

test_that(".as_dense_P() preserves matrix dimensions", {
  P      <- make_P2_ml()
  result <- ddcm:::.as_dense_P(P)

  expect_equal(dim(result[[1L]]), c(2L, 2L))
  expect_equal(dim(result[[2L]]), c(2L, 2L))
})

test_that(".as_dense_P() preserves row-stochastic property", {
  P      <- make_P2_ml()
  result <- ddcm:::.as_dense_P(P)

  for (m in result) {
    expect_equal(rowSums(m), rep(1.0, nrow(m)), tolerance = 1e-12)
  }
})

test_that(".as_dense_P() works on a plain list of dense matrices", {
  P_plain <- list(
    matrix(c(0.6, 0.4, 0.3, 0.7), 2L, 2L, byrow = TRUE),
    matrix(c(0.9, 0.1, 0.5, 0.5), 2L, 2L, byrow = TRUE)
  )
  result <- ddcm:::.as_dense_P(P_plain)

  expect_true(is.matrix(result[[1L]]))
  expect_equal(result[[1L]], P_plain[[1L]])
  expect_equal(result[[2L]], P_plain[[2L]])
})

test_that(".as_dense_P() preserves cell values from sparse input", {
  P      <- make_P2_ml()
  result <- ddcm:::.as_dense_P(P)

  expect_equal(result[[1L]][1L, 1L], 0.8, tolerance = 1e-14)
  expect_equal(result[[1L]][1L, 2L], 0.2, tolerance = 1e-14)
  expect_equal(result[[2L]][2L, 1L], 0.5, tolerance = 1e-14)
})

# ── .obs_loglik() ─────────────────────────────────────────────────────────────

test_that(".obs_loglik() returns log of selected CCP entries", {
  ccp   <- matrix(c(0.8, 0.6, 0.2, 0.4), nrow = 2L, ncol = 2L)
  obs_s <- c(1L, 2L, 1L, 2L)
  obs_a <- c(1L, 1L, 2L, 2L)

  result   <- ddcm:::.obs_loglik(ccp, obs_s, obs_a)
  expected <- log(c(0.8, 0.6, 0.2, 0.4))

  expect_equal(result, expected, tolerance = 1e-14)
})

test_that(".obs_loglik() returns a numeric vector of length n_obs", {
  set.seed(1L)
  ccp   <- matrix(runif(10L), nrow = 5L, ncol = 2L)
  ccp   <- ccp / rowSums(ccp)
  obs_s <- sample(1:5, 20L, replace = TRUE)
  obs_a <- sample(1:2, 20L, replace = TRUE)

  result <- ddcm:::.obs_loglik(ccp, obs_s, obs_a)
  expect_length(result, 20L)
  expect_type(result, "double")
})

test_that(".obs_loglik() values are all <= 0 (log of probability)", {
  set.seed(2L)
  ccp   <- matrix(runif(20L), nrow = 5L, ncol = 4L)
  ccp   <- ccp / rowSums(ccp)
  obs_s <- sample(1:5, 50L, replace = TRUE)
  obs_a <- sample(1:4, 50L, replace = TRUE)

  result <- ddcm:::.obs_loglik(ccp, obs_s, obs_a)
  expect_true(all(result <= 0.0))
})

test_that(".obs_loglik() clamps zero probabilities to .Machine$double.eps", {
  ccp   <- matrix(c(1.0, 1.0, 0.0, 0.0), nrow = 2L, ncol = 2L)
  obs_s <- c(1L, 2L)
  obs_a <- c(2L, 2L)  # both select the zero-probability action

  result <- ddcm:::.obs_loglik(ccp, obs_s, obs_a)
  expect_true(all(is.finite(result)))
  expect_equal(result, rep(log(.Machine$double.eps), 2L))
})

test_that(".obs_loglik() handles single-observation case", {
  ccp    <- matrix(c(0.7, 0.3), nrow = 1L, ncol = 2L)
  result <- ddcm:::.obs_loglik(ccp, obs_s = 1L, obs_a = 1L)
  expect_equal(result, log(0.7), tolerance = 1e-14)
})

# ── .solve_model() ─────────────────────────────────────────────────────────────

test_that(".solve_model() returns a named list with required elements", {
  P    <- make_P2_ml()
  ufn  <- make_util_fn_ml()
  opts <- bellman_opts(engine = "r")

  sol <- ddcm:::.solve_model(
    theta = c(1.0), util_fn = ufn,
    P = P, beta = 0.9, S = 2L, K = 2L, opts = opts
  )

  expect_type(sol, "list")
  expect_true(all(c("ccp", "V", "EV", "bel", "P_used") %in% names(sol)))
})

test_that(".solve_model() ccp is an S x K matrix", {
  P    <- make_P2_ml()
  ufn  <- make_util_fn_ml()
  opts <- bellman_opts(engine = "r")

  sol <- ddcm:::.solve_model(
    theta = c(1.0), util_fn = ufn,
    P = P, beta = 0.9, S = 2L, K = 2L, opts = opts
  )

  expect_true(is.matrix(sol$ccp))
  expect_equal(dim(sol$ccp), c(2L, 2L))
})

test_that(".solve_model() CCP rows sum to 1 under EV1 errors", {
  P    <- make_P2_ml()
  ufn  <- make_util_fn_ml()
  opts <- bellman_opts(engine = "r")

  sol <- ddcm:::.solve_model(
    theta = c(0.5), util_fn = ufn,
    P = P, beta = 0.9, S = 2L, K = 2L, opts = opts
  )

  expect_equal(rowSums(sol$ccp), rep(1.0, 2L), tolerance = 1e-8)
})

test_that(".solve_model() preferred action has higher CCP (monotone in utility)", {
  P    <- make_P2_ml()
  ufn  <- make_util_fn_ml()  # action 1 gets theta[1] bonus
  opts <- bellman_opts(engine = "r")

  sol_pos <- ddcm:::.solve_model(
    theta = c(2.0), util_fn = ufn,
    P = P, beta = 0.9, S = 2L, K = 2L, opts = opts
  )
  sol_neg <- ddcm:::.solve_model(
    theta = c(-2.0), util_fn = ufn,
    P = P, beta = 0.9, S = 2L, K = 2L, opts = opts
  )

  # When theta > 0, action 1 (index 1) should dominate in all states
  expect_true(all(sol_pos$ccp[, 1L] > 0.5))
  # When theta < 0, action 2 (index 2) should dominate
  expect_true(all(sol_neg$ccp[, 2L] > 0.5))
})

test_that(".solve_model() P_used equals input P when no gamma/transition_model", {
  P    <- make_P2_ml()
  ufn  <- make_util_fn_ml()
  opts <- bellman_opts(engine = "r")

  sol <- ddcm:::.solve_model(
    theta = c(1.0), util_fn = ufn,
    P = P, beta = 0.9, S = 2L, K = 2L, opts = opts
  )

  expect_identical(sol$P_used, P)
})

test_that(".solve_model() returns NULL when util_fn throws an error", {
  P       <- make_P2_ml()
  bad_ufn <- function(theta, S, K) stop("bad utility")
  opts    <- bellman_opts(engine = "r")

  sol <- ddcm:::.solve_model(
    theta = c(1.0), util_fn = bad_ufn,
    P = P, beta = 0.9, S = 2L, K = 2L, opts = opts
  )

  expect_null(sol)
})

test_that(".solve_model() returns NULL when util_fn returns non-matrix", {
  P       <- make_P2_ml()
  bad_ufn <- function(theta, S, K) "not a matrix"
  opts    <- bellman_opts(engine = "r")

  sol <- ddcm:::.solve_model(
    theta = c(1.0), util_fn = bad_ufn,
    P = P, beta = 0.9, S = 2L, K = 2L, opts = opts
  )

  expect_null(sol)
})

test_that(".solve_model() is deterministic across calls with same inputs", {
  P    <- make_P2_ml()
  ufn  <- make_util_fn_ml()
  opts <- bellman_opts(engine = "r")

  sol1 <- ddcm:::.solve_model(c(1.2), ufn, P, 0.95, 2L, 2L, opts)
  sol2 <- ddcm:::.solve_model(c(1.2), ufn, P, 0.95, 2L, 2L, opts)

  expect_equal(sol1$ccp, sol2$ccp)
  expect_equal(sol1$V,   sol2$V)
})

# ── Integration: shared helpers agree with direct bellman_operator() call ──────

test_that(".solve_model() + .obs_loglik() NLL matches bellman_operator() + manual indexing", {
  P     <- make_P2_ml()
  ufn   <- make_util_fn_ml()
  opts  <- bellman_opts(engine = "r")
  beta  <- 0.9
  S     <- 2L
  K     <- 2L
  theta <- c(1.5)

  set.seed(42L)
  obs_s <- sample(1:S, 50L, replace = TRUE)
  obs_a <- sample(1:K, 50L, replace = TRUE)

  # Via shared helpers
  sol  <- ddcm:::.solve_model(theta, ufn, P, beta, S, K, opts)
  nll1 <- -sum(ddcm:::.obs_loglik(sol$ccp, obs_s, obs_a))

  # Direct computation
  util <- ufn(theta, S, K)
  bel  <- bellman_operator(util, P, beta, opts = opts)
  nll2 <- -sum(log(pmax(bel$ccp[cbind(obs_s, obs_a)], .Machine$double.eps)))

  expect_equal(nll1, nll2, tolerance = 1e-10)
})

test_that(".obs_loglik() + .as_dense_P() dense conversion is consistent", {
  P      <- make_P2_ml()
  dense  <- ddcm:::.as_dense_P(P)

  ufn   <- make_util_fn_ml()
  opts  <- bellman_opts(engine = "r")
  sol   <- ddcm:::.solve_model(c(0.8), ufn, P, 0.9, 2L, 2L, opts)

  # P_used in the solution is the same object as P (plain case)
  # so .as_dense_P(sol$P_used) must match .as_dense_P(P)
  dense2 <- ddcm:::.as_dense_P(sol$P_used)
  expect_equal(dense[[1L]], dense2[[1L]])
  expect_equal(dense[[2L]], dense2[[2L]])
})

test_that(".obs_loglik() scalar sum equals -NLL component for all-correct predictions", {
  # When CCP is 1 for the chosen action, log-lik should be 0
  ccp   <- matrix(c(1.0, 0.0, 0.0, 1.0), nrow = 2L, ncol = 2L)
  obs_s <- c(1L, 2L)
  obs_a <- c(1L, 2L)  # agent always picks the action with prob 1

  result <- ddcm:::.obs_loglik(ccp, obs_s, obs_a)
  expect_equal(result, c(0.0, 0.0), tolerance = 1e-14)
})

test_that(".na_vcov() returns a named all-NA matrix", {
  vc <- ddcm:::.na_vcov(2L, c("alpha", "beta"))
  expect_equal(dim(vc), c(2L, 2L))
  expect_true(all(is.na(vc)))
  expect_identical(rownames(vc), c("alpha", "beta"))
  expect_identical(colnames(vc), c("alpha", "beta"))
})

test_that(".compute_vcov() inverts a well-behaved Hessian", {
  theta <- c(alpha = 1, beta = -2)
  nll <- function(par) 0.5 * sum(par^2)
  vc <- ddcm:::.compute_vcov(theta, nll)

  expect_equal(dim(vc), c(2L, 2L))
  expect_equal(unname(diag(vc)), c(1, 1), tolerance = 1e-8)
  expect_identical(rownames(vc), names(theta))
})

test_that(".compute_vcov() falls back to all-NA matrix for degenerate Hessian", {
  theta <- c(alpha = 1, beta = -2)
  nll <- function(par) 1
  vc <- suppressWarnings(ddcm:::.compute_vcov(theta, nll))

  expect_equal(dim(vc), c(2L, 2L))
  expect_true(all(is.na(vc)))
})

test_that(".format_coef_table() adds inference columns when vc is available", {
  theta <- c(alpha = 1, beta = -2)
  vc <- diag(c(4, 9))
  tbl <- ddcm:::.format_coef_table(theta, vc)

  expect_true(all(c("Estimate", "Std. Error", "z value", "Pr(>|z|)") %in% names(tbl)))
  expect_equal(tbl$`Std. Error`, c(2, 3), tolerance = 1e-12)
})
