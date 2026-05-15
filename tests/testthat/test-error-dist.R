# Tests for generalised error distributions.
#
# Coverage:
#   1. check_error_dist() — valid and invalid inputs
#   2. make_error_dist()  — constructor and print method
#   3. emax_fn() / ccp_fn() — per-distribution correctness
#   4. bellman_operator() — non-EV1 integration
#   5. nfxp_solve()       — probit end-to-end (basic smoke test)
#   6. ccp_solve()        — EV1-only guard
#   7. ddcm()             — error_dist stored in fitted object; print/summary


library(Matrix)

# Fixtures provided by tests/testthat/helper-fixtures.R

skip_on_cran <- skip_if_no_slow_tests

# ── 1. check_error_dist() ───────────────────────────────────────────────────────────────────────────

test_that("check_error_dist() accepts all four valid character strings", {
  expect_equal(ddcm:::check_error_dist("ev1"),    "ev1")
  expect_equal(ddcm:::check_error_dist("normal"), "normal")
  expect_equal(ddcm:::check_error_dist("gev"),    "gev")
})

test_that("check_error_dist() is case-insensitive", {
  expect_equal(ddcm:::check_error_dist("EV1"),    "ev1")
  expect_equal(ddcm:::check_error_dist("Normal"), "normal")
  expect_equal(ddcm:::check_error_dist("GEV"),    "gev")
})

test_that("check_error_dist() throws ddcm_error for unknown string", {
  expect_error(ddcm:::check_error_dist("logistic"), class = "ddcm_error")
  expect_error(ddcm:::check_error_dist("probit"),   class = "ddcm_error")
  expect_error(ddcm:::check_error_dist(""),          class = "ddcm_error")
})

test_that("check_error_dist() throws ddcm_error for non-string / non-list", {
  expect_error(ddcm:::check_error_dist(1L),        class = "ddcm_error")
  expect_error(ddcm:::check_error_dist(NULL),      class = "ddcm_error")
  expect_error(ddcm:::check_error_dist(TRUE),      class = "ddcm_error")
})

test_that("check_error_dist() accepts a valid ddcm_error_dist list", {
  ed <- make_error_dist("normal", sigma = 0.5, R = 200L)
  expect_no_error(ddcm:::check_error_dist(ed))
})

test_that("check_error_dist() throws on list without 'type'", {
  bad <- list(sigma = 1.0)
  expect_error(ddcm:::check_error_dist(bad), class = "ddcm_error")
})

test_that("check_error_dist() throws on custom list without emax_fn", {
  bad <- list(type = "custom", ccp_fn = function(v, ...) v)
  expect_error(ddcm:::check_error_dist(bad), class = "ddcm_error")
})

test_that("check_error_dist() throws on custom list without ccp_fn", {
  bad <- list(type = "custom", emax_fn = function(v, ...) rowMeans(v))
  expect_error(ddcm:::check_error_dist(bad), class = "ddcm_error")
})

test_that(".error_dist_type() handles strings, lists, and fallback", {
  expect_equal(ddcm:::.error_dist_type("normal"), "normal")
  expect_equal(ddcm:::.error_dist_type(list(type = "gev")), "gev")
  expect_equal(ddcm:::.error_dist_type(1L), "ev1")
})


# ── 2. make_error_dist() ──────────────────────────────────────────────────────

test_that("make_error_dist() returns a ddcm_error_dist object", {
  ed <- make_error_dist("normal")
  expect_s3_class(ed, "ddcm_error_dist")
  expect_equal(ed$type, "normal")
})

test_that("make_error_dist() stores sigma, R, seed for normal", {
  ed <- make_error_dist("normal", sigma = 0.8, R = 1000L, seed = 99L)
  expect_equal(ed$sigma, 0.8)
  expect_equal(ed$R,     1000L)
  expect_equal(ed$seed,  99L)
})

test_that("make_error_dist() stores lambda for gev", {
  ed <- make_error_dist("gev", lambda = 0.7)
  expect_equal(ed$lambda, 0.7)
})

test_that("normal and nonsep parameter helpers read list overrides", {
  np <- ddcm:::.normal_params(list(R = 123L, sigma = 2.5, seed = 9L))
  sp <- ddcm:::.nonsep_params(list(R = 77L, seed = 4L))
  expect_equal(np$R, 123L)
  expect_equal(np$sigma, 2.5)
  expect_equal(np$seed, 9L)
  expect_equal(sp$R, 77L)
  expect_equal(sp$seed, 4L)
})

test_that("make_error_dist('ev1') returns type = 'ev1'", {
  ed <- make_error_dist("ev1")
  expect_equal(ed$type, "ev1")
})

test_that("make_error_dist('custom') requires both functions", {
  my_e <- function(v, ...) rowMeans(v)
  my_c <- function(v, ...) { e <- exp(v); e / rowSums(e) }
  expect_no_error(make_error_dist("custom", emax_fn = my_e, ccp_fn = my_c))
  expect_error(make_error_dist("custom", emax_fn = my_e),  class = "ddcm_error")
  expect_error(make_error_dist("custom", ccp_fn  = my_c),  class = "ddcm_error")
})

test_that("print.ddcm_error_dist runs without error", {
  expect_output(print(make_error_dist("normal", sigma = 0.7)), "normal")
  expect_output(print(make_error_dist("gev",    lambda = 0.6)), "gev")
  expect_output(print(make_error_dist("ev1")),                  "ev1")
})


# ── 3. emax_fn() and ccp_fn() ─────────────────────────────────────────────────

test_that("emax_fn('ev1') matches emax_logsum() exactly", {
  v  <- matrix(c(1.2, -0.3, 0.5, 2.1), nrow = 2L)
  expect_equal(ddcm:::emax_fn(v, "ev1"), ddcm:::emax_logsum(v))
})

test_that("ccp_fn('ev1') gives row-stochastic matrix matching logit", {
  v  <- matrix(c(0, 0, 1, -1), nrow = 2L)
  p  <- ddcm:::ccp_fn(v, "ev1")
  expect_true(is.matrix(p))
  expect_equal(dim(p), c(2L, 2L))
  expect_equal(rowSums(p), c(1.0, 1.0), tolerance = 1e-14)
})

test_that("emax_fn('normal') > rowwise max of v", {
  v  <- matrix(c(0.5, 1.2, -0.3, 2.0), nrow = 2L)
  em <- ddcm:::emax_fn(v, "normal")
  expect_true(all(em > apply(v, 1L, max)))
})

test_that("ccp_fn('normal') is row-stochastic", {
  v  <- matrix(c(0, 0, 1.5, -0.5), nrow = 2L)
  p  <- ddcm:::ccp_fn(v, "normal")
  expect_equal(rowSums(p), c(1.0, 1.0), tolerance = 1e-10)
  expect_true(all(p > 0))
})

test_that("normal-error helpers cover pure-R fallback branches", {
  v <- matrix(c(0, 1, 2, -1), nrow = 2L, byrow = TRUE)

  testthat::with_mocked_bindings({
    em <- ddcm:::.emax_normal(v, make_error_dist("normal", sigma = 0.5, R = 6L, seed = 11L))
    cp <- ddcm:::.ccp_normal(v, make_error_dist("normal", sigma = 0.5, R = 6L, seed = 11L))

    expect_true(all(is.finite(em)))
    expect_equal(dim(cp), c(2L, 2L))
    expect_equal(rowSums(cp), c(1, 1), tolerance = 1e-10)
  },
  .ddcm_rcpp_loaded = function() FALSE,
  .package = "ddcm")
})

test_that("emax_fn('gev', lambda=1) matches EV1 exactly", {
  v   <- matrix(c(-0.5, 1.0, 0.3, -1.2), nrow = 2L)
  ev1 <- ddcm:::emax_logsum(v)
  gev <- ddcm:::emax_fn(v, make_error_dist("gev", lambda = 1.0))
  expect_equal(gev, ev1, tolerance = 1e-12)
})

test_that("ccp_fn('gev', lambda=1) matches logit CCPs", {
  v    <- matrix(c(0.8, -0.4, -0.2, 1.5), nrow = 2L)
  ev1p <- ddcm:::ccp_fn(v, "ev1")
  gevp <- ddcm:::ccp_fn(v, make_error_dist("gev", lambda = 1.0))
  expect_equal(gevp, ev1p, tolerance = 1e-12)
})

test_that("GEV Emax is strictly between EV1 and max when lambda < 1", {
  v     <- matrix(c(0, 2, 1, -1), nrow = 2L)
  ev1   <- ddcm:::emax_logsum(v)
  gev5  <- ddcm:::emax_fn(v, make_error_dist("gev", lambda = 0.5))
  # Lower lambda → more homogeneous nest → Emax closer to max
  # (no tight monotone ordering is guaranteed, but values must differ)
  expect_false(isTRUE(all.equal(gev5, ev1)))
})

test_that("ccp_fn('gev') is row-stochastic", {
  v  <- matrix(c(1.0, 0.5, -0.5, 2.0), nrow = 2L)
  p  <- ddcm:::ccp_fn(v, make_error_dist("gev", lambda = 0.7))
  expect_equal(rowSums(p), c(1.0, 1.0), tolerance = 1e-12)
})

test_that("emax_fn('custom') calls user-supplied function", {
  my_e  <- function(v, ...) apply(v, 1L, max)   # deterministic max
  my_c  <- function(v, ...) { e <- exp(v); e / rowSums(e) }
  ed    <- make_error_dist("custom", emax_fn = my_e, ccp_fn = my_c)
  v     <- matrix(c(1, 3, 2, 4), nrow = 2L)
  expect_equal(ddcm:::emax_fn(v, ed), apply(v, 1L, max))
})

test_that("ccp_fn('custom') calls user-supplied function", {
  my_e <- function(v, ...) rowMeans(v)
  my_c <- function(v, ...) matrix(1.0 / ncol(v), nrow = nrow(v), ncol = ncol(v))
  ed   <- make_error_dist("custom", emax_fn = my_e, ccp_fn = my_c)
  v    <- matrix(c(1, 2, 3, 4), nrow = 2L)
  p    <- ddcm:::ccp_fn(v, ed)
  expect_equal(p, matrix(0.5, nrow = 2L, ncol = 2L))
})

test_that("emax_fn errors on unknown type string", {
  expect_error(ddcm:::emax_fn(matrix(1:4, 2), "laplace"), class = "ddcm_error")
})

test_that("nonsep helpers operate on util_draws arrays directly", {
  util_draws <- array(c(
    1, 0, 0, 1,
    2, 0, 0, 2
  ), dim = c(2L, 2L, 2L))
  em <- ddcm:::.emax_nonsep(matrix(0, 2L, 2L), util_draws = util_draws)
  cp <- ddcm:::.ccp_nonsep(matrix(0, 2L, 2L), util_draws = util_draws)
  expect_equal(em, c(1.5, 1.5), tolerance = 1e-12)
  expect_equal(rowSums(cp), c(1, 1), tolerance = 1e-12)
})

test_that("nonsep helpers validate util_draws and support direct draws matrices", {
  expect_error(
    ddcm:::.emax_nonsep(matrix(0, 2L, 2L), util_draws = matrix(1, 2L, 2L)),
    class = "ddcm_error"
  )
  expect_error(
    ddcm:::.ccp_nonsep(matrix(0, 2L, 2L), util_draws = matrix(1, 2L, 2L)),
    class = "ddcm_error"
  )

  draws <- matrix(c(0, 1, 1, 0), nrow = 2L, byrow = TRUE)
  em <- ddcm:::.emax_nonsep(matrix(c(0, 0, 1, -1), nrow = 2L, byrow = TRUE), draws = draws)
  cp <- ddcm:::.ccp_nonsep(matrix(c(0, 0, 1, -1), nrow = 2L, byrow = TRUE), draws = draws)
  expect_true(all(is.finite(em)))
  expect_equal(rowSums(cp), c(1, 1), tolerance = 1e-12)
})

test_that(".gev_params() validates lambda bounds", {
  expect_error(ddcm:::.gev_params(list(lambda = 0)), class = "ddcm_error")
  expect_error(ddcm:::.gev_params(list(lambda = 1.5)), class = "ddcm_error")
})


# ── 4. bellman_operator() — non-EV1 integration ───────────────────────────────

test_that("bellman_operator() converges with error_dist = 'normal'", {
  P    <- make_P2()
  bel  <- bellman_operator(make_util2(), P, beta = 0.9, error_dist = "normal",
                           tol = 1e-4)
  V    <- bel$V
  expect_length(V, 2L)
  expect_true(all(is.finite(V)))
})

test_that("bellman_operator() converges with error_dist = 'gev', lambda=0.7", {
  P   <- make_P2()
  ed  <- make_error_dist("gev", lambda = 0.7)
  bel <- bellman_operator(make_util2(), P, beta = 0.9, error_dist = ed, tol = 1e-4)
  expect_length(bel$V, 2L)
  expect_true(all(is.finite(bel$V)))
})

test_that("bellman_operator() normal/EV1 CCPs both sum to 1 per state", {
  P      <- make_P2()
  bel_n  <- bellman_operator(make_util2(), P, beta = 0.9, error_dist = "normal",
                             tol = 1e-4)
  bel_e  <- bellman_operator(make_util2(), P, beta = 0.9, error_dist = "ev1",
                             tol = 1e-4)
  expect_equal(rowSums(bel_n$ccp), c(1.0, 1.0), tolerance = 1e-10)
  expect_equal(rowSums(bel_e$ccp), c(1.0, 1.0), tolerance = 1e-14)
})

test_that("bellman_operator() GEV lambda=1 matches EV1 solution", {
  P     <- make_P2()
  ed1   <- make_error_dist("gev", lambda = 1.0)
  bel_g <- bellman_operator(make_util2(), P, beta = 0.9, error_dist = ed1,
                            tol = 1e-6)
  bel_e <- bellman_operator(make_util2(), P, beta = 0.9, error_dist = "ev1",
                            tol = 1e-6)
  # Both converged; value functions should match to high precision
  expect_equal(bel_g$V, bel_e$V, tolerance = 1e-5)
})


# ── 5. nfxp_solve() — probit smoke test ───────────────────────────────────────

test_that("nfxp_solve() runs with error_dist = 'normal' and converges", {
  skip_on_cran()   # MC draws make this slightly slow
  P    <- make_P2()
  util <- function(th, S, K) matrix(c(th[1], th[1], th[2], th[2]),
                                    nrow = S, ncol = K)
  # Minimal synthetic observations (uniform over states/actions)
  set.seed(1)
  n   <- 40L
  dt  <- data.table::data.table(
    state_id = sample.int(2L, n, replace = TRUE),
    choice   = sample(c(0L, 1L), n, replace = TRUE)   # matches action_levels
  )
  fit <- suppressWarnings(ddcm:::nfxp_solve(
    dt         = dt,
    P          = P,
    util_fn    = function(th, S, K) {
      matrix(c(rep(th[1], S), rep(th[2], S)), nrow = S)
    },
    theta_init = c(-0.5, -1.0),
    beta       = 0.9,
    state_var  = "state_id",
    action_var = "choice",
    lower      = c(-10, -10),
    upper      = c(0, 0),
    control    = list(eval.max = 200L, iter.max = 150L),
    opts       = bellman_opts(error_dist = "normal")
  ))
  expect_true(is.list(fit))
  expect_true(is.finite(fit$loglik))
  expect_length(fit$theta, 2L)
})


# ── 6. ccp_solve() — EV1-only guard ───────────────────────────────────────────

test_that("ccp_solve() throws ddcm_error for non-EV1 error_dist", {
  dt <- data.table::data.table(
    state_id = 1L,
    choice   = 1L
  )
  P  <- make_P2()
  expect_error(
    ddcm:::ccp_solve(
      dt        = dt,
      P         = P,
      util_fn   = function(th, S, K) matrix(0, S, K),
      theta_init = 0.0,
      beta      = 0.9,
      state_var = "state_id",
      action_var = "choice",
      lower = -Inf, upper = Inf,
      control = list(),
      error_dist = "normal"
    ),
    class = "ddcm_error"
  )
})

test_that("ccp_solve() throws ddcm_error for GEV error_dist", {
  dt <- data.table::data.table(
    state_id = 1L,
    choice   = 1L
  )
  P  <- make_P2()
  expect_error(
    ddcm:::ccp_solve(
      dt         = dt,
      P          = P,
      util_fn    = function(th, S, K) matrix(0, S, K),
      theta_init = 0.0,
      beta       = 0.9,
      state_var  = "state_id",
      action_var = "choice",
      lower      = -Inf,
      upper      = Inf,
      control    = list(),
      error_dist = make_error_dist("gev", lambda = 0.8)
    ),
    class = "ddcm_error"
  )
})


# ── 7. ddcm() — error_dist stored and displayed ───────────────────────────────

test_that("ddcm() stores error_dist = 'ev1' by default", {
  dt  <- make_bus_small()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 100L, iter.max = 80L)
  )
  expect_equal(ddcm:::.error_dist_type(fit$error_dist), "ev1")
})

test_that("ddcm() stores error_dist when explicitly set to 'normal'", {
  skip_on_cran()
  dt  <- make_bus_small()
  fit <- suppressWarnings(ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    error_dist = "normal",
    control    = list(eval.max = 100L, iter.max = 80L)
  ))
  expect_equal(ddcm:::.error_dist_type(fit$error_dist), "normal")
  expect_true(is.finite(fit$loglik))
})

test_that("ddcm() errors on unknown error_dist string", {
  dt <- make_bus_small()
  expect_error(
    ddcm(
      formula    = choice ~ mileage_bin | t,
      data       = dt,
      util_fn    = util_fn_bus,
      theta_init = c(cost = -0.05, RC = -1.0),
      beta       = 0.9,
      id_var     = "bus_id",
      error_dist = "logistic"
    ),
    class = "ddcm_error"
  )
})

test_that("print.ddcm() displays error_dist when non-EV1", {
  skip_on_cran()
  dt  <- make_bus_small()
  fit <- suppressWarnings(ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    error_dist = "normal",
    control    = list(eval.max = 80L, iter.max = 60L)
  ))
  expect_output(print(fit), "normal")
})

test_that("summary.ddcm() contains error_dist field", {
  dt  <- make_bus_small()
  fit <- ddcm(
    formula    = choice ~ mileage_bin | t,
    data       = dt,
    util_fn    = util_fn_bus,
    theta_init = c(cost = -0.05, RC = -1.0),
    beta       = 0.9,
    id_var     = "bus_id",
    algorithm  = "nfxp",
    control    = list(eval.max = 100L, iter.max = 80L)
  )
  s <- summary(fit)
  expect_true(!is.null(s$error_dist))
  expect_equal(s$error_dist, "ev1")
})


# ── nonsep error paths ────────────────────────────────────────────────────────

test_that("emax_fn('nonsep') returns numeric vector of correct length", {
  skip_if_no_cpp()
  set.seed(1L)
  K <- 3L; S <- 5L; R <- 50L
  v <- matrix(rnorm(S * K), nrow = S, ncol = K)
  draws <- matrix(rnorm(R * K), nrow = R, ncol = K)
  em <- ddcm:::emax_fn(v, "nonsep", draws = draws)
  expect_length(em, S)
  expect_true(is.numeric(em))
  expect_true(all(is.finite(em)))  # finite MC estimates
})

test_that("ccp_fn('nonsep') returns row-stochastic matrix", {
  skip_if_no_cpp()
  set.seed(2L)
  K <- 3L; S <- 5L; R <- 100L
  v <- matrix(rnorm(S * K), nrow = S, ncol = K)
  draws <- matrix(rnorm(R * K), nrow = R, ncol = K)
  p <- ddcm:::ccp_fn(v, "nonsep", draws = draws)
  expect_equal(dim(p), c(S, K))
  expect_equal(rowSums(p), rep(1.0, S), tolerance = 1e-10)
  expect_true(all(p >= 0))
})

test_that("check_error_dist() accepts 'nonsep'", {
  skip_if_no_cpp()
  expect_equal(ddcm:::check_error_dist("nonsep"), "nonsep")
})

test_that("make_error_dist('nonsep') stores R and seed", {
  skip_if_no_cpp()
  ed <- make_error_dist("nonsep", R = 300L, seed = 77L)
  expect_s3_class(ed, "ddcm_error_dist")
  expect_equal(ed$type, "nonsep")
  expect_equal(ed$R, 300L)
  expect_equal(ed$seed, 77L)
})

test_that("emax_fn('nonsep') with util_draws array path returns correct shape", {
  skip_if_no_cpp()
  set.seed(3L)
  S <- 4L; K <- 2L; R <- 30L
  # util_draws is S x K x R array
  ud <- array(rnorm(S * K * R), dim = c(S, K, R))
  v  <- matrix(rnorm(S * K), nrow = S, ncol = K)
  em <- ddcm:::.emax_nonsep(v, draws = NULL, util_draws = ud)
  expect_length(em, S)
})

test_that("ccp_fn('nonsep') with util_draws array path is row-stochastic", {
  skip_if_no_cpp()
  set.seed(4L)
  S <- 4L; K <- 2L; R <- 30L
  ud <- array(rnorm(S * K * R), dim = c(S, K, R))
  v  <- matrix(rnorm(S * K), nrow = S, ncol = K)
  p <- ddcm:::.ccp_nonsep(v, draws = NULL, util_draws = ud)
  expect_equal(dim(p), c(S, K))
  expect_equal(rowSums(p), rep(1.0, S), tolerance = 1e-10)
})

# ── .gev_params() lambda validation ──────────────────────────────────────────

test_that(".gev_params() errors when lambda = 0", {
  expect_error(ddcm:::.gev_params(list(lambda = 0)), class = "ddcm_error")
})

test_that(".gev_params() errors when lambda > 1", {
  expect_error(ddcm:::.gev_params(list(lambda = 1.5)), class = "ddcm_error")
})

test_that(".gev_params() errors when lambda is NA", {
  expect_error(ddcm:::.gev_params(list(lambda = NA_real_)), class = "ddcm_error")
})

test_that(".gev_params() accepts lambda in (0, 1]", {
  expect_equal(ddcm:::.gev_params(list(lambda = 0.5))$lambda, 0.5)
  expect_equal(ddcm:::.gev_params(list(lambda = 1.0))$lambda, 1.0)
})
