# Tests for jointly estimated transition parameters.
#
# Tests:
#  1. new_transition_model() constructors + check_transition_model()
#  2. gamma_dim() returns correct counts
#  3. gamma_names_default() returns correct names
#  4. build_P_from_gamma() – ordered_logit: valid row-stochastic matrix
#  5. build_P_from_gamma() – ordered_logit, include_location = FALSE
#  6. build_P_from_gamma() – mnl: valid row-stochastic matrix
#  7. build_P_from_gamma() – custom: delegated to user function
#  8. precompute_mnl_features() materialises correct tensor
#  9. .extract_trans_pairs() extracts correct triples
# 10. .trans_loglik_vec() computes correct log-likelihood
# 11. print.ddcm_transition_model() prints without error
# 12. check_transition_model() rejects bad inputs
# 13. End-to-end ddcm() with transition_model (ordered_logit)
# 14. End-to-end ddcm() with transition_model (custom)
# 15. coef(fit_joint, which = "all/theta/gamma") works
# 16. coef() backward-compatible for non-joint models
# 17. logLik() df includes gamma parameters
# 18. vcov() returns (n_theta + n_gamma) x (n_theta + n_gamma) matrix
# 19. print(fit_joint) shows gamma block
# 20. summary(fit_joint) includes gamma in coef table
# 21. validation: gamma_init required when transition_model set
# 22. validation: joint only for infinite horizon
# 23. validation: joint rejects non-nfxp algorithm
# 24. validation: gamma_init wrong length throws error in nfxp_solve_joint()

library(ddcm)
library(data.table)

# ── Shared helpers ─────────────────────────────────────────────────────────────

.make_dummy_dt <- function(S = 4L, K = 2L, N = 200L, seed = 42L) {
  set.seed(seed)
  data.table(
    id      = rep(1:20, each = N / 20L),
    t       = rep(1:(N / 20L), times = 20L),
    state   = sample(seq_len(S), N, replace = TRUE),
    action  = sample(seq_len(K), N, replace = TRUE)
  )
}

.make_bus_dt <- function(S = 5L, seed = 42L) {
  # Simple synthetic bus panel: state 1..S, action 1=maintain 2=replace
  # Transitions: maintain advances 1 state w.p. 0.6 (stays w.p. 0.4);
  #              replace always goes to state 1.
  set.seed(seed)
  n_agents <- 40L; n_periods <- 30L
  N <- n_agents * n_periods
  id <- rep(seq_len(n_agents), each = n_periods)
  t  <- rep(seq_len(n_periods), times = n_agents)
  s  <- integer(N)
  a  <- integer(N)
  s[seq(1, N, by = n_periods)] <- 1L
  for (i in seq_len(n_agents)) {
    idx0 <- (i - 1L) * n_periods + 1L
    for (j in seq_len(n_periods)) {
      row <- idx0 + j - 1L
      ai  <- if (s[row] >= S) 2L else sample(1:2, 1, prob = c(0.85, 0.15))
      a[row] <- ai
      if (j < n_periods) {
        s[row + 1L] <- if (ai == 2L) 1L else
          min(s[row] + sample(0:1, 1, prob = c(0.4, 0.6)), S)
      }
    }
  }
  data.table(id = id, t = t, state = s, action = a)
}

# Shared S, K, action_levels
S_test <- 4L
K_test <- 2L
al_test <- c(1L, 2L)

# ── 1. Constructors ────────────────────────────────────────────────────────────

test_that("new_transition_model('ordered_logit') creates a valid object", {
  tm <- new_transition_model("ordered_logit")
  expect_s3_class(tm, "ddcm_transition_model")
  expect_equal(tm$type, "ordered_logit")
  expect_true(tm$include_location)
})

test_that("new_transition_model('ordered_logit', include_location=FALSE) works", {
  tm <- new_transition_model("ordered_logit", include_location = FALSE)
  expect_false(tm$include_location)
})

test_that("new_transition_model('mnl') requires features_fn", {
  expect_error(
    new_transition_model("mnl"),
    regexp = "features_fn"
  )
  tm <- new_transition_model(
    "mnl",
    features_fn = function(s_from, s_to, a, S, K) c(s_to),
    n_features = 1L
  )
  expect_equal(tm$type, "mnl")
  expect_equal(tm$n_features, 1L)
})

test_that("new_transition_model('mnl') accepts candidate_fn", {
  tm <- new_transition_model(
    "mnl",
    features_fn = function(s_from, s_to, a, S, K) c(s_to - s_from),
    candidate_fn = function(s_from, a, S, K) unique(pmax(1L, pmin(S, c(s_from, s_from + 1L)))),
    n_features = 1L
  )
  expect_true(is.function(tm$candidate_fn))
})

test_that("new_transition_model('custom') requires transition_fn", {
  expect_error(
    new_transition_model("custom"),
    regexp = "transition_fn"
  )
  tm <- new_transition_model(
    "custom",
    transition_fn = function(gamma, S, K) stop("never called"),
    gamma_names = c("p")
  )
  expect_equal(tm$type, "custom")
})

# ── 2. gamma_dim ──────────────────────────────────────────────────────────────

test_that("gamma_dim returns correct counts for ordered_logit", {
  tm_loc  <- new_transition_model("ordered_logit", include_location = TRUE)
  tm_noloc <- new_transition_model("ordered_logit", include_location = FALSE)
  S <- 5L; K <- 3L
  # With location: K * S
  expect_equal(gamma_dim(tm_loc,   S, K), K * S)
  # Without location: K * (S-1)
  expect_equal(gamma_dim(tm_noloc, S, K), K * (S - 1L))
})

test_that("gamma_dim returns n_features for mnl", {
  tm <- new_transition_model(
    "mnl",
    features_fn = function(s_from, s_to, a, S, K) c(s_to, s_to^2),
    n_features = 2L
  )
  expect_equal(gamma_dim(tm, 6L, 2L), 2L)
})

test_that("gamma_dim returns NA for custom", {
  tm <- new_transition_model(
    "custom",
    transition_fn = function(gamma, S, K) list()
  )
  expect_true(is.na(gamma_dim(tm, 4L, 2L)))
})

# ── 3. gamma_names_default ─────────────────────────────────────────────────────

test_that("gamma_names_default produces correct names for ordered_logit", {
  tm  <- new_transition_model("ordered_logit", include_location = TRUE)
  nms <- gamma_names_default(tm, S = 4L, K = 2L, action_levels = c("m", "r"))
  # S=4: 3 cutpoints + 1 loc per action = 4 per action × 2 actions = 8
  expect_length(nms, 8L)
  expect_true(all(grepl("^(cut|loc)_", nms)))
  expect_true(any(grepl("^cut_m_1$", nms)))
  expect_true(any(grepl("^loc_r$", nms)))
})

test_that("gamma_names_default produces correct names for ordered_logit (no loc)", {
  tm  <- new_transition_model("ordered_logit", include_location = FALSE)
  nms <- gamma_names_default(tm, S = 3L, K = 2L, action_levels = c("a", "b"))
  # S=3: 2 cutpoints × 2 actions = 4
  expect_length(nms, 4L)
  expect_false(any(grepl("^loc_", nms)))
})

test_that("gamma_names_default produces mnl feature names", {
  tm  <- new_transition_model(
    "mnl",
    features_fn = function(s_from, s_to, a, S, K) c(1, s_to),
    n_features = 2L
  )
  nms <- gamma_names_default(tm, 4L, 2L)
  expect_equal(nms, c("mnl_feat_1", "mnl_feat_2"))
})

# ── 4. build_P_from_gamma – ordered_logit (with location) ─────────────────────

test_that("build_P_from_gamma ordered_logit returns row-stochastic P", {
  S <- 5L; K <- 2L
  tm <- new_transition_model("ordered_logit", include_location = TRUE)
  # K*S = 10 parameters
  gamma <- c(-1, 0, 0, 0, 0.2,   # action 1: 4 cutpoints + slope
              -1, 0, 0, 0, 0.0)  # action 2
  P_g <- build_P_from_gamma(tm, gamma, S, K, al_test)
  expect_s3_class(P_g, "ddcm_transitions")
  expect_equal(attr(P_g, "n_states"), S)
  expect_equal(attr(P_g, "n_actions"), K)
  for (k in seq_len(K)) {
    Pk <- as.matrix(P_g[[k]])
    rs <- rowSums(Pk)
    expect_true(all(abs(rs - 1.0) < 1e-10),
                info = sprintf("Action %d: row sums not 1", k))
    expect_true(all(Pk >= 0),
                info = sprintf("Action %d: negative probabilities", k))
  }
})

# ── 5. build_P_from_gamma – ordered_logit (no location) ───────────────────────

test_that("build_P_from_gamma ordered_logit without location has identical rows", {
  S <- 4L; K <- 2L
  tm <- new_transition_model("ordered_logit", include_location = FALSE)
  gamma <- c(-2, 0.5, 0.8,   # action 1: S-1=3 params
              -1, 0.3, 0.5)  # action 2
  P_g <- build_P_from_gamma(tm, gamma, S, K, al_test)
  # Without location, each row within the same action must be identical
  for (k in seq_len(K)) {
    Pk <- as.matrix(P_g[[k]])
    for (s in 2:S) {
      expect_equal(Pk[s, ], Pk[1L, ], tolerance = 1e-12)
    }
  }
})

# ── 6. build_P_from_gamma – mnl ───────────────────────────────────────────────

test_that("build_P_from_gamma mnl returns row-stochastic P", {
  S <- 4L; K <- 2L
  tm <- new_transition_model(
    "mnl",
    features_fn = function(s_from, s_to, a, S, K) {
      c(as.numeric(s_to == 1L),
        as.numeric(s_to == S))
    },
    n_features = 2L
  )
  tm <- precompute_mnl_features(tm, S, K)
  gamma <- c(0.5, -0.5)
  P_g <- build_P_from_gamma(tm, gamma, S, K, al_test)
  for (k in seq_len(K)) {
    Pk <- as.matrix(P_g[[k]])
    rs <- rowSums(Pk)
    expect_true(all(abs(rs - 1.0) < 1e-10))
    expect_true(all(Pk >= 0))
  }
})

# ── 7. build_P_from_gamma – custom ────────────────────────────────────────────

test_that("build_P_from_gamma custom delegates to user function", {
  S <- 3L; K <- 2L
  called_with <- NULL
  tm <- new_transition_model(
    "custom",
    transition_fn = function(gamma, S, K) {
      called_with <<- gamma
      # Uniform transition: each row is 1/S
      Pmat <- matrix(1/S, S, S)
      P_list <- lapply(seq_len(K), function(k) Matrix::Matrix(Pmat, sparse=TRUE))
      names(P_list) <- as.character(seq_len(K))
      structure(P_list,
                class = c("ddcm_transitions","list"),
                n_states = S, n_actions = K, action_levels = as.character(seq_len(K)))
    }
  )
  g <- c(0.5, 0.3)
  P_g <- build_P_from_gamma(tm, g, S, K)
  expect_equal(called_with, g)
  expect_s3_class(P_g, "ddcm_transitions")
  # All rows should be uniform
  expect_equal(as.matrix(P_g[[1L]])[1L, ], rep(1/S, S), tolerance = 1e-12)
})

# ── 8. precompute_mnl_features ────────────────────────────────────────────────

test_that("precompute_mnl_features materialises feature tensor correctly", {
  S <- 3L; K <- 2L
  p <- 2L
  tm <- new_transition_model(
    "mnl",
    features_fn = function(s_from, s_to, a, S, K) c(s_to, a),
    n_features = p
  )
  tm2 <- precompute_mnl_features(tm, S, K)
  expect_equal(dim(tm2$feature_tensor), c(K, S, S, p))
  # spot check: action=1, s_from=2, s_to=3 → features = c(3, 1)
  expect_equal(tm2$feature_tensor[1, 2, 3, ], c(3, 1))
})

test_that("precompute_mnl_features stores sparse candidate-set rows", {
  S <- 4L; K <- 2L
  tm <- new_transition_model(
    "mnl",
    features_fn = function(s_from, s_to, a, S, K) c(s_to - s_from, a),
    candidate_fn = function(s_from, a, S, K) unique(pmax(1L, pmin(S, c(s_from, s_from + 1L)))),
    n_features = 2L
  )
  tm2 <- precompute_mnl_features(tm, S, K)
  expect_length(tm2$candidate_sets, K)
  expect_equal(tm2$candidate_sets[[1L]][[2L]], c(2L, 3L))
  expect_equal(tm2$feature_rows[[2L]][[3L]], matrix(c(0, 2, 1, 2), nrow = 2L, byrow = TRUE))
})

test_that("build_P_from_gamma mnl respects candidate-set support", {
  S <- 5L; K <- 2L
  tm <- new_transition_model(
    "mnl",
    features_fn = function(s_from, s_to, a, S, K) c(as.numeric(s_to == s_from), s_to - s_from),
    candidate_fn = function(s_from, a, S, K) unique(pmax(1L, pmin(S, c(s_from, s_from + 1L)))),
    n_features = 2L
  )
  tm <- precompute_mnl_features(tm, S, K)
  P_g <- build_P_from_gamma(tm, c(0.2, -0.1), S, K, al_test)

  for (k in seq_len(K)) {
    Pk <- as.matrix(P_g[[k]])
    expect_true(all(abs(rowSums(Pk) - 1) < 1e-10))
    for (s in seq_len(S)) {
      allowed <- unique(pmax(1L, pmin(S, c(s, s + 1L))))
      blocked <- setdiff(seq_len(S), allowed)
      expect_equal(Pk[s, blocked], rep(0, length(blocked)))
    }
  }
})

# ── 9. .extract_trans_pairs ───────────────────────────────────────────────────

test_that(".extract_trans_pairs extracts correct consecutive pairs", {
  dt <- data.table(
    id     = c(1,1,1,2,2,2),
    t      = c(1,2,3,1,2,3),
    state  = c(1,2,3,2,3,1),
    action = c(1,2,1,1,2,1)
  )
  pairs <- ddcm:::.extract_trans_pairs(dt, "state", "action",
                                        action_levels = c(1L, 2L),
                                        id_var = "id",
                                        time_var = "t")
  # 2 pairs per agent × 2 agents = 4 pairs
  expect_length(pairs$from,      4L)
  expect_length(pairs$action_id, 4L)
  expect_length(pairs$to,        4L)
  # agent 1: (1→2,a=1), (2→3,a=2)
  expect_equal(pairs$from[1:2],      c(1L, 2L))
  expect_equal(pairs$action_id[1:2], c(1L, 2L))
  expect_equal(pairs$to[1:2],        c(2L, 3L))
})

test_that(".extract_trans_pairs handles NULL time_var (assumes consecutive)", {
  dt <- data.table(state = c(1,2,3), action = c(1,2,1))
  pairs <- ddcm:::.extract_trans_pairs(dt, "state", "action",
                                        action_levels = c(1L, 2L),
                                        id_var = NULL, time_var = NULL)
  expect_length(pairs$from, 2L)
})

# ── 10. .trans_loglik_vec ─────────────────────────────────────────────────────

test_that(".trans_loglik_vec returns correct log-likelihood", {
  S <- 3L; K <- 2L
  # Identity transition: action 1 stays, action 2 moves to next state
  P1 <- diag(S)
  P2 <- matrix(0, S, S)
  for (s in seq_len(S)) P2[s, min(s+1, S)] <- 1.0
  P_dense <- list(P1, P2)

  # Observed: (s=1,a=1,s'=1) → log P1[1,1] = log(1) = 0
  #           (s=2,a=2,s'=3) → log P2[2,3] = log(1) = 0
  from <- c(1L, 2L)
  act  <- c(1L, 2L)
  to   <- c(1L, 3L)
  ll   <- ddcm:::.trans_loglik_vec(P_dense, from, act, to)
  expect_equal(ll, 0.0)

  # One impossible transition (prob=0): should return log(.Machine$double.eps)
  from2 <- c(1L); act2 <- c(1L); to2 <- c(2L)  # P1[1,2] = 0
  ll2 <- ddcm:::.trans_loglik_vec(P_dense, from2, act2, to2)
  expect_true(is.finite(ll2) && ll2 < 0)
})

# ── 11. print.ddcm_transition_model ──────────────────────────────────────────

test_that("print.ddcm_transition_model prints without error", {
  tm_ol  <- new_transition_model("ordered_logit")
  tm_mnl <- new_transition_model("mnl",
                                  features_fn = function(s_from, s_to, a, S, K) s_to,
                                  n_features = 1L)
  tm_c   <- new_transition_model("custom",
                                  transition_fn = function(gamma, S, K) list(),
                                  gamma_names = c("p"))
  expect_output(print(tm_ol),  "ordered_logit")
  expect_output(print(tm_mnl), "mnl")
  expect_output(print(tm_c),   "custom")
})

# ── 12. check_transition_model rejects bad inputs ─────────────────────────────

test_that("check_transition_model rejects non-tm object", {
  expect_error(check_transition_model(list(type = "ordered_logit")),
               regexp = "ddcm_transition_model")
})

# ── 13. End-to-end ddcm() with ordered_logit transition model ─────────────────

test_that("ddcm() with ordered_logit transition_model runs to convergence", {
  skip_if_not_installed("Matrix")
  dt <- .make_bus_dt(S = 4L, seed = 7L)

  util_fn <- function(theta, S, K) {
    cbind(theta[1] * seq_len(S),
          rep(theta[2], S))
  }

  tm <- new_transition_model("ordered_logit", include_location = FALSE)
  # K*(S-1) = 2*(4-1) = 6 parameters
  g_init <- rep(0, gamma_dim(tm, 4L, 2L))

  fit <- ddcm(
    formula    = action ~ state | t,
    data       = dt,
    util_fn    = util_fn,
    theta_init = c(cost = -0.3, RC = -2.0),
    beta       = 0.9,
    id_var     = "id",
    transition_model = tm,
    gamma_init = g_init,
    control    = list(eval.max = 200L, iter.max = 100L)
  )
  expect_s3_class(fit, "ddcm")
  expect_false(is.null(fit$gamma))
  expect_length(fit$gamma, 6L)
  expect_true(is.finite(fit$loglik))
})

# ── 14. End-to-end ddcm() with custom transition model ────────────────────────

test_that("ddcm() with custom transition model runs to convergence", {
  skip_if_not_installed("Matrix")
  S <- 5L
  dt <- .make_bus_dt(S = S, seed = 11L)

  util_fn <- function(theta, S, K) {
    cbind(theta[1] * seq_len(S), rep(theta[2], S))
  }

  tm <- new_transition_model(
    "custom",
    transition_fn = function(gamma, S, K) {
      # Maintain: ordered logit (no state dependence); replace → state 1
      n_cuts <- S - 1L
      cuts_m <- cumsum(c(gamma[1L], exp(gamma[2L:n_cuts])))
      row_m  <- diff(c(0, plogis(cuts_m), 1))
      P_m <- Matrix::Matrix(
        matrix(rep(row_m, S), nrow = S, ncol = S, byrow = TRUE), sparse = TRUE
      )
      P_r <- Matrix::sparseMatrix(
        i = seq_len(S), j = rep(1L, S), x = rep(1.0, S), dims = c(S, S)
      )
      P_list <- list("1" = P_m, "2" = P_r)
      structure(P_list,
                class         = c("ddcm_transitions","list"),
                n_states      = S, n_actions = 2L, action_levels = c(1L, 2L))
    },
    gamma_names = paste0("cut_m_", seq_len(S - 1L))
  )

  fit <- ddcm(
    formula    = action ~ state | t,
    data       = dt,
    util_fn    = util_fn,
    theta_init = c(cost = -0.3, RC = -2.0),
    beta       = 0.9,
    id_var     = "id",
    transition_model = tm,
    gamma_init = rep(0, S - 1L),
    control    = list(eval.max = 200L, iter.max = 100L)
  )
  expect_s3_class(fit, "ddcm")
  expect_false(is.null(fit$gamma))
  expect_length(fit$gamma, S - 1L)
})

# ── 15. coef(fit_joint) ───────────────────────────────────────────────────────

test_that("coef.ddcm with joint model returns full, theta, and gamma", {
  skip_if_not_installed("Matrix")
  dt <- .make_bus_dt(S = 4L, seed = 99L)
  util_fn <- function(theta, S, K)
    cbind(theta[1]*seq_len(S), rep(theta[2], S))
  tm <- new_transition_model("ordered_logit", include_location = FALSE)
  g_init <- rep(0, gamma_dim(tm, 4L, 2L))

  fit <- ddcm(formula = action ~ state | t, data = dt, util_fn = util_fn,
              theta_init = c(cost=-0.3, RC=-2.0), beta = 0.9, id_var = "id",
              transition_model = tm, gamma_init = g_init,
              control = list(eval.max = 100L, iter.max = 60L))

  all_coef   <- coef(fit, which = "all")
  theta_coef <- coef(fit, which = "theta")
  gamma_coef <- coef(fit, which = "gamma")

  expect_length(all_coef, length(fit$theta) + length(fit$gamma))
  expect_equal(theta_coef, fit$theta)
  expect_equal(gamma_coef, fit$gamma)
  expect_equal(all_coef, c(fit$theta, fit$gamma))
})

# ── 16. coef() backward-compatible for non-joint models ──────────────────────

test_that("coef.ddcm with which='all' returns only theta for standard fits", {
  dt <- .make_bus_dt(S = 4L, seed = 66L)
  util_fn <- function(theta, S, K)
    cbind(theta[1]*seq_len(S), rep(theta[2], S))
  fit <- ddcm(formula = action ~ state | t, data = dt, util_fn = util_fn,
              theta_init = c(cost=-0.3, RC=-2.0), beta = 0.9, id_var = "id",
              control = list(eval.max = 50L, iter.max = 30L))
  expect_equal(coef(fit, which = "all"), fit$theta)
  expect_equal(coef(fit, which = "gamma"), setNames(numeric(0), character(0)))
})

# ── 17. logLik df includes gamma ──────────────────────────────────────────────

test_that("logLik df is length(theta) + length(gamma) for joint fit", {
  skip_if_not_installed("Matrix")
  dt <- .make_bus_dt(S = 4L, seed = 21L)
  util_fn <- function(theta, S, K)
    cbind(theta[1]*seq_len(S), rep(theta[2], S))
  tm <- new_transition_model("ordered_logit", include_location = FALSE)
  g_init <- rep(0, gamma_dim(tm, 4L, 2L))
  fit <- ddcm(formula = action ~ state | t, data = dt, util_fn = util_fn,
              theta_init = c(cost=-0.3, RC=-2.0), beta = 0.9, id_var = "id",
              transition_model = tm, gamma_init = g_init,
              control = list(eval.max = 60L, iter.max = 40L))
  ll <- logLik(fit)
  expect_equal(attr(ll, "df"), length(fit$theta) + length(fit$gamma))
})

# ── 18. vcov() dimensions for joint fit ───────────────────────────────────────

test_that("vcov.ddcm returns (p+q)x(p+q) matrix for joint fit", {
  skip_if_not_installed("Matrix")
  dt <- .make_bus_dt(S = 4L, seed = 55L)
  util_fn <- function(theta, S, K)
    cbind(theta[1]*seq_len(S), rep(theta[2], S))
  tm <- new_transition_model("ordered_logit", include_location = FALSE)
  g_init <- rep(0, gamma_dim(tm, 4L, 2L))
  fit <- ddcm(formula = action ~ state | t, data = dt, util_fn = util_fn,
              theta_init = c(cost=-0.3, RC=-2.0), beta = 0.9, id_var = "id",
              transition_model = tm, gamma_init = g_init,
              control = list(eval.max = 100L, iter.max = 60L))
  vc <- vcov(fit)
  p  <- length(fit$theta)
  q  <- length(fit$gamma)
  expect_equal(dim(vc), c(p + q, p + q))
  rn <- rownames(vc)
  expect_true(all(c(names(fit$theta), names(fit$gamma)) %in% rn))
})

# ── 19. print() shows gamma block ────────────────────────────────────────────

test_that("print.ddcm shows 'Transition parameters' block for joint fit", {
  skip_if_not_installed("Matrix")
  dt <- .make_bus_dt(S = 4L, seed = 33L)
  util_fn <- function(theta, S, K)
    cbind(theta[1]*seq_len(S), rep(theta[2], S))
  tm <- new_transition_model("ordered_logit", include_location = FALSE)
  g_init <- rep(0, gamma_dim(tm, 4L, 2L))
  fit <- ddcm(formula = action ~ state | t, data = dt, util_fn = util_fn,
              theta_init = c(cost=-0.3, RC=-2.0), beta = 0.9, id_var = "id",
              transition_model = tm, gamma_init = g_init,
              control = list(eval.max = 60L, iter.max = 40L))
  output <- capture.output(print(fit))
  expect_true(any(grepl("Transition parameters", output)))
})

# ── 20. summary() includes gamma in coef table ───────────────────────────────

test_that("summary.ddcm includes gamma names in coef_tbl", {
  skip_if_not_installed("Matrix")
  dt <- .make_bus_dt(S = 4L, seed = 44L)
  util_fn <- function(theta, S, K)
    cbind(theta[1]*seq_len(S), rep(theta[2], S))
  tm <- new_transition_model("ordered_logit", include_location = FALSE)
  g_init <- rep(0, gamma_dim(tm, 4L, 2L))
  fit <- ddcm(formula = action ~ state | t, data = dt, util_fn = util_fn,
              theta_init = c(cost=-0.3, RC=-2.0), beta = 0.9, id_var = "id",
              transition_model = tm, gamma_init = g_init,
              control = list(eval.max = 60L, iter.max = 40L))
  s <- summary(fit, vcov. = FALSE)
  expect_equal(nrow(s$coef_tbl), length(fit$theta) + length(fit$gamma))
  expect_true(s$joint_model)
  expect_equal(s$n_gamma, length(fit$gamma))
  expect_output(print(s), "Trans mdl")
})

# ── 21. Validation: gamma_init required ───────────────────────────────────────

test_that("ddcm() errors when transition_model set but gamma_init missing", {
  dt <- .make_bus_dt(S = 4L, seed = 1L)
  util_fn <- function(theta, S, K) cbind(theta[1]*seq_len(S), rep(theta[2], S))
  tm <- new_transition_model("ordered_logit")
  expect_error(
    ddcm(formula = action ~ state | t, data = dt, util_fn = util_fn,
         theta_init = c(-0.3, -2), beta = 0.9, id_var = "id",
         transition_model = tm),
    regexp = "gamma_init"
  )
})

# ── 22. Validation: joint only for infinite horizon ───────────────────────────

test_that("ddcm() errors for finite horizon + transition_model", {
  dt <- .make_bus_dt(S = 4L, seed = 2L)
  util_fn <- function(theta, S, K) cbind(theta[1]*seq_len(S), rep(theta[2], S))
  tm <- new_transition_model("ordered_logit")
  expect_error(
    ddcm(formula = action ~ state | t, data = dt, util_fn = util_fn,
         theta_init = c(-0.3, -2), beta = 0.9, id_var = "id",
         horizon = 5L, transition_model = tm, gamma_init = rep(0, 6L)),
    regexp = "infinite"
  )
})

# ── 23. Validation: non-nfxp algorithm rejected ──────────────────────────────

test_that("ddcm() errors for ccp algorithm + transition_model", {
  dt <- .make_bus_dt(S = 4L, seed = 3L)
  util_fn <- function(theta, S, K) cbind(theta[1]*seq_len(S), rep(theta[2], S))
  tm <- new_transition_model("ordered_logit")
  expect_error(
    ddcm(formula = action ~ state | t, data = dt, util_fn = util_fn,
         theta_init = c(-0.3, -2), beta = 0.9, id_var = "id",
         algorithm = "ccp", transition_model = tm, gamma_init = rep(0, 6L)),
    regexp = "nfxp"
  )
})

# ── 24. nfxp_solve_joint() gamma_init length mismatch ────────────────────────

test_that("nfxp_solve_joint errors on gamma dimension mismatch", {
  skip_if_not_installed("Matrix")
  dt <- .make_bus_dt(S = 4L, seed = 5L)
  dt[, state := as.integer(factor(state))]
  P <- estimate_transitions(dt, state_var = "state", action_var = "action",
                            id_var = "id", time_var = "t", n_states = 4L)
  util_fn <- function(theta, S, K) cbind(theta[1]*seq_len(S), rep(theta[2], S))
  tm <- new_transition_model("ordered_logit", include_location = FALSE)
  # ordered_logit without location for S=4, K=2 needs 6 params — pass 3
  expect_error(
    nfxp_solve_joint(dt = dt, P = P, util_fn = util_fn,
                     theta_init = c(-0.3, -2), gamma_init = rep(0, 3L),
                     beta = 0.9, transition_model = tm,
                     state_var = "state", action_var = "action",
                     id_var = "id", time_var = "t"),
    regexp = "gamma_init"
  )
})

# ── Labor — wage AR(1) joint transition ──────────────────────────────────────────
#
# Job search model with jointly estimated wage-bin transition.
# Workers in wage bin s see s' drawn from an ordered logit centred on s
# (mean reversion in log-wages).  We estimate (theta_search, gamma_transition)
# jointly with ddcm() + transition_model = ordered_logit.

test_that("[Labor] joint estimation runs on wage-search panel with ordered_logit transition", {
  S <- 6L; beta <- 0.95

  # Simulate wage-search panel with AR(1)-style transition
  set.seed(12L)
  n_workers <- 60L; n_periods <- 20L
  N  <- n_workers * n_periods
  id <- rep(seq_len(n_workers), each = n_periods)
  t  <- rep(seq_len(n_periods), times = n_workers)
  s  <- integer(N); a <- integer(N)
  s[seq(1L, N, by = n_periods)] <- sample.int(S, n_workers, replace = TRUE)
  for (i in seq_len(n_workers)) {
    idx0 <- (i - 1L) * n_periods + 1L
    for (j in seq_len(n_periods)) {
      row <- idx0 + j - 1L
      # accept offer if wage bin >= 4, else reject
      ai <- if (s[row] >= 4L) 2L else 1L
      a[row] <- ai
      if (j < n_periods) {
        if (ai == 2L) {
          s[row + 1L] <- s[row]   # stay at accepted wage
        } else {
          s[row + 1L] <- max(1L, min(S, s[row] + sample(c(-1L, 0L, 1L), 1L,
                                                          prob = c(0.2, 0.6, 0.2))))
        }
      }
    }
  }
  dt_labor <- data.table(id = id, t = t, state = s, action = a)

  util_fn_search <- function(theta, S, K) {
    cbind(rep(theta["b"], S), log(seq_len(S)))  # reject=benefit, accept=log-wage
  }
  tm <- new_transition_model("ordered_logit")
  n_gamma <- gamma_dim(tm, S = S, K = 2L)

  fit <- ddcm(
    data             = dt_labor,
    formula          = action ~ state | t,
    util_fn          = util_fn_search,
    theta_init       = c(b = 0.3),
    beta             = beta,
    id_var           = "id",
    transition_model = tm,
    gamma_init       = rep(0, n_gamma),
    control          = list(eval.max = 60L, iter.max = 50L)
  )
  expect_s3_class(fit, "ddcm")
  theta_out <- coef(fit, which = "theta")
  gamma_out <- coef(fit, which = "gamma")
  expect_named(theta_out, "b")
  expect_length(gamma_out, n_gamma)
  expect_true(is.finite(logLik(fit)))
})
