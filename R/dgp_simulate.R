# DGP simulation: .compute_stationary(), .apply_obs_design(), simulate_dgp()

.compute_stationary <- function(ccp, P) {
  S <- nrow(ccp)
  K <- ncol(ccp)

  # Mixed transition matrix: M[s, s'] = sum_k ccp[s,k] * P[[k]][s,s']
  M <- matrix(0.0, S, S)
  for (k in seq_len(K)) {
    M <- M + as.matrix(P[[k]]) * ccp[, k]
  }
  # Fix any zero-sum rows (states never visited under the optimal policy)
  rs <- rowSums(M)
  if (any(rs == 0)) M[rs == 0, ] <- 1.0 / S

  # Left eigenvector corresponding to eigenvalue 1 of M
  # i.e. right eigenvector of t(M)
  ev  <- eigen(t(M), symmetric = FALSE)
  idx <- which.min(abs(ev$values - 1.0))
  mu  <- Re(ev$vectors[, idx])
  mu  <- abs(mu)
  if (sum(mu) == 0) mu <- rep(1.0 / S, S)
  mu / sum(mu)
}

# Build a minimal synthetic state_space for formula/list utility specs
# when no real state_space is available.
.apply_obs_design <- function(data, obs_design, S, K, action_levels) {
  n   <- nrow(data)
  obs <- data.table::copy(data)

  obs[, c("obs_state_id", "obs_action") := .(state_id, action)]

  # (1) State measurement error: shift state index by +/-1 with probability p
  me <- obs_design[["measurement_error"]]
  if (!is.null(me) && me > 0) {
    flip   <- stats::runif(n) < me
    dir    <- sample(c(-1L, 1L), n, replace = TRUE)
    s_new  <- obs$obs_state_id + as.integer(flip) * dir
    s_new  <- pmax(1L, pmin(S, s_new))
    obs[, "obs_state_id" := s_new]
  }

  # (2) Action misclassification: draw observed action from misclass matrix
  ac <- obs_design[["action_misclass"]]
  if (!is.null(ac)) {
    true_idx <- match(obs$obs_action, action_levels)
    obs_idx  <- vapply(true_idx, function(k) {
      if (is.na(k)) return(1L)
      sample.int(K, 1L, prob = ac[k, ])
    }, integer(1L))
    obs[, "obs_action" := action_levels[obs_idx]]
  }

  # (3) Missing-at-random: drop rows with probability missing_rate
  mr <- obs_design[["missing_rate"]]
  if (!is.null(mr) && mr > 0) {
    keep <- stats::runif(n) >= mr
    obs  <- obs[keep, ]
  }

  obs
}


# -- simulate_dgp --------------------------------------------------------------

#' Generate synthetic panel data from a structural DGP
#'
#' Forward-simulates `n_agents` independent agents over `burn_in + n_periods`
#' periods by drawing actions from the structural CCP and next states from the
#' structural transition matrices.  An optional observation-layer
#' (`obs_design`) can inject measurement error, action misclassification, or
#' missing data to produce datasets that violate the maintained assumptions of
#' the structural estimator.
#'
#' @param dgp A `"ddcm_dgp"` object.  If `dgp$solved == FALSE`,
#'   [solve_dgp()] is called automatically.
#' @param n_agents Positive integer.  Number of agents to simulate.
#'   Default `200L`.
#' @param n_periods Positive integer.  Number of periods to record per agent
#'   (after burn-in).  Default `60L`.
#' @param burn_in Non-negative integer.  Number of periods to discard before
#'   recording begins (initialises the chain near its stationary distribution).
#'   Default `50L`.
#' @param obs_design Optional named list of observation-layer perturbations.
#'   Overrides `dgp$obs_design` when non-`NULL`.  Supported fields:
#'   \describe{
#'     \item{`measurement_error`}{Numeric in [0, 1).  Each recorded state is
#'       shifted by +/-1 with this probability (bounded to \eqn{[1, S]}).}
#'     \item{`action_misclass`}{\eqn{K \times K} matrix.  Row \eqn{k} gives
#'       the conditional distribution of the observed action given the true
#'       action is \eqn{k}.}
#'     \item{`missing_rate`}{Numeric in [0, 1).  Each agent-period row is
#'       independently dropped with this probability.}
#'     \item{`unmodelled_hetero`}{Numeric \eqn{\geq 0}.  Standard deviation
#'       of iid Gaussian shocks added to each action's log-value before the
#'       action draw, generating agent-level preference heterogeneity not
#'       captured by the structural model.}
#'   }
#' @param seed Optional integer seed for reproducibility.
#' @param verbose Logical.  Print simulation progress.  Default `FALSE`.
#'
#' @return A `data.table` with class `c("ddcm_dgp_sim", "data.table",
#'   "data.frame")` and columns:
#'   \describe{
#'     \item{`agent_id`}{Integer agent identifier.}
#'     \item{`period`}{Integer period (1 to `n_periods`).}
#'     \item{`state_id`}{Integer true-state index (1 to S).}
#'     \item{`action`}{True action label.}
#'     \item{`obs_state_id`}{Observed state (may differ when
#'       `measurement_error > 0`; otherwise equals `state_id`).}
#'     \item{`obs_action`}{Observed action (may differ when
#'       `action_misclass` is supplied; otherwise equals `action`).}
#'   }
#'   Rows with `missing_rate > 0` are omitted entirely.  The returned object
#'   carries metadata as attributes: `n_agents`, `n_periods`, `theta`,
#'   `error_dist`, `obs_design`.
#'
#' @seealso [new_dgp()], [solve_dgp()], [monte_carlo_study()]
#'
#' @export
simulate_dgp <- function(dgp,
                         n_agents  = 200L,
                         n_periods = 60L,
                         burn_in   = 50L,
                         obs_design = NULL,
                         seed      = NULL,
                         verbose   = FALSE) {
  if (!inherits(dgp, "ddcm_dgp")) {
    stop_ddcm("`dgp` must be a `\"ddcm_dgp\"` object from new_dgp().")
  }

  # ── Dispatch: mixture DGP ─────────────────────────────────────────────────
  if (inherits(dgp, "ddcm_mixture_dgp")) {
    return(
      .simulate_mixture_dgp(
        dgp       = dgp,
        n_agents  = n_agents,
        n_periods = n_periods,
        burn_in   = burn_in,
        obs_design = obs_design,
        seed      = seed,
        verbose   = verbose
      )
    )
  }

  if (!dgp$solved) {
    if (verbose) message("[ddcm] simulate_dgp: calling solve_dgp() automatically.")
    dgp <- solve_dgp(dgp)
  }

  n_agents  <- check_positive_integer(n_agents,  "n_agents")
  n_periods <- check_positive_integer(n_periods, "n_periods")
  burn_in   <- as.integer(burn_in)
  if (burn_in < 0L) stop_ddcm("`burn_in` must be a non-negative integer.")

  # Resolve obs_design: argument overrides dgp$obs_design
  ods <- obs_design %||% dgp$obs_design

  S             <- dgp$n_states
  K             <- dgp$n_actions
  action_levels <- as.character(dgp$action_levels)
  ccp           <- dgp$ccp          # S x K
  theta         <- dgp$theta
  uh_sigma      <- if (!is.null(ods)) ods[["unmodelled_hetero"]] %||% 0 else 0

  if (!isTRUE(dgp$error_sep)) {
    shock_proc_use <- dgp$shock_process
    if (is.null(shock_proc_use)) {
      ed_type <- .error_dist_type(dgp$error_dist %||% "normal")
      shock_proc_use <- if (identical(ed_type, "nonsep") && is.list(dgp$error_dist)) {
        dgp$error_dist
      } else {
        list(type = "iid", dist = if (identical(ed_type, "ev1")) "ev1" else "normal")
      }
    }
    sim <- simulate_path_nonsep(
      P             = dgp$transitions,
      util_fn       = dgp$util_fn,
      theta         = dgp$theta,
      beta          = dgp$beta,
      V             = dgp$V,
      nsim          = n_agents,
      n_periods     = burn_in + n_periods,
      start_state   = NULL,
      shock_process = shock_proc_use,
      seed          = seed,
      action_levels = action_levels,
      return_shocks = FALSE
    )
    sim <- sim[period > burn_in]
    sim[, period := period - burn_in]
    data.table::setnames(sim, "sim_id", "agent_id")
    out <- data.table::as.data.table(sim)
    if (!is.null(ods)) {
      out <- .apply_obs_design(out, ods, S, K, action_levels)
    } else {
      out[, c("obs_state_id", "obs_action") := .(state_id, action)]
    }
    data.table::setattr(out, "n_agents",   n_agents)
    data.table::setattr(out, "n_periods",  n_periods)
    data.table::setattr(out, "theta",      theta)
    data.table::setattr(out, "error_dist", dgp$error_dist)
    data.table::setattr(out, "obs_design", ods)
    data.table::setattr(out, "class",
      c("ddcm_dgp_sim", "data.table", "data.frame")
    )
    return(out)
  }

  .ddcm_restore_seed <- .ddcm_seed_guard(seed)
  on.exit(.ddcm_restore_seed(), add = TRUE)

  # -- Pre-build dense transition matrices ------------------------------------
  P_dense <- lapply(dgp$transitions, function(mat) {
    m  <- as.matrix(mat)
    rs <- rowSums(m)
    m[rs == 0, ] <- 1.0 / S
    m / rowSums(m)
  })

  # -- Initial-state distribution ---------------------------------------------
  if (is.character(dgp$initial_dist)) {
    init_prob <- if (identical(dgp$initial_dist, "ergodic")) {
      dgp$stationary_dist
    } else {
      rep(1.0 / S, S)
    }
  } else {
    init_prob <- dgp$initial_dist
  }

  total_periods <- burn_in + n_periods
  n_rows        <- n_agents * n_periods
  agent_vec     <- integer(n_rows)
  period_vec    <- integer(n_rows)
  state_vec     <- integer(n_rows)
  action_vec    <- integer(n_rows)

  row_idx <- 1L

  for (i in seq_len(n_agents)) {
    # Draw starting state from initial distribution
    s <- sample.int(S, 1L, prob = init_prob)

    # Agent-level utility heterogeneity (added to log-values before softmax)
    agent_shift <- if (uh_sigma > 0) stats::rnorm(K, sd = uh_sigma) else rep(0.0, K)

    for (t_full in seq_len(total_periods)) {
      # CCP for this agent-state, possibly with heterogeneity noise
      ap <- ccp[s, ]
      if (uh_sigma > 0) {
        # Add Gaussian shifts to log-values before normalising
        log_ap         <- .safe_log(ap) + agent_shift
        log_ap         <- log_ap - max(log_ap)
        ap             <- exp(log_ap) / sum(exp(log_ap))
      }
      a  <- sample.int(K, 1L, prob = ap)

      # Record if past burn-in
      if (t_full > burn_in) {
        t_rec              <- t_full - burn_in
        agent_vec[row_idx] <- i
        period_vec[row_idx] <- t_rec
        state_vec[row_idx]  <- s
        action_vec[row_idx] <- a
        row_idx            <- row_idx + 1L
      }

      # Transition to next state
      s <- sample.int(S, 1L, prob = P_dense[[a]][s, ])
    }
  }

  out <- data.table::data.table(
    agent_id = agent_vec,
    period   = period_vec,
    state_id = state_vec,
    action   = action_levels[action_vec]
  )

  # -- Apply observation-layer perturbations ---------------------------------
  if (!is.null(ods)) {
    out <- .apply_obs_design(out, ods, S, K, action_levels)
  } else {
    out[, c("obs_state_id", "obs_action") := .(state_id, action)]
  }

  # -- Attach metadata --------------------------------------------------------
  data.table::setattr(out, "n_agents",   n_agents)
  data.table::setattr(out, "n_periods",  n_periods)
  data.table::setattr(out, "theta",      theta)
  data.table::setattr(out, "error_dist", dgp$error_dist)
  data.table::setattr(out, "obs_design", ods)
  data.table::setattr(out, "class",
    c("ddcm_dgp_sim", "data.table", "data.frame")
  )
  out
}

