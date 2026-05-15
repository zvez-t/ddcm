# HMM internal helpers for DDC models with partially observed states.


# ── Validator ──────────────────────────────────────────────────────────────────

#' Validate a \code{ddcm_hmm_obs} observation model
#'
#' @param obs_model Object to validate; must be a `"ddcm_hmm_obs"` list.
#' @param S         Optional integer.  Structural state-space size.  If
#'   supplied, matrix dimensions are checked against `S`.
#'
#' @return Invisibly returns `obs_model`.
#' @noRd
check_hmm_obs <- function(obs_model, S = NULL) {
  if (is.null(obs_model)) return(invisible(NULL))

  if (!inherits(obs_model, "ddcm_hmm_obs")) {
    stop_ddcm(
      "`obs_model` must be a `\"ddcm_hmm_obs\"` object from new_hmm_obs()."
    )
  }

  if (!is.null(S) && obs_model$type == "matrix") {
    if (nrow(obs_model$emission) != S) {
      stop_ddcm(
        "`obs_model$emission` must have ", S, " rows (= number of structural states).",
        " Got: ", nrow(obs_model$emission), " rows."
      )
    }
  }

  invisible(obs_model)
}


# ── Internal helpers ───────────────────────────────────────────────────────────

# Build the S x S_obs emission matrix as a plain R matrix.
# S_obs defaults to S when not inferrable from obs_model.
.build_emit_mat <- function(obs_model, S) {
  if (obs_model$type == "identity") {
    return(diag(1.0, S, S))
  }

  if (obs_model$type == "matrix") {
    E <- obs_model$emission
    if (nrow(E) != S) {
      stop_ddcm(
        "Emission matrix has ", nrow(E), " rows but the structural state space ",
        "has S = ", S, " states."
      )
    }
    return(E)
  }

  # custom: evaluate function over all (s, y) pairs
  S_obs <- obs_model$n_obs_states %||% S
  fn    <- obs_model$emission_fn
  E     <- matrix(NA_real_, nrow = S, ncol = S_obs)
  for (s in seq_len(S)) {
    for (y in seq_len(S_obs)) {
      E[s, y] <- fn(s, y)
    }
  }
  # Row-normalise
  rs <- rowSums(E)
  if (any(abs(rs - 1.0) > 1e-6)) {
    E <- E / rs
  }
  E
}


# Build initial state distribution.
# hmm_init_dist: "uniform", "ergodic" (with ccp), or a numeric vector of length S.
.build_hmm_init <- function(hmm_init_dist, S, ccp = NULL, P = NULL) {
  if (is.numeric(hmm_init_dist)) {
    if (length(hmm_init_dist) != S) {
      stop_ddcm("`hmm_init_dist` numeric vector must have length S = ", S, ".")
    }
    if (any(hmm_init_dist < 0) || sum(hmm_init_dist) <= 0) {
      stop_ddcm("`hmm_init_dist` must be a non-negative probability vector.")
    }
    return(as.numeric(hmm_init_dist) / sum(hmm_init_dist))
  }

  if (identical(hmm_init_dist, "uniform")) {
    return(rep(1.0 / S, S))
  }

  if (identical(hmm_init_dist, "ergodic")) {
    if (is.null(ccp) || is.null(P)) {
      stop_ddcm(
        '`hmm_init_dist = "ergodic"` requires `ccp` and `P` to be provided.'
      )
    }
    return(.compute_stationary(ccp, P))
  }

  stop_ddcm(
    '`hmm_init_dist` must be "uniform", "ergodic", or a numeric probability vector.'
  )
}


# Split a panel data.table into per-agent obs/act sequences.
# Returns list(obs_list, act_list, agent_ids)
# obs_list[[i]] and act_list[[i]] are 0-indexed integer vectors.
.prepare_hmm_panel <- function(dt, id_var, time_var, state_var, action_var, P) {
  action_levels <- attr(P, "action_levels")

  obs_idx <- as.integer(dt[[state_var]]) - 1L   # 0-indexed
  act_idx <- match(as.character(dt[[action_var]]),
                   as.character(action_levels)) - 1L  # 0-indexed

  if (anyNA(act_idx)) {
    stop_ddcm(
      "Some actions in the data are not present in the transition matrix `P`. ",
      "Ensure `P` was estimated on the same data."
    )
  }

  if (is.null(id_var) || !id_var %in% names(dt)) {
    # Single sequence
    if (!is.null(time_var) && time_var %in% names(dt)) {
      ord     <- order(dt[[time_var]])
      obs_idx <- obs_idx[ord]
      act_idx <- act_idx[ord]
    }
    return(list(
      obs_list  = list(obs_idx),
      act_list  = list(act_idx),
      agent_ids = NA_character_
    ))
  }

  agents <- unique(dt[[id_var]])
  n_ag   <- length(agents)
  obs_list <- vector("list", n_ag)
  act_list <- vector("list", n_ag)

  for (i in seq_along(agents)) {
    idx_i <- which(dt[[id_var]] == agents[i])
    if (!is.null(time_var) && time_var %in% names(dt)) {
      ord   <- order(dt[[time_var]][idx_i])
      idx_i <- idx_i[ord]
    }
    obs_list[[i]] <- obs_idx[idx_i]
    act_list[[i]] <- act_idx[idx_i]
  }

  list(
    obs_list  = obs_list,
    act_list  = act_list,
    agent_ids = as.character(agents)
  )
}


# Pure-R forward algorithm for one sequence (fallback when C++ unavailable).
.hmm_forward_r <- function(obs_seq, act_seq, ccp, P_list, emit, init) {
  S <- nrow(ccp)
  T <- length(obs_seq)

  # Pre-convert sparse matrices to dense
  P_dense <- lapply(P_list, function(m) {
    d <- as.matrix(m)
    if (any(rowSums(d) == 0)) d[rowSums(d) == 0, ] <- 1.0 / S
    d
  })

  alpha_mat <- matrix(0.0, nrow = S, ncol = T)
  loglik    <- 0.0

  y0 <- obs_seq[1L] + 1L; a0 <- act_seq[1L] + 1L
  alpha <- init * emit[, y0] * ccp[, a0]
  c <- sum(alpha)
  if (c < 1e-300) c <- 1e-300
  loglik <- loglik + log(c)
  alpha  <- alpha / c
  alpha_mat[, 1L] <- alpha

  for (t in 2L:T) {
    a_prev <- act_seq[t - 1L] + 1L
    yt     <- obs_seq[t] + 1L
    at     <- act_seq[t] + 1L

    pred  <- as.numeric(t(P_dense[[a_prev]]) %*% alpha)
    alpha <- pred * emit[, yt] * ccp[, at]
    c     <- sum(alpha)
    if (c < 1e-300) c <- 1e-300
    loglik <- loglik + log(c)
    alpha  <- alpha / c
    alpha_mat[, t] <- alpha
  }

  list(alpha = alpha_mat, loglik = loglik)
}


# Pure-R backward algorithm for one sequence.
.hmm_backward_r <- function(obs_seq, act_seq, ccp, P_list, emit) {
  S <- nrow(ccp)
  T <- length(obs_seq)

  P_dense <- lapply(P_list, function(m) {
    d <- as.matrix(m)
    if (any(rowSums(d) == 0)) d[rowSums(d) == 0, ] <- 1.0 / S
    d
  })

  beta_mat <- matrix(0.0, nrow = S, ncol = T)
  beta     <- rep(1.0, S)
  beta_mat[, T] <- beta

  for (t in (T - 1L):1L) {
    at   <- act_seq[t] + 1L
    yt1  <- obs_seq[t + 1L] + 1L
    at1  <- act_seq[t + 1L] + 1L

    kern   <- emit[, yt1] * ccp[, at1] * beta
    beta   <- as.numeric(P_dense[[at]] %*% kern)
    d      <- sum(beta)
    if (d < 1e-300) d <- 1e-300
    beta   <- beta / d
    beta_mat[, t] <- beta
  }

  beta_mat
}


# Pure-R panel log-likelihood fallback.
.hmm_panel_loglik_r <- function(obs_list, act_list, ccp, P_list, emit, init) {
  total_ll <- 0.0
  for (i in seq_along(obs_list)) {
    res <- .hmm_forward_r(obs_list[[i]], act_list[[i]], ccp, P_list, emit, init)
    total_ll <- total_ll + res$loglik
  }
  total_ll
}


.hmm_prebuilt_transitions <- function(P, engine = "auto") {
  eng <- .resolve_engine(engine)
  if (eng != "cpp" || !.ddcm_rcpp_loaded()) return(NULL)
  pack_hmm_transitions_cpp(P)
}


# ── Panel log-likelihood (internal, called from nfxp_solve_hmm) ──────────────

#' HMM panel log-likelihood
#'
#' Computes the total log-likelihood for all agents in a panel by running the
#' forward algorithm for each agent sequence.  This is the objective function
#' minimised during NFXP optimisation with HMM.
#'
#' @param panel_data List with `obs_list` and `act_list` fields (0-indexed),
#'   as returned by [`.prepare_hmm_panel()`].
#' @param ccp        S × K CCP matrix.
#' @param P          `ddcm_transitions` object.
#' @param emit       S × S_obs emission matrix.
#' @param init       S-vector initial state distribution.
#' @param engine     `"cpp"` or `"r"`.
#' @param prebuilt   Optional HMM transition cache from
#'   `pack_hmm_transitions_cpp()`.
#'
#' @return Scalar log-likelihood.
#' @noRd
hmm_loglik <- function(panel_data, ccp, P, emit, init, engine = "auto",
                       prebuilt = NULL) {
  eng <- .resolve_engine(engine)

  if (eng == "cpp" && .ddcm_rcpp_loaded()) {
    if (is.null(prebuilt)) prebuilt <- .hmm_prebuilt_transitions(P, eng)
    hmm_panel_loglik_cpp(
      obs_list = panel_data$obs_list,
      act_list = panel_data$act_list,
      ccp      = ccp,
      P_list   = P,
      emit     = emit,
      init     = init,
      prebuilt = prebuilt
    )
  } else {
    .hmm_panel_loglik_r(
      obs_list = panel_data$obs_list,
      act_list = panel_data$act_list,
      ccp      = ccp,
      P_list   = P,
      emit     = emit,
      init     = init
    )
  }
}


# ── Internal NFXP solver with HMM likelihood ─────────────────────────────────

#' Nested Fixed Point solver with HMM likelihood (internal)
#'
#' Same interface as [nfxp_solve()] but the outer log-likelihood is computed
#' via the HMM forward algorithm instead of the standard CCP log-likelihood.
#' Called by [ddcm_solve_infinite()] when `obs_model` is non-null.
#'
#' @param dt          Data table with state and action columns.
#' @param P           `ddcm_transitions` object.
#' @param util_fn     Utility function.
#' @param theta_init  Starting parameter values.
#' @param beta        Discount factor.
#' @param state_var   Name of the observed-state column (1-indexed state ids).
#' @param action_var  Name of the action column.
#' @param obs_model   A `"ddcm_hmm_obs"` object.
#' @param id_var      Agent id column name (or `NULL` for single sequence).
#' @param time_var    Time column name (or `NULL`).
#' @param hmm_init_dist Initial state distribution specification.
#' @param lower,upper Parameter bounds.
#' @param control     `nlminb` control list.
#' @param opts A [bellman_opts()] object bundling all Bellman tuning parameters
#'   (tolerance, iterations, algorithm, engine, error distribution).
#'
#' @return S3 object of class `"ddcm_nfxp"` (same as [nfxp_solve()]).
#' @noRd
nfxp_solve_hmm <- function(dt,
                           P,
                           util_fn,
                           theta_init,
                           beta,
                           state_var     = "state_id",
                           action_var,
                           obs_model,
                           id_var        = NULL,
                           time_var      = NULL,
                           hmm_init_dist = "uniform",
                           lower         = -Inf,
                           upper         =  Inf,
                           control       = list(),
                           opts          = bellman_opts()) {
  check_hmm_obs(obs_model)

  S <- attr(P, "n_states")
  K <- attr(P, "n_actions")

  # Pre-process: split panel into per-agent (obs, act) sequences (0-indexed)
  panel_data <- .prepare_hmm_panel(dt, id_var, time_var, state_var, action_var, P)

  # Build emission matrix once (static; does not depend on theta)
  emit <- .build_emit_mat(obs_model, S)

  # Pre-build Bellman transition cache
  P_prebuilt <- .ddcm_prebuilt_transitions(P)
  P_hmm_prebuilt <- .hmm_prebuilt_transitions(P, engine = .resolve_engine(opts$engine))

  # V_prev: warm-start the Bellman solve from the previous iterate's value
  # function so inner-loop iterations decrease along the optimizer path.
  V_prev <- rep(0.0, S)

  nll_hmm <- function(theta) {
    util <- tryCatch(
      .base_util_from_fn(util_fn, theta, S, K),
      error = function(e) {
        stop_ddcm("util_fn() threw an error: ", conditionMessage(e))
      }
    )

    bel <- .bellman_operator_prebuilt(
      prebuilt      = P_prebuilt,
      util          = util,
      P             = P,
      beta          = beta,
      V             = V_prev,
      opts          = opts,
      error_sep     = TRUE,
      n_sim_draws   = 500L,
      shock_process = NULL,
      util_fn       = util_fn,
      theta         = theta
    )
    V_prev <<- bel$V   # update warm-start for next optimizer call

    ccp  <- bel$ccp
    # Initial distribution (recomputed at each theta if "ergodic")
    init <- .build_hmm_init(hmm_init_dist, S, ccp = ccp, P = P)

    ll <- hmm_loglik(
      panel_data,
      ccp,
      P,
      emit,
      init,
      engine = .resolve_engine(opts$engine),
      prebuilt = P_hmm_prebuilt
    )
    -ll  # return negative log-likelihood for minimisation
  }

  # Scale for nlminb
  sc           <- .extract_nlminb_scale(theta_init, control)
  nlminb_scale <- sc$scale
  control      <- sc$control

  opt <- stats::nlminb(
    start     = theta_init,
    objective = nll_hmm,
    scale     = nlminb_scale,
    lower     = lower,
    upper     = upper,
    control   = control
  )

  theta_hat <- opt$par
  if (!is.null(names(theta_init))) names(theta_hat) <- names(theta_init)

  # Re-solve Bellman at the optimum
  util_hat <- .base_util_from_fn(util_fn, theta_hat, S, K)
  bel_hat  <- .bellman_operator_prebuilt(
    prebuilt      = P_prebuilt,
    util          = util_hat,
    P             = P,
    beta          = beta,
    V             = rep(0.0, S),
    opts          = opts,
    error_sep     = TRUE,
    n_sim_draws   = 500L,
    shock_process = NULL,
    util_fn       = util_fn,
    theta         = theta_hat
  )

  ccp_hat  <- bel_hat$ccp
  init_hat <- .build_hmm_init(hmm_init_dist, S, ccp = ccp_hat, P = P)

  # Run forward filter for every agent and store filtered beliefs
  belief_list <- vector("list", length(panel_data$obs_list))
  for (i in seq_along(panel_data$obs_list)) {
    fwd <- hmm_filter(
      obs_seq   = panel_data$obs_list[[i]] + 1L,   # back to 1-indexed
      act_seq   = panel_data$act_list[[i]] + 1L,
      ccp       = ccp_hat,
      P         = P,
      obs_model = obs_model,
      init_dist = init_hat,
      engine    = .resolve_engine(opts$engine)
    )
    belief_list[[i]] <- fwd$alpha   # S x T_i matrix
  }

  .new_ddcm_nfxp(
    theta     = theta_hat,
    loglik    = -opt$objective,
    V         = bel_hat$V,
    ccp       = ccp_hat,
    bellman   = bel_hat,
    optimizer = opt,
    converged = (opt$convergence == 0L) && bel_hat$converged,
    obs_model    = obs_model,
    belief_states = belief_list,
    panel_data   = panel_data,
    hmm_init_dist = hmm_init_dist,
    emit          = emit
  )
}