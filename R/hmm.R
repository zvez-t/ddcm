# HMM filtering for DDC models with partially observed states -- Extension 5b.
#
# When the structural state s_t is not directly observed and the econometrician
# only sees a noisy emission y_t, the likelihood must be computed via the
# forward (filtering) algorithm rather than the standard CCP log-likelihood.
# The Bellman equation is still solved in the latent structural state space,
# giving conditional choice probabilities P(a | s; theta).  Those CCPs then
# enter the HMM forward algorithm as part of the joint emission-plus-choice
# probability at each period.
#
# Main exported functions:
#   new_hmm_obs()        -- specify an observation / emission distribution
#   hmm_filter()         -- exact forward algorithm (per-agent sequence)
#   hmm_smoother()       -- forward-backward smoother (per-agent sequence)
#   hmm_viterbi()        -- Viterbi MAP state-sequence decoder
#   hmm_loglik()         -- total panel log-likelihood (calls C++ fast path)
#   ddcm_hmm()           -- top-level wrapper that calls ddcm() with obs_model
#
# Internal helpers (not exported):
#   check_hmm_obs()        -- validate a ddcm_hmm_obs object
#   .build_emit_mat()      -- construct S x S_obs emission matrix
#   .build_hmm_init()      -- build the initial state distribution vector
#   .prepare_hmm_panel()   -- split a panel data.table into per-agent sequences
#   .hmm_panel_loglik_r()  -- pure-R fallback for hmm_panel_loglik_cpp()
#   .hmm_forward_r()       -- pure-R fallback for hmm_forward_cpp()
#   .hmm_backward_r()      -- pure-R fallback for hmm_backward_cpp()
#   nfxp_solve_hmm()       -- internal NFXP solver using HMM likelihood


# ── Observation-model constructor ─────────────────────────────────────────────

#' Specify an observation / emission distribution for HMM filtering
#'
#' Returns a structured `"ddcm_hmm_obs"` object consumed by [ddcm_hmm()],
#' [hmm_filter()], and related functions.  Three observation types are
#' supported:
#'
#' * **`"identity"`** — the observed and true state are the same (\eqn{y_t =
#'   s_t}).  Equivalent to perfect state measurement.  The HMM likelihood
#'   collapses to the standard NFXP likelihood in this case.
#' * **`"matrix"`** — the user supplies an \eqn{S \times S_\text{obs}}
#'   **row-stochastic** matrix `emission` where `emission[s, y]` =
#'   \eqn{P(\text{observe } y \mid \text{true state } s)}.  \eqn{S_\text{obs}}
#'   may equal \eqn{S} (square matrix) or differ.
#' * **`"custom"`** — the user supplies a function
#'   `emission_fn(s, y, ...)` that returns a scalar probability.
#'   Called for every (s, y) pair at every time step; a pure-R path only.
#'
#' @param type     Character.  One of `"identity"` (default), `"matrix"`, or
#'   `"custom"`.
#' @param emission For `type = "matrix"`: a numeric matrix with \eqn{S} rows
#'   and \eqn{S_\text{obs}} columns.  Each row must sum to 1 (or will be
#'   normalised with a warning).  Row index is the *true* state; column index
#'   is the *observed* state.  Default `NULL`.
#' @param emission_fn For `type = "custom"`: a function
#'   `function(s, y, ...)` returning a non-negative probability scalar.
#'   Default `NULL`.
#' @param n_obs_states For `type = "identity"` or `"matrix"`: the number of
#'   distinct observable states.  When `NULL` (default) it is inferred from
#'   `emission` (number of columns) or assumed equal to the structural state
#'   space size at solve time.
#'
#' @return An S3 object of class `"ddcm_hmm_obs"` with fields:
#'   \describe{
#'     \item{`type`}{Character emission type.}
#'     \item{`emission`}{Emission matrix or `NULL`.}
#'     \item{`emission_fn`}{Emission function or `NULL`.}
#'     \item{`n_obs_states`}{Integer number of observable states or `NULL`.}
#'   }
#'
#' @seealso [ddcm_hmm()], [hmm_filter()], [hmm_smoother()]
#'
#' @examples
#' # Identity emission (no noise)
#' obs <- new_hmm_obs("identity")
#'
#' # Matrix emission: 4 true states, observed with 80% accuracy
#' S <- 4L
#' E <- diag(0.8, S) + 0.2 / S * matrix(1, S, S)
#' obs_noisy <- new_hmm_obs("matrix", emission = E)
#'
#' @export
new_hmm_obs <- function(type = c("identity", "matrix", "custom"),
                        emission    = NULL,
                        emission_fn = NULL,
                        n_obs_states = NULL) {
  type <- match.arg(type)

  if (type == "matrix") {
    if (!is.matrix(emission) || !is.numeric(emission)) {
      stop_ddcm(
        "`emission` must be a numeric matrix for type = \"matrix\"."
      )
    }
    # Row-normalise with a warning if needed
    rs <- rowSums(emission)
    if (any(abs(rs - 1.0) > 1e-6)) {
      warning("[ddcm] `emission` rows are not unit-sum; normalising.")
      emission <- emission / rs
    }
    n_obs_states <- ncol(emission)
  }

  if (type == "custom") {
    if (!is.function(emission_fn)) {
      stop_ddcm(
        "`emission_fn` must be a function(s, y) for type = \"custom\"."
      )
    }
  }

  if (!is.null(n_obs_states)) {
    n_obs_states <- as.integer(n_obs_states)
    if (n_obs_states < 1L) {
      stop_ddcm("`n_obs_states` must be a positive integer.")
    }
  }

  structure(
    list(
      type         = type,
      emission     = emission,
      emission_fn  = emission_fn,
      n_obs_states = n_obs_states
    ),
    class = "ddcm_hmm_obs"
  )
}


# ── Validator ──────────────────────────────────────────────────────────────────

#' Validate a \code{ddcm_hmm_obs} observation model
#'
#' @param obs_model Object to validate; must be a `"ddcm_hmm_obs"` list.
#' @param S         Optional integer.  Structural state-space size.  If
#'   supplied, matrix dimensions are checked against `S`.
#'
#' @return Invisibly returns `obs_model`.
#' @keywords internal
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
  K <- length(P_list)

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


# ── Forward filter (user-facing) ──────────────────────────────────────────────

#' HMM forward filter for a single agent sequence
#'
#' Runs the scaled forward algorithm to compute the filtered state probabilities
#' \eqn{P(s_t \mid y_{1:t}, a_{1:t}; \theta)} and the sequence log-likelihood.
#'
#' The inputs are the structural model components at the current parameter
#' estimates (`ccp`, `P`, the CCPs and transition matrices), together with an
#' observation model (`obs_model`) that maps structural states to observed
#' emissions.
#'
#' @param obs_seq    Integer vector, length T.  Observed state indices
#'   (1-indexed, as produced by [build_state_space()]).
#' @param act_seq    Integer vector, length T.  Action indices (1-indexed,
#'   aligned with [estimate_transitions()] action levels).
#' @param ccp        Numeric matrix, S × K.  Conditional choice probabilities
#'   [from bellman_operator() or nfxp_solve()].
#' @param P          A `ddcm_transitions` object.
#' @param obs_model  A `"ddcm_hmm_obs"` object from [new_hmm_obs()].
#' @param init_dist  Initial state distribution.  `"uniform"` (default),
#'   `"ergodic"` (stationary distribution of the CCP-mixed chain), or a
#'   numeric probability vector of length S.
#' @param engine     `"auto"` (default), `"cpp"`, or `"r"`.  Controls whether
#'   the C++/Armadillo acceleration is used.
#'
#' @return An S3 object of class `"ddcm_hmm_filter"` with elements:
#'   \describe{
#'     \item{`alpha`}{S × T matrix of normalised forward probabilities —
#'       the filtered state beliefs at each period.}
#'     \item{`loglik`}{Scalar sequence log-likelihood.}
#'     \item{`filtered_state`}{Integer vector, length T — the most probable
#'       state at each period (mode of the filtered distribution).}
#'     \item{`obs_seq`,`act_seq`}{The input sequences (1-indexed).}
#'   }
#'
#' @seealso [hmm_smoother()], [hmm_viterbi()], [ddcm_hmm()]
#' @export
hmm_filter <- function(obs_seq,
                       act_seq,
                       ccp,
                       P,
                       obs_model,
                       init_dist = "uniform",
                       engine    = c("auto", "cpp", "r")) {
  engine <- match.arg(engine)
  check_hmm_obs(obs_model)

  if (!inherits(P, "ddcm_transitions")) {
    stop_ddcm("`P` must be a `ddcm_transitions` object.")
  }
  if (!is.matrix(ccp) || ncol(ccp) != attr(P, "n_actions")) {
    stop_ddcm("`ccp` must be an S x K matrix.")
  }

  obs_seq <- as.integer(obs_seq)
  act_seq <- as.integer(act_seq)
  if (length(obs_seq) != length(act_seq)) {
    stop_ddcm("`obs_seq` and `act_seq` must have the same length.")
  }

  S    <- nrow(ccp)
  emit <- .build_emit_mat(obs_model, S)
  init <- .build_hmm_init(init_dist, S, ccp = ccp, P = P)

  # Convert to 0-indexed for C++
  obs0 <- obs_seq - 1L
  act0 <- act_seq - 1L

  eng <- .resolve_engine(engine)

  res <- if (eng == "cpp" && .ddcm_rcpp_loaded() && obs_model$type != "custom") {
    hmm_forward_cpp(obs0, act0, ccp, P, emit, init)
  } else {
    .hmm_forward_r(obs0, act0, ccp, P, emit, init)
  }

  structure(
    list(
      alpha          = res$alpha,
      loglik         = res$loglik,
      filtered_state = apply(res$alpha, 2L, which.max),  # mode
      obs_seq        = obs_seq,
      act_seq        = act_seq
    ),
    class = "ddcm_hmm_filter"
  )
}


# ── Smoother (user-facing) ────────────────────────────────────────────────────

#' HMM forward-backward smoother for a single agent sequence
#'
#' Combines the forward and backward passes to compute the smoothed marginal
#' state probabilities \eqn{P(s_t \mid y_{1:T}, a_{1:T}; \theta)} and the
#' posterior state-pair probabilities.
#'
#' @param obs_seq   Integer vector, length T.  Observed state indices (1-indexed).
#' @param act_seq   Integer vector, length T.  Action indices (1-indexed).
#' @param ccp       S × K matrix of conditional choice probabilities.
#' @param P         A `ddcm_transitions` object.
#' @param obs_model A `"ddcm_hmm_obs"` object from [new_hmm_obs()].
#' @param init_dist Initial state distribution.  Default `"uniform"`.
#' @param engine    `"auto"`, `"cpp"`, or `"r"`.
#'
#' @return An S3 object of class `"ddcm_hmm_smoother"` with elements:
#'   \describe{
#'     \item{`gamma`}{S × T matrix of smoothed marginal state probabilities.}
#'     \item{`alpha`}{S × T forward variables.}
#'     \item{`beta`}{S × T backward variables.}
#'     \item{`loglik`}{Scalar sequence log-likelihood.}
#'     \item{`smoothed_state`}{Integer vector, length T — MAP state at each
#'       period under the full-sequence posterior.}
#'   }
#'
#' @seealso [hmm_filter()], [hmm_viterbi()], [ddcm_hmm()]
#' @export
hmm_smoother <- function(obs_seq,
                         act_seq,
                         ccp,
                         P,
                         obs_model,
                         init_dist = "uniform",
                         engine    = c("auto", "cpp", "r")) {
  engine <- match.arg(engine)
  check_hmm_obs(obs_model)

  if (!inherits(P, "ddcm_transitions")) {
    stop_ddcm("`P` must be a `ddcm_transitions` object.")
  }

  obs_seq <- as.integer(obs_seq)
  act_seq <- as.integer(act_seq)
  if (length(obs_seq) != length(act_seq)) {
    stop_ddcm("`obs_seq` and `act_seq` must have the same length.")
  }

  S    <- nrow(ccp)
  emit <- .build_emit_mat(obs_model, S)
  init <- .build_hmm_init(init_dist, S, ccp = ccp, P = P)

  obs0 <- obs_seq - 1L
  act0 <- act_seq - 1L
  eng  <- .resolve_engine(engine)

  if (eng == "cpp" && .ddcm_rcpp_loaded() && obs_model$type != "custom") {
    res <- hmm_smooth_cpp(obs0, act0, ccp, P, emit, init)
    gamma <- res$gamma
    alpha <- res$alpha
    beta  <- res$beta
    ll    <- res$loglik
  } else {
    fwd   <- .hmm_forward_r(obs0, act0, ccp, P, emit, init)
    beta  <- .hmm_backward_r(obs0, act0, ccp, P, emit)
    # Compute gamma from normalised alpha and beta
    gamma <- fwd$alpha * beta
    norm  <- colSums(gamma)
    gamma <- sweep(gamma, 2L, pmax(norm, 1e-300), "/")
    alpha <- fwd$alpha
    ll    <- fwd$loglik
  }

  structure(
    list(
      gamma          = gamma,
      alpha          = alpha,
      beta           = beta,
      loglik         = ll,
      smoothed_state = apply(gamma, 2L, which.max)
    ),
    class = "ddcm_hmm_smoother"
  )
}


# ── Viterbi (user-facing) ─────────────────────────────────────────────────────

#' Viterbi MAP state-sequence decoding for a single agent sequence
#'
#' Finds the most probable hidden state sequence
#' \eqn{\arg\max_{s_{1:T}} P(s_{1:T} \mid y_{1:T}, a_{1:T}; \theta)}.
#'
#' @param obs_seq   Integer vector, length T.  Observed state indices (1-indexed).
#' @param act_seq   Integer vector, length T.  Action indices (1-indexed).
#' @param ccp       S × K matrix of conditional choice probabilities.
#' @param P         A `ddcm_transitions` object.
#' @param obs_model A `"ddcm_hmm_obs"` object from [new_hmm_obs()].
#' @param init_dist Initial state distribution.  Default `"uniform"`.
#' @param engine    `"auto"`, `"cpp"`, or `"r"`.
#'
#' @return Named list with:
#'   \describe{
#'     \item{`path`}{Integer vector, length T — MAP state sequence (1-indexed).}
#'     \item{`logp`}{Scalar — log-probability of the MAP path.}
#'   }
#'
#' @seealso [hmm_filter()], [hmm_smoother()]
#' @export
hmm_viterbi <- function(obs_seq,
                        act_seq,
                        ccp,
                        P,
                        obs_model,
                        init_dist = "uniform",
                        engine    = c("auto", "cpp", "r")) {
  engine <- match.arg(engine)
  check_hmm_obs(obs_model)

  obs_seq <- as.integer(obs_seq)
  act_seq <- as.integer(act_seq)

  S    <- nrow(ccp)
  emit <- .build_emit_mat(obs_model, S)
  init <- .build_hmm_init(init_dist, S, ccp = ccp, P = P)

  obs0 <- obs_seq - 1L
  act0 <- act_seq - 1L
  eng  <- .resolve_engine(engine)

  log_ccp  <- log(pmax(ccp, .Machine$double.eps))
  log_emit <- log(pmax(emit, .Machine$double.eps))
  log_init <- log(pmax(init, .Machine$double.eps))

  if (eng == "cpp" && .ddcm_rcpp_loaded() && obs_model$type != "custom") {
    res  <- hmm_viterbi_cpp(obs0, act0, log_ccp, P, log_emit, log_init)
    path <- res$path + 1L   # convert 0-indexed back to 1-indexed
    logp <- res$logp
  } else {
    # Pure-R Viterbi
    T     <- length(obs_seq)
    delta <- matrix(-Inf, nrow = S, ncol = T)
    psi   <- matrix(0L,  nrow = S, ncol = T)

    P_dense <- lapply(P, function(m) {
      d <- as.matrix(m)
      log_d <- ifelse(d > 0, log(d), -1e300)
      log_d
    })

    y0 <- obs0[1L] + 1L; a0 <- act0[1L] + 1L
    delta[, 1L] <- log_init + log_emit[, y0] + log_ccp[, a0]

    for (t in 2L:T) {
      a_prev <- act0[t - 1L] + 1L
      yt     <- obs0[t] + 1L
      at     <- act0[t] + 1L
      for (s2 in seq_len(S)) {
        scores <- delta[, t - 1L] + P_dense[[a_prev]][, s2]
        best   <- which.max(scores)
        delta[s2, t] <- scores[best] + log_emit[s2, yt] + log_ccp[s2, at]
        psi[s2, t]   <- best
      }
    }

    path <- integer(T)
    path[T] <- which.max(delta[, T])
    for (t in (T - 1L):1L) path[t] <- psi[path[t + 1L], t + 1L]
    logp <- max(delta[, T])
  }

  list(path = as.integer(path), logp = logp)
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
#'
#' @return Scalar log-likelihood.
#' @keywords internal
hmm_loglik <- function(panel_data, ccp, P, emit, init, engine = "auto") {
  eng <- .resolve_engine(engine)

  if (eng == "cpp" && .ddcm_rcpp_loaded()) {
    hmm_panel_loglik_cpp(
      obs_list = panel_data$obs_list,
      act_list = panel_data$act_list,
      ccp      = ccp,
      P_list   = P,
      emit     = emit,
      init     = init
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
#' @param bellman_tol VFI tolerance.
#' @param bellman_iter Max VFI iterations.
#' @param inner_algo  Inner Bellman algorithm.
#' @param engine      Compute engine.
#' @param error_dist  Error distribution (used for the Bellman inner loop).
#'
#' @return S3 object of class `"ddcm_nfxp"` (same as [nfxp_solve()]).
#' @keywords internal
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
                            bellman_tol   = 1e-10,
                            bellman_iter  = 10000L,
                            inner_algo    = "vfi",
                            engine        = "auto",
                            error_dist    = "ev1",
                            m             = 5L,
                            k_eval        = 20L,
                            omega         = 1.5,
                            frac          = 0.3,
                            seed          = 42L,
                            n_coarse      = NULL,
                            coarse_tol    = NULL) {
  check_hmm_obs(obs_model)

  S <- attr(P, "n_states")
  K <- attr(P, "n_actions")

  inner_algo <- match.arg(inner_algo,
    c("auto", "vfi", "howard", "aitken", "steffensen", "squarem",
      "anderson", "epsilon", "newton_mpi", "sor", "randomized",
      "multigrid", "concave_monotone"))
  eng <- .resolve_engine(engine)

  # Pre-process: split panel into per-agent (obs, act) sequences (0-indexed)
  panel_data <- .prepare_hmm_panel(dt, id_var, time_var, state_var, action_var, P)

  # Build emission matrix once (static; does not depend on theta)
  emit <- .build_emit_mat(obs_model, S)

  # Pre-build Bellman transition cache
  P_prebuilt <- .ddcm_prebuilt_transitions(P)

  nll_hmm <- function(theta) {
    util <- tryCatch(
      .base_util_from_fn(util_fn, theta, S, K),
      error = function(e) {
        stop_ddcm("util_fn() threw an error: ", conditionMessage(e))
      }
    )

    bel <- .bellman_operator_prebuilt(
      prebuilt   = P_prebuilt,
      util       = util,
      P          = P,
      beta       = beta,
      tol        = bellman_tol,
      max_iter   = bellman_iter,
      inner_algo = inner_algo,
      eng        = eng,
      V          = rep(0.0, S),
      error_dist = error_dist,
      error_sep  = TRUE,
      n_sim_draws = 500L,
      shock_process = NULL,
      util_fn    = util_fn,
      theta      = theta,
      m          = m,
      k_eval     = k_eval,
      omega      = omega,
      frac       = frac,
      seed       = seed,
      n_coarse   = n_coarse,
      coarse_tol = coarse_tol
    )

    ccp  <- bel$ccp
    # Initial distribution (recomputed at each theta if "ergodic")
    init <- .build_hmm_init(hmm_init_dist, S, ccp = ccp, P = P)

    ll <- hmm_loglik(panel_data, ccp, P, emit, init, engine = eng)
    -ll  # return negative log-likelihood for minimisation
  }

  # Scale for nlminb
  nlminb_scale  <- if (!is.null(control$scale)) control$scale else
                     pmax(abs(theta_init), 1e-4)
  control$scale <- NULL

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
    prebuilt   = P_prebuilt,
    util       = util_hat,
    P          = P,
    beta       = beta,
    tol        = bellman_tol,
    max_iter   = bellman_iter,
    inner_algo = inner_algo,
    eng        = eng,
    V          = rep(0.0, S),
    error_dist = error_dist,
    error_sep  = TRUE,
    n_sim_draws = 500L,
    shock_process = NULL,
    util_fn    = util_fn,
    theta      = theta_hat,
    m          = m,
    k_eval     = k_eval,
    omega      = omega,
    frac       = frac,
    seed       = seed,
    n_coarse   = n_coarse,
    coarse_tol = coarse_tol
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
      engine    = engine
    )
    belief_list[[i]] <- fwd$alpha   # S x T_i matrix
  }

  structure(
    list(
      theta     = theta_hat,
      loglik    = -opt$objective,
      V         = bel_hat$V,
      ccp       = ccp_hat,
      bellman   = bel_hat,
      optimizer = opt,
      converged = (opt$convergence == 0L) && bel_hat$converged,
      # HMM-specific fields stored on the nfxp result
      obs_model    = obs_model,
      belief_states = belief_list,
      panel_data   = panel_data,
      hmm_init_dist = hmm_init_dist,
      emit          = emit
    ),
    class = c("ddcm_nfxp")
  )
}


# ── Top-level ddcm_hmm() wrapper ──────────────────────────────────────────────

#' Estimate a DDC model with partially observed states via HMM filtering
#'
#' Convenience wrapper around [ddcm()] that validates `obs_model`, restricts
#' the algorithm to `"nfxp"` (the only estimator compatible with HMM
#' filtering), and passes all arguments through.
#'
#' When `obs_model` is provided, the outer log-likelihood is computed via the
#' HMM forward algorithm:
#' \deqn{\ell(\theta) = \sum_i \log \prod_t \left[\sum_s b_t(s)\,
#'   P(a_{it} \mid s;\,\theta)\right]}
#' where \eqn{b_t(s)} is the econometrician's filtered belief about the true
#' state at time t, computed from the observed state emissions and the Markov
#' transition law.
#'
#' @param formula A formula of the form `choice ~ sv1 + sv2 | time_var`.
#'   The state variables on the right-hand side are interpreted as **observed**
#'   (possibly noisy) state variables.  The structural state space is built
#'   from these observations and the emission model maps structural states to
#'   observed ones.
#' @param data A `data.frame` or `data.table`.
#' @param util_fn,theta_init,beta Standard [ddcm()] arguments.
#' @param obs_model A `"ddcm_hmm_obs"` object from [new_hmm_obs()].
#' @param id_var Character.  Agent/unit identifier column.  Required when the
#'   data contain multiple agents; used to group observation sequences.
#' @param hmm_init_dist Initial state distribution for the forward algorithm.
#'   `"uniform"` (default), `"ergodic"`, or a numeric probability vector of
#'   length S.
#' @param ...   Additional arguments forwarded to [ddcm()] (e.g., `breaks`,
#'   `bellman_tol`, `inner_algo`, `engine`).
#'
#' @return A fitted `"ddcm"` object with two additional fields:
#'   \describe{
#'     \item{`obs_model`}{The supplied observation model.}
#'     \item{`belief_states`}{A list of S × T filtered belief matrices, one
#'       per agent.}
#'   }
#'
#' @seealso [new_hmm_obs()], [hmm_filter()], [hmm_smoother()], [ddcm()]
#'
#' @examples
#' \dontrun{
#' # Bus replacement with noisy mileage observation
#' E <- diag(0.85, 5L) + 0.15 / 5L * matrix(1, 5L, 5L)
#' obs <- new_hmm_obs("matrix", emission = E)
#' fit <- ddcm_hmm(
#'   formula    = choice ~ miles | t,
#'   data       = bus_panel,
#'   util_fn    = util_fn,
#'   theta_init = c(cost = -0.5, RC = -5.0),
#'   beta       = 0.9,
#'   id_var     = "id",
#'   obs_model  = obs
#' )
#' }
#'
#' @export
ddcm_hmm <- function(formula,
                     data,
                     util_fn,
                     theta_init,
                     beta,
                     obs_model,
                     id_var        = NULL,
                     hmm_init_dist = "uniform",
                     ...) {
  check_hmm_obs(obs_model)

  # Validate hmm_init_dist early (allow "ergodic" — computed per-theta)
  if (!is.character(hmm_init_dist) ||
      !hmm_init_dist %in% c("uniform", "ergodic")) {
    if (!is.numeric(hmm_init_dist)) {
      stop_ddcm(
        '`hmm_init_dist` must be "uniform", "ergodic", or a numeric vector.'
      )
    }
  }

  ddcm(
    formula       = formula,
    data          = data,
    util_fn       = util_fn,
    theta_init    = theta_init,
    beta          = beta,
    id_var        = id_var,
    algorithm     = "nfxp",   # CCP is incompatible with HMM
    obs_model     = obs_model,
    hmm_init_dist = hmm_init_dist,
    ...
  )
}


# ── S3 print methods ──────────────────────────────────────────────────────────

#' @export
print.ddcm_hmm_obs <- function(x, ...) {
  cat("<ddcm_hmm_obs>\n")
  cat(sprintf("  Type     : %s\n", x$type))
  if (x$type == "matrix") {
    cat(sprintf("  Emission : %d x %d matrix\n",
                nrow(x$emission), ncol(x$emission)))
    diag_acc <- mean(diag(x$emission))
    cat(sprintf("  Mean diag: %.3f (accuracy proxy)\n", diag_acc))
  }
  if (x$type == "identity") {
    cat("  Emission : identity (exact state observation)\n")
  }
  if (x$type == "custom") {
    cat("  Emission : custom function\n")
  }
  invisible(x)
}


#' @export
print.ddcm_hmm_filter <- function(x, ...) {
  T <- length(x$obs_seq)
  S <- nrow(x$alpha)
  cat("<ddcm_hmm_filter>\n")
  cat(sprintf("  T        : %d periods\n", T))
  cat(sprintf("  S        : %d states\n",  S))
  cat(sprintf("  Log-lik  : %.4f\n",        x$loglik))
  cat(sprintf("  Filter entropy (mean): %.3f\n",
              mean(-colSums(x$alpha * log(pmax(x$alpha, 1e-300))))))
  invisible(x)
}


#' @export
print.ddcm_hmm_smoother <- function(x, ...) {
  T <- ncol(x$gamma)
  S <- nrow(x$gamma)
  cat("<ddcm_hmm_smoother>\n")
  cat(sprintf("  T        : %d periods\n",  T))
  cat(sprintf("  S        : %d states\n",   S))
  cat(sprintf("  Log-lik  : %.4f\n",         x$loglik))
  cat(sprintf("  Smoother entropy (mean): %.3f\n",
              mean(-colSums(x$gamma * log(pmax(x$gamma, 1e-300))))))
  invisible(x)
}


#' @export
summary.ddcm_hmm_filter <- function(object, ...) {
  T <- length(object$obs_seq)
  S <- nrow(object$alpha)
  cat("<ddcm_hmm_filter> summary\n")
  cat(sprintf("  T       : %d periods\n",  T))
  cat(sprintf("  S       : %d states\n",   S))
  cat(sprintf("  Log-lik : %.6f\n",        object$loglik))
  cat("  Filtered state (first 6 periods):\n")
  cat("   ", paste(head(object$filtered_state, 6L), collapse = " "), "\n")
  invisible(object)
}


#' @export
summary.ddcm_hmm_smoother <- function(object, ...) {
  T <- ncol(object$gamma)
  S <- nrow(object$gamma)
  cat("<ddcm_hmm_smoother> summary\n")
  cat(sprintf("  T       : %d periods\n",  T))
  cat(sprintf("  S       : %d states\n",   S))
  cat(sprintf("  Log-lik : %.6f\n",        object$loglik))
  cat("  Smoothed state (first 6 periods):\n")
  cat("   ", paste(head(object$smoothed_state, 6L), collapse = " "), "\n")
  invisible(object)
}
