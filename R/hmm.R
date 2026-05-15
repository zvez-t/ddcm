# HMM filtering for DDC models with partially observed states.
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
#   nfxp_solve_hmm()       -- NFXP solver using HMM likelihood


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
    cache <- .hmm_prebuilt_transitions(P, eng)
    hmm_forward_cpp(obs0, act0, ccp, P, emit, init, prebuilt = cache)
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
    cache <- .hmm_prebuilt_transitions(P, eng)
    res <- hmm_smooth_cpp(obs0, act0, ccp, P, emit, init, prebuilt = cache)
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

  log_ccp  <- .safe_log(ccp)
  log_emit <- .safe_log(emit)
  log_init <- .safe_log(init)

  if (eng == "cpp" && .ddcm_rcpp_loaded() && obs_model$type != "custom") {
    cache <- .hmm_prebuilt_transitions(P, eng)
    res  <- hmm_viterbi_cpp(obs0, act0, log_ccp, P, log_emit, log_init, prebuilt = cache)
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
