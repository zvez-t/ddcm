# Prediction and simulation methods for the ddcm class.


# -- predict --------------------------------------------------------------------

#' Predict choice probabilities or state values from a fitted DDC model
#'
#' Returns either the conditional choice probabilities (CCPs) or the value
#' function V(s) for a set of observations.
#'
#' @param object  A `"ddcm"` object.
#' @param newdata Optional `data.frame` or `data.table` with the same state
#'   variables as the training data.  If `NULL` (default), in-sample
#'   predictions based on `object$state_ids` are returned.
#' @param type    Character.  `"prob"` (default) returns an \eqn{n \times K}
#'   matrix of predicted choice probabilities.  `"value"` returns a length-n
#'   vector of state values V(s).
#' @param ...     Ignored.
#'
#' @details
#' For **finite-horizon** models, `newdata` must contain the time variable
#' specified in the formula so that the correct period-t CCP or value can be
#' extracted.  If no time variable is found, period 1 is used with a warning.
#'
#' If `newdata` contains observations whose state variable values do not appear
#' in the training state space, the corresponding rows contain `NA` and a
#' warning is issued.
#'
#' @return
#' * `type = "prob"`: numeric matrix, rows = observations, columns = actions.
#'   Column names are set to the original action levels.
#' * `type = "value"`: numeric vector of length n.
#'
#' @export
predict.ddcm <- function(object, newdata = NULL, type = c("prob", "value"), ...) {
  type        <- match.arg(type)
  is_infinite <- identical(object$horizon, "infinite")
  state_vars  <- object$formula_parsed$state_vars
  time_origin <- object$time_origin

  # -- Resolve state_ids and (for finite horizon) time indices -----------------
  if (is.null(newdata)) {
    sids <- object$state_ids
    tids <- NULL
  } else {
    newdata <- .as_dt_copy(newdata)

    # Re-apply the same discretisation used during fitting.
    # object$breaks stores resolved numeric cut-points (not the original
    # integer bin count), so bins are identical to those used in training.
    # Only discretize columns that are present in newdata -- if the caller
    # already provides the pre-discretised _bin column it is used as-is.
    if (!is.null(object$breaks)) {
      disc_vars    <- names(object$breaks)
      to_disc      <- intersect(disc_vars, names(newdata))
      if (length(to_disc) > 0L) {
        newdata <- discretize(newdata, cols = to_disc,
                              breaks = object$breaks[to_disc])
      }
      # state_vars already has the _bin names (set during ddcm() fitting)
    }

    # Map observations to state_ids via the state_space look-up table
    lookup  <- object$state_space$states[, c(state_vars, "state_id"),
                                         with = FALSE]
    mapped  <- lookup[newdata, on = state_vars]
    sids    <- mapped[["state_id"]]

    if (anyNA(sids)) {
      warning("[ddcm] ", sum(is.na(sids)),
              " observation(s) map to unseen states (NA returned).")
    }

    # For finite horizon, also grab the time index from newdata
    tv <- object$formula_parsed$time_var
    if (!is_infinite && !is.null(tv) && tv %in% names(newdata)) {
      tids <- as.integer(newdata[[tv]])
    } else {
      tids <- NULL
    }
  }

  # -- Return predictions -------------------------------------------------------
  if (type == "prob") {
    action_labels <- as.character(attr(object$P, "action_levels"))

    # HMM path: use belief-weighted CCPs when the model was fitted with
    # an observation model.  The in-sample filtered beliefs stored in
    # object$belief_states give b_t(s) = P(s_t | history_t), and the
    # predicted choice probability is sum_s b_t(s) * CCP(a | s).
    if (!is.null(object$obs_model) && !is.null(object$belief_states) &&
        is.null(newdata)) {
      n      <- length(sids)
      out    <- matrix(NA_real_, nrow = n, ncol = ncol(object$ccp))
      colnames(out) <- action_labels
      # Rebuild obs-to-belief index: panel_data stores per-agent sequences;
      # we need the belief at the observation's position.
      pd    <- object$inner$panel_data
      if (!is.null(pd)) {
        # Match each row's agent and position to a belief vector.
        # Fall back to structural-state CCP for rows without a belief.
        cum_lens <- c(0L, cumsum(lengths(pd$obs_list)))
        for (i in seq_len(n)) {
          # which agent owns this row?
          ag_idx <- findInterval(i - 1L, cum_lens, rightmost.closed = FALSE)
          ag_idx <- max(1L, min(ag_idx, length(object$belief_states)))
          pos_in_ag <- i - cum_lens[ag_idx]
          bmat <- object$belief_states[[ag_idx]]
          T_ag <- ncol(bmat)
          t_use <- max(1L, min(pos_in_ag, T_ag))
          b_t   <- bmat[, t_use]
          out[i, ] <- colSums(b_t * object$ccp)
        }
      } else {
        # No panel_data stored — fall through to structural-state CCP
        out <- object$ccp[sids, , drop = FALSE]
        rownames(out) <- NULL
      }
      colnames(out) <- action_labels
      return(out)
    }

    if (is_infinite) {
      out <- object$ccp[sids, , drop = FALSE]
      rownames(out) <- NULL
      colnames(out) <- action_labels
    } else {
      T_max <- length(object$ccp)
      K     <- ncol(object$ccp[[1L]])
      n     <- length(sids)
      out   <- matrix(NA_real_, nrow = n, ncol = K)
      colnames(out) <- action_labels

      if (is.null(tids)) {
        warning("[ddcm] No time variable available for finite-horizon prediction; ",
                "using period 1.")
        tids <- rep(1L, n)
      } else if (is.null(time_origin)) {
        warning("[ddcm] Finite-horizon model is missing its training time origin; ",
                "re-basing on `newdata` time values.")
        time_origin <- min(tids, na.rm = TRUE)
      }

      # Map calendar time to 1..T indices
      t_idx <- pmax(1L, pmin(tids - time_origin + 1L, T_max))

      for (i in seq_len(n)) {
        if (!is.na(sids[i])) {
          out[i, ] <- object$ccp[[t_idx[i]]][sids[i], ]
        }
      }
    }
    return(out)
  }

  # type == "value"
  if (is_infinite) {
    return(object$V[sids])
  } else {
    T_max <- ncol(object$V)
    if (is.null(tids)) {
      warning("[ddcm] No time variable available for finite-horizon value; ",
              "using period 1.")
      return(object$V[sids, 1L])
    } else if (is.null(time_origin)) {
      warning("[ddcm] Finite-horizon model is missing its training time origin; ",
              "re-basing on `newdata` time values.")
      time_origin <- min(tids, na.rm = TRUE)
    }
    t_idx <- pmax(1L, pmin(tids - time_origin + 1L, T_max))
    return(object$V[cbind(sids, t_idx)])
  }
}


# -- simulate -------------------------------------------------------------------

#' Forward-simulate agent trajectories from a fitted DDC model
#'
#' Simulates `nsim` independent agents for `n_periods` periods by drawing
#' actions from the estimated CCPs and next states from the estimated
#' transition matrices.
#'
#' @param object      A `"ddcm"` object.
#' @param nsim        Positive integer.  Number of agents/paths to simulate.
#'   Default `100L`.
#' @param seed        Optional integer seed passed to [set.seed()] for
#'   reproducibility.
#' @param n_periods   Positive integer.  Number of time periods per agent.
#'   For finite-horizon models this is capped at the horizon length.
#'   Default `50L`.
#' @param start_state Optional integer vector of length `nsim` giving the
#'   initial state index (1-based) for each agent.  If `NULL` (default),
#'   starting states are drawn uniformly from `1:n_states`.
#' @param shock_process Optional shock-process specification.  When provided,
#'   simulation uses draw-specific latent shocks even if the fitted model was
#'   estimated under separable errors.
#' @param return_shocks Logical.  If `TRUE`, one `shock_<k>` column per action
#'   dimension is appended to the returned simulation table.
#' @param ...         Ignored.
#'
#' @details
#' Transition rows that sum to zero (states never observed transitioning under
#' a particular action in the training data) fall back to a uniform distribution
#' over all states.
#'
#' @return A `data.table` with `nsim * n_periods` rows and columns:
#'   \describe{
#'     \item{`sim_id`}{Integer agent identifier (1 to `nsim`).}
#'     \item{`period`}{Integer period (1 to `n_periods`).}
#'     \item{`state_id`}{Integer state index at the start of the period.}
#'     \item{`action`}{Action taken, labelled with the original action levels.}
#'   }
#' @importFrom stats simulate
#' @export
simulate.ddcm <- function(object, nsim = 100L, seed = NULL,
                          n_periods = 50L, start_state = NULL,
                          shock_process = NULL,
                          return_shocks = FALSE,
                          ...) {
  .ddcm_restore_seed <- .ddcm_seed_guard(seed)
  on.exit(.ddcm_restore_seed(), add = TRUE)
  nsim      <- check_positive_integer(nsim,      "nsim")
  n_periods <- check_positive_integer(n_periods, "n_periods")

  S             <- object$state_space$n_states
  K             <- attr(object$P, "n_actions")
  action_levels <- attr(object$P, "action_levels")
  is_infinite   <- identical(object$horizon, "infinite")

  # Cap n_periods at the horizon for finite-horizon models
  if (!is_infinite) {
    T_model   <- if (is.matrix(object$V)) ncol(object$V) else length(object$ccp)
    n_periods <- min(n_periods, T_model)
  }

  if (!isTRUE(object$error_sep) || !is.null(shock_process)) {
    if (!is_infinite) {
      stop_ddcm("Non-separable simulation is currently implemented for infinite-horizon models only.")
    }
    shock_proc_use <- shock_process %||% object$shock_process
    if (is.null(shock_proc_use)) {
      ed_type <- .error_dist_type(object$error_dist %||% "normal")
      shock_proc_use <- if (identical(ed_type, "nonsep") && is.list(object$error_dist)) {
        object$error_dist
      } else {
        list(type = "iid", dist = if (identical(ed_type, "ev1")) "ev1" else "normal")
      }
    }
    out <- simulate_path_nonsep(
      P             = object$P,
      util_fn       = object$util_fn,
      theta         = object$theta,
      beta          = object$beta,
      V             = object$V,
      nsim          = nsim,
      n_periods     = n_periods,
      start_state   = start_state,
      shock_process = shock_proc_use,
      seed          = seed,
      action_levels = action_levels,
      return_shocks = return_shocks
    )
    data.table::setattr(out, "n_agents",  as.integer(nsim))
    data.table::setattr(out, "n_periods", as.integer(n_periods))
    data.table::setattr(out, "theta",     object$theta)
    data.table::setattr(out, "algorithm", object$algorithm)
    return(out)
  }

  # -- Initial states -----------------------------------------------------------
  if (is.null(start_state)) {
    start_state <- sample.int(S, nsim, replace = TRUE)
  } else {
    start_state <- as.integer(start_state)
    if (length(start_state) != nsim) {
      stop_ddcm(
        "`start_state` must have length equal to `nsim` (", nsim, ")."
      )
    }
    if (any(start_state < 1L | start_state > S, na.rm = TRUE)) {
      stop_ddcm("`start_state` values must be in 1:", S, ".")
    }
  }

  # -- Pre-build dense transition matrices --------------------------------------
  # Convert each S x S sparse matrix to dense and fix zero rows (never-seen
  # transitions under that action fall back to uniform).
  P_dense <- lapply(object$P, function(mat) {
    m  <- as.matrix(mat)
    rs <- rowSums(m)
    if (any(rs == 0)) m[rs == 0, ] <- 1.0 / S
    m / rowSums(m)   # row-normalise (guard against floating-point drift)
  })

  # -- Materialise CCPs ---------------------------------------------------------
  if (is_infinite) {
    ccp_inf  <- object$ccp    # S x K matrix
  } else {
    ccp_lst  <- object$ccp    # list of n_periods S x K matrices
  }

  # -- Simulation loop ----------------------------------------------------------
  n_rows  <- nsim * n_periods
  sim_ids <- integer(n_rows)
  periods <- integer(n_rows)
  states  <- integer(n_rows)
  actions <- integer(n_rows)

  row_idx <- 1L
  for (i in seq_len(nsim)) {
    s <- start_state[i]
    for (t in seq_len(n_periods)) {
      # Draw action from CCP at state s (and period t for finite horizon)
      ap <- if (is_infinite) ccp_inf[s, ] else ccp_lst[[t]][s, ]
      a  <- sample.int(K, 1L, prob = ap)

      sim_ids[row_idx] <- i
      periods[row_idx] <- t
      states[row_idx]  <- s
      actions[row_idx] <- a

      # Transition to the next state
      s <- sample.int(S, 1L, prob = P_dense[[a]][s, ])
      row_idx <- row_idx + 1L
    }
  }

  out <- data.table::data.table(
    sim_id   = sim_ids,
    period   = periods,
    state_id = states,
    action   = action_levels[actions]
  )
  data.table::setattr(out, "n_agents",  as.integer(nsim))
  data.table::setattr(out, "n_periods", as.integer(n_periods))
  data.table::setattr(out, "theta",     object$theta)
  data.table::setattr(out, "algorithm", object$algorithm)
  data.table::setattr(out, "class",
                      c("ddcm_sim", "data.table", "data.frame"))
  out
}