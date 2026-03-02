# S3 methods for the "ddc" class.
# Provides print, summary, predict, simulate, coef, and logLik methods so
# that fitted models integrate naturally with R's generic function system.


# ── print ──────────────────────────────────────────────────────────────────────

#' Print a fitted DDC model
#'
#' @param x   A `"ddc"` object.
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.ddc <- function(x, ...) {
  hor_str <- if (identical(x$horizon, "infinite")) "infinite" else
    paste(x$horizon, "periods")

  cat("<ddc> Dynamic Discrete Choice Model\n")
  cat(sprintf("  Formula   : %s\n", deparse(x$formula)))
  cat(sprintf("  Algorithm : %s\n", toupper(x$algorithm)))
  cat(sprintf("  Horizon   : %s\n", hor_str))
  cat(sprintf("  Beta      : %.4f\n", x$beta))
  cat(sprintf("  States    : %d\n",   x$state_space$n_states))
  cat(sprintf("  N obs     : %d\n",   x$n_obs))
  cat(sprintf("  Converged : %s\n",   x$converged))
  cat(sprintf("  Log-lik   : %.4f\n", x$loglik))
  cat("  Parameters:\n")
  nms <- names(x$theta)
  if (is.null(nms)) nms <- paste0("theta[", seq_along(x$theta), "]")
  for (i in seq_along(x$theta)) {
    cat(sprintf("    %-20s %10.6f\n", nms[i], x$theta[i]))
  }
  invisible(x)
}


# ── summary ────────────────────────────────────────────────────────────────────

#' Summarise a fitted DDC model
#'
#' Returns a `"summary.ddc"` object that is auto-printed with a formatted
#' coefficient table, model dimensions, and convergence status.
#'
#' @param object A `"ddc"` object.
#' @param ...    Ignored.
#'
#' @return An object of class `"summary.ddc"`.  Key fields: `$coef_tbl`,
#'   `$loglik`, `$n_obs`, `$n_states`, `$n_actions`, `$converged`.
#' @export
summary.ddc <- function(object, ...) {
  nms <- names(object$theta)
  if (is.null(nms)) nms <- paste0("theta[", seq_along(object$theta), "]")

  coef_tbl <- data.frame(
    Estimate  = object$theta,
    row.names = nms,
    stringsAsFactors = FALSE
  )

  structure(
    list(
      formula   = object$formula,
      algorithm = object$algorithm,
      horizon   = object$horizon,
      beta      = object$beta,
      n_obs     = object$n_obs,
      n_states  = object$state_space$n_states,
      n_actions = attr(object$P, "n_actions"),
      converged = object$converged,
      loglik    = object$loglik,
      coef_tbl  = coef_tbl
    ),
    class = "summary.ddc"
  )
}

#' @export
print.summary.ddc <- function(x, ...) {
  hor_str <- if (identical(x$horizon, "infinite")) "infinite" else
    paste(x$horizon, "periods")

  cat("\nDynamic Discrete Choice Model\n")
  cat(strrep("-", 50), "\n", sep = "")
  cat(sprintf("Formula   : %s\n",    deparse(x$formula)))
  cat(sprintf("Algorithm : %s\n",    toupper(x$algorithm)))
  cat(sprintf("Horizon   : %s\n",    hor_str))
  cat(sprintf("Beta      : %.4f\n",  x$beta))
  cat(sprintf("N obs     : %d\n",    x$n_obs))
  cat(sprintf("States    : %d\n",    x$n_states))
  cat(sprintf("Actions   : %d\n",    x$n_actions))
  cat(sprintf("Converged : %s\n",    x$converged))
  cat(sprintf("Log-lik   : %.6f\n\n", x$loglik))
  cat("Coefficients:\n")
  print(x$coef_tbl, digits = 6L)
  cat(strrep("-", 50), "\n", sep = "")
  invisible(x)
}


# ── coef / logLik ──────────────────────────────────────────────────────────────

#' Extract coefficients from a fitted DDC model
#'
#' @param object A `"ddc"` object.
#' @param ...    Ignored.
#'
#' @return Named numeric vector of estimated parameters.
#' @export
coef.ddc <- function(object, ...) object$theta

#' Extract the log-likelihood from a fitted DDC model
#'
#' @param object A `"ddc"` object.
#' @param ...    Ignored.
#'
#' @return A `"logLik"` object with attributes `df` (number of parameters)
#'   and `nobs` (number of observations used in estimation).
#' @export
logLik.ddc <- function(object, ...) {
  val <- object$loglik
  attr(val, "df")   <- length(object$theta)
  attr(val, "nobs") <- object$n_obs
  class(val)        <- "logLik"
  val
}


# ── predict ────────────────────────────────────────────────────────────────────

#' Predict choice probabilities or state values from a fitted DDC model
#'
#' Returns either the conditional choice probabilities (CCPs) or the value
#' function V(s) for a set of observations.
#'
#' @param object  A `"ddc"` object.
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
predict.ddc <- function(object, newdata = NULL, type = c("prob", "value"), ...) {
  type        <- match.arg(type)
  is_infinite <- identical(object$horizon, "infinite")
  state_vars  <- object$formula_parsed$state_vars

  # ── Resolve state_ids and (for finite horizon) time indices ─────────────────
  if (is.null(newdata)) {
    sids <- object$state_ids
    tids <- NULL
  } else {
    newdata <- data.table::as.data.table(newdata)

    # Re-apply the same discretisation used during fitting.
    # object$breaks stores resolved numeric cut-points (not the original
    # integer bin count), so bins are identical to those used in training.
    # Only discretize columns that are present in newdata — if the caller
    # already provides the pre-discretised _bin column it is used as-is.
    if (!is.null(object$breaks)) {
      disc_vars    <- names(object$breaks)
      to_disc      <- intersect(disc_vars, names(newdata))
      if (length(to_disc) > 0L) {
        newdata <- discretize(newdata, cols = to_disc,
                              breaks = object$breaks[to_disc])
      }
      # state_vars already has the _bin names (set during ddc() fitting)
    }

    # Map observations to state_ids via the state_space look-up table
    lookup  <- object$state_space$states[, c(state_vars, "state_id"),
                                          with = FALSE]
    mapped  <- lookup[newdata, on = state_vars]
    sids    <- mapped[["state_id"]]

    if (anyNA(sids)) {
      warning("[ddc] ", sum(is.na(sids)),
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

  # ── Return predictions ───────────────────────────────────────────────────────
  if (type == "prob") {
    action_labels <- as.character(attr(object$P, "action_levels"))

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
        warning("[ddc] No time variable available for finite-horizon prediction; ",
                "using period 1.")
        tids <- rep(1L, n)
      }

      # Map calendar time to 1..T indices
      t_min <- min(tids, na.rm = TRUE)
      t_idx <- pmin(tids - t_min + 1L, T_max)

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
      warning("[ddc] No time variable available for finite-horizon value; ",
              "using period 1.")
      return(object$V[sids, 1L])
    }
    t_min <- min(tids, na.rm = TRUE)
    t_idx <- pmin(tids - t_min + 1L, T_max)
    return(object$V[cbind(sids, t_idx)])
  }
}


# ── simulate ───────────────────────────────────────────────────────────────────

#' Forward-simulate agent trajectories from a fitted DDC model
#'
#' Simulates `nsim` independent agents for `n_periods` periods by drawing
#' actions from the estimated CCPs and next states from the estimated
#' transition matrices.
#'
#' @param object      A `"ddc"` object.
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
simulate.ddc <- function(object, nsim = 100L, seed = NULL,
                          n_periods = 50L, start_state = NULL, ...) {
  if (!is.null(seed)) set.seed(seed)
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

  # ── Initial states ───────────────────────────────────────────────────────────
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

  # ── Pre-build dense transition matrices ──────────────────────────────────────
  # Convert each S x S sparse matrix to dense and fix zero rows (never-seen
  # transitions under that action fall back to uniform).
  P_dense <- lapply(object$P, function(mat) {
    m  <- as.matrix(mat)
    rs <- rowSums(m)
    if (any(rs == 0)) m[rs == 0, ] <- 1.0 / S
    m / rowSums(m)   # row-normalise (guard against floating-point drift)
  })

  # ── Materialise CCPs ─────────────────────────────────────────────────────────
  if (is_infinite) {
    ccp_inf  <- object$ccp    # S x K matrix
  } else {
    ccp_lst  <- object$ccp    # list of n_periods S x K matrices
  }

  # ── Simulation loop ──────────────────────────────────────────────────────────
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

  data.table::data.table(
    sim_id   = sim_ids,
    period   = periods,
    state_id = states,
    action   = action_levels[actions]
  )
}
