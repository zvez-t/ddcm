# S3 methods for the "ddcm" class and DGP-related classes.
# Provides print, summary, predict, simulate, coef, and logLik methods so
# that fitted models integrate naturally with R's generic function system.
# Also includes print/summary/plot for "ddcm_dgp", "ddcm_dgp_sim", and
# "ddcm_mc_study" objects introduced in Extension 4b.


# -- print ----------------------------------------------------------------------

#' Print a fitted DDC model
#'
#' @param x   A `"ddcm"` object.
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.ddcm <- function(x, ...) {
  hor_str <- if (identical(x$horizon, "infinite")) "infinite" else
    paste(x$horizon, "periods")

  cat("<ddcm> Dynamic Discrete Choice Model\n")
  cat(sprintf("  Formula   : %s\n", deparse(x$formula)))
  cat(sprintf("  Algorithm : %s\n", toupper(x$algorithm)))
  cat(sprintf("  Horizon   : %s\n", hor_str))
  cat(sprintf("  Beta      : %.4f\n", x$beta))
  if (!is.null(x$engine_used))
    cat(sprintf("  Engine    : %s (specified: %s)\n", x$engine_used, x$engine))
  if (!is.null(x$inner_algo))
    cat(sprintf("  Inner algo: %s\n", x$inner_algo))
  if (!is.null(x$error_dist))
    cat(sprintf("  Error dist: %s\n", .error_dist_type(x$error_dist)))
  cat(sprintf("  Error sep : %s\n", if (is.null(x$error_sep)) TRUE else x$error_sep))
  if (!is.null(x$n_sim_draws) && !isTRUE(x$error_sep))
    cat(sprintf("  Sim draws : %d\n", x$n_sim_draws))
  if (!is.null(x$obs_model))
    cat(sprintf("  HMM obs   : %s emission\n", x$obs_model$type))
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
  if (!is.null(x$gamma) && length(x$gamma) > 0L) {
    cat("  Transition parameters:\n")
    gnms <- names(x$gamma)
    if (is.null(gnms)) gnms <- paste0("gamma[", seq_along(x$gamma), "]")
    for (i in seq_along(x$gamma)) {
      cat(sprintf("    %-20s %10.6f\n", gnms[i], x$gamma[i]))
    }
  }
  invisible(x)
}


# -- summary --------------------------------------------------------------------

#' Summarise a fitted DDC model
#'
#' Returns a `"summary.ddcm"` object that is auto-printed with a formatted
#' coefficient table (including standard errors and z-statistics), model
#' dimensions, AIC, BIC, and convergence status.
#'
#' @param object  A `"ddcm"` object.
#' @param vcov.   Logical. If `TRUE` (default) the observed information matrix
#'   is numerically inverted to produce standard errors, z-values, and
#'   p-values. Set to `FALSE` for a faster summary showing only point estimates.
#' @param ...     Ignored.
#'
#' @return An object of class `"summary.ddcm"`.  Key fields: `$coef_tbl`,
#'   `$loglik`, `$aic`, `$bic`, `$vcov`, `$n_obs`, `$n_states`,
#'   `$n_actions`, `$converged`.
#' @export
summary.ddcm <- function(object, vcov. = TRUE, ...) {
  nms <- names(object$theta)
  if (is.null(nms)) nms <- paste0("theta[", seq_along(object$theta), "]")

  has_gamma  <- !is.null(object$gamma) && length(object$gamma) > 0L
  n_gamma    <- if (has_gamma) length(object$gamma) else 0L
  np         <- length(object$theta) + n_gamma
  all_pars   <- coef(object, which = "all")  # c(theta, gamma) or just theta
  all_nms    <- names(all_pars)
  if (is.null(all_nms)) all_nms <- paste0("par[", seq_len(np), "]")

  aic <- -2 * object$loglik + 2 * np
  bic <- -2 * object$loglik + np * log(max(object$n_obs, 1L))

  coef_tbl <- data.frame(
    Estimate  = all_pars,
    row.names = all_nms,
    stringsAsFactors = FALSE
  )

  vc <- NULL
  if (vcov.) {
    vc <- tryCatch(
      stats::vcov(object),
      warning = function(w) NULL,
      error   = function(e) NULL
    )
    if (!is.null(vc) && !anyNA(diag(vc)) && all(diag(vc) >= 0)) {
      se  <- sqrt(diag(vc))
      z   <- all_pars / se
      p   <- 2 * stats::pnorm(-abs(z))
      coef_tbl$`Std. Error` <- se
      coef_tbl$`z value`    <- z
      coef_tbl$`Pr(>|z|)`   <- p
    }
  }

  eng      <- if (!is.null(object$engine))       object$engine       else "auto"
  eng_used <- if (!is.null(object$engine_used))  object$engine_used  else .resolve_engine(eng)
  ialgo    <- if (!is.null(object$inner_algo))   object$inner_algo   else "vfi"
  opts_obj <- object$opts %||% bellman_opts()
  btol     <- opts_obj$tol
  biter    <- opts_obj$max_iter
  edist    <- if (!is.null(object$error_dist))   .error_dist_type(object$error_dist) else "ev1"
  esep     <- if (!is.null(object$error_sep)) object$error_sep else TRUE
  nsdraw   <- if (!is.null(object$n_sim_draws)) object$n_sim_draws else 500L

  structure(
    list(
      formula      = object$formula,
      algorithm    = object$algorithm,
      horizon      = object$horizon,
      beta         = object$beta,
      engine       = eng,
      engine_used  = eng_used,
      inner_algo   = ialgo,
      bellman_tol  = btol,
      bellman_iter = biter,
      error_dist   = edist,
      error_sep    = esep,
      n_sim_draws  = nsdraw,
      obs_model    = object$obs_model,
      joint_model  = has_gamma,
      transition_model = object$transition_model,
      n_gamma      = n_gamma,
      n_obs     = object$n_obs,
      n_states  = object$state_space$n_states,
      n_actions = attr(object$P, "n_actions"),
      converged = object$converged,
      loglik    = object$loglik,
      aic       = aic,
      bic       = bic,
      vcov      = vc,
      coef_tbl  = coef_tbl
    ),
    class = "summary.ddcm"
  )
}

#' @importFrom stats pnorm printCoefmat vcov
#' @export
print.summary.ddcm <- function(x, ...) {
  hor_str <- if (identical(x$horizon, "infinite")) "infinite" else
    paste(x$horizon, "periods")

  cat("\nDynamic Discrete Choice Model\n")
  cat(strrep("-", 52), "\n", sep = "")
  cat(sprintf("Formula   : %s\n",    deparse(x$formula)))
  cat(sprintf("Algorithm : %s\n",    toupper(x$algorithm)))
  cat(sprintf("Horizon   : %s\n",    hor_str))
  cat(sprintf("Beta      : %.4f\n",  x$beta))
  cat(sprintf("Engine    : %s (specified: %s)\n", x$engine_used, x$engine))
  cat(sprintf("Inner algo: %s\n",    x$inner_algo))
  cat(sprintf("Bellman   : tol = %.2g,  max_iter = %d\n", x$bellman_tol, x$bellman_iter))
  if (!is.null(x$error_dist))
    cat(sprintf("Error dist: %s\n", x$error_dist))
  cat(sprintf("Error sep : %s\n", x$error_sep))
  if (!isTRUE(x$error_sep))
    cat(sprintf("Sim draws : %d\n", x$n_sim_draws))
  if (!is.null(x$obs_model))
    cat(sprintf("HMM obs   : %s emission\n", x$obs_model$type))
  if (isTRUE(x$joint_model) && !is.null(x$transition_model))
    cat(sprintf("Trans mdl : %s (%d gamma params)\n",
                x$transition_model$type, x$n_gamma))
  cat(sprintf("N obs     : %d\n",    x$n_obs))
  cat(sprintf("States    : %d\n",    x$n_states))
  cat(sprintf("Actions   : %d\n",    x$n_actions))
  cat(sprintf("Converged : %s\n",    x$converged))
  cat(sprintf("Log-lik   : %.6f\n",  x$loglik))
  cat(sprintf("AIC       : %.4f\n",  x$aic))
  cat(sprintf("BIC       : %.4f\n\n", x$bic))
  cat("Coefficients:\n")
  stats::printCoefmat(
    x$coef_tbl, digits = 6L, signif.stars = TRUE,
    has.Pvalue = "Pr(>|z|)" %in% names(x$coef_tbl), ...
  )
  cat(strrep("-", 52), "\n", sep = "")
  invisible(x)
}


# -- coef / logLik --------------------------------------------------------------

#' Extract coefficients from a fitted DDC model
#'
#' @param object A `"ddcm"` object.
#' @param which  Character scalar.  `"all"` (default) returns the full
#'   parameter vector — both utility parameters `theta` and, for jointly
#'   estimated models, transition parameters `gamma`.  `"theta"` returns only
#'   the utility parameters.  `"gamma"` returns only the transition parameters
#'   (a zero-length vector for non-joint models).
#' @param ...    Ignored.
#'
#' @return Named numeric vector.
#' @export
coef.ddcm <- function(object, which = c("all", "theta", "gamma"), ...) {
  which     <- match.arg(which)
  has_gamma <- !is.null(object$gamma) && length(object$gamma) > 0L
  if (which == "theta") return(object$theta)
  if (which == "gamma") {
    if (!has_gamma) return(setNames(numeric(0L), character(0L)))
    return(object$gamma)
  }
  # "all": include gamma when present
  if (!has_gamma) return(object$theta)
  c(object$theta, object$gamma)
}

#' Extract the log-likelihood from a fitted DDC model
#'
#' @param object A `"ddcm"` object.
#' @param ...    Ignored.
#'
#' @return A `"logLik"` object with attributes `df` (number of parameters)
#'   and `nobs` (number of observations used in estimation).
#' @export
logLik.ddcm <- function(object, ...) {
  val <- object$loglik
  n_gamma         <- if (!is.null(object$gamma)) length(object$gamma) else 0L
  attr(val, "df")   <- length(object$theta) + n_gamma
  attr(val, "nobs") <- object$n_obs
  class(val)        <- "logLik"
  val
}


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
    newdata <- data.table::as.data.table(newdata)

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


# -- vcov -----------------------------------------------------------------------

#' Variance-covariance matrix of estimated parameters
#'
#' Computes the variance-covariance matrix by numerically inverting the
#' observed information matrix (Hessian of the negative log-likelihood at the
#' MLE). The log-likelihood is reconstructed from stored model components so
#' no original data is needed.
#'
#' For SMM and GMM models, the sandwich delta-method variance is used instead:
#' \deqn{V(\hat\theta) = \frac{1}{n}(J^\top W J)^{-1} J^\top W \Omega W J
#'   (J^\top W J)^{-1}}
#' where \eqn{J = \partial m(\hat\theta)/\partial\theta'} is the numerical
#' Jacobian of the model moments, \eqn{W} is the weight matrix used in
#' estimation, and \eqn{\Omega = \text{diag}(\hat{m}) - \hat{m}\hat{m}'} is
#' the multinomial variance of the empirical moments.
#'
#' @param object A `"ddcm"` object.
#' @param ...    Ignored.
#'
#' @details
#' The exact log-likelihood (Bellman-based) is used for all algorithms,
#' including models originally estimated with `"ccp"`. Standard errors are
#' therefore consistent and comparable with those from NFXP.
#'
#' For finite-horizon models, `time_ids` must be stored in the object; this
#' requires fitting with the current package version.
#'
#' @return A \eqn{p \times p} named numeric matrix, or a matrix of `NA` with
#'   a warning if the Hessian is singular or could not be computed.
#'
#' @importFrom stats optimHess vcov coef
#' @export
vcov.ddcm <- function(object, ...) {
  n_theta     <- length(object$theta)
  n_gamma     <- if (!is.null(object$gamma)) length(object$gamma) else 0L
  np          <- n_theta + n_gamma        # total parameter count
  S           <- object$state_space$n_states
  K           <- attr(object$P, "n_actions")
  is_infinite <- identical(object$horizon, "infinite")
  edist       <- object$error_dist
  esep        <- if (!is.null(object$error_sep)) object$error_sep else TRUE
  nsdraw      <- if (!is.null(object$n_sim_draws)) object$n_sim_draws else 500L
  shproc      <- object$shock_process

  # Build combined parameter names (theta then gamma)
  nms_theta <- names(object$theta)
  if (is.null(nms_theta)) nms_theta <- paste0("theta[", seq_len(n_theta), "]")
  nms_gamma <- if (n_gamma > 0L) names(object$gamma) else character(0L)
  if (n_gamma > 0L && is.null(nms_gamma))
    nms_gamma <- paste0("gamma[", seq_len(n_gamma), "]")
  nms <- c(nms_theta, nms_gamma)

  na_mat <- function() {
    m <- matrix(NA_real_, np, np)
    dimnames(m) <- list(nms, nms)
    m
  }

  # -- SMM / GMM: delta-method sandwich variance -----------------------------
  if (object$algorithm %in% c("smm", "gmm")) {
    m_hat   <- object$inner$moments_hat
    W       <- object$inner$weight_matrix
    P_obj   <- object$P
    beta    <- object$beta
    ufn     <- object$util_fn
    theta0  <- object$theta
    n_obs   <- object$n_obs
    L       <- length(m_hat)

    # Model moment function
    m_fn <- if (object$algorithm == "smm") {
      function(theta) {
        util <- .base_util_from_fn(ufn, theta, S, K)
        bel  <- tryCatch(
          bellman_operator(util, P_obj, beta,
                           opts          = object$opts,
                           error_sep     = esep,
                           n_sim_draws   = nsdraw,
                           shock_process = shproc,
                           util_fn       = ufn,
                           theta         = theta),
          error = function(e) NULL
        )
        if (is.null(bel)) return(rep(NA_real_, L))
        .smm_forward_moments(
          ccp       = bel$ccp,
          P         = P_obj,
          S         = S,
          K         = K,
          n_agents  = object$inner$n_sim_smm,
          n_periods = object$inner$n_sim_smm,
          burn_in   = 50L,
          seed      = object$inner$smm_seed
        )
      }
    } else {
      # gmm: analytic ergodic moments
      function(theta) {
        util <- .base_util_from_fn(ufn, theta, S, K)
        bel  <- tryCatch(
          bellman_operator(util, P_obj, beta,
                           opts          = object$opts,
                           error_sep     = esep,
                           n_sim_draws   = nsdraw,
                           shock_process = shproc,
                           util_fn       = ufn,
                           theta         = theta),
          error = function(e) NULL
        )
        if (is.null(bel)) return(rep(NA_real_, L))
        .gmm_ergodic_moments(bel$ccp, P_obj, S, K)
      }
    }

    # Numerical Jacobian: J (L x p)
    m0  <- m_fn(theta0)
    if (anyNA(m0)) return(na_mat())
    h   <- 1e-5
    J   <- matrix(0.0, L, np)
    for (j in seq_len(np)) {
      th_h     <- theta0
      th_h[j]  <- th_h[j] + h
      m_h      <- m_fn(th_h)
      if (anyNA(m_h)) return(na_mat())
      J[, j]   <- (m_h - m0) / h
    }

    # Omega: multinomial variance of m_hat (L x L)
    Omega <- diag(m_hat) - tcrossprod(m_hat)

    # Sandwich: A = J'WJ  (p x p);  B = J'W*Omega*W*J  (p x p)
    JtW <- t(J) %*% W
    A   <- JtW %*% J
    B   <- JtW %*% Omega %*% W %*% J

    Ainv <- tryCatch(
      solve(A),
      error = function(e) {
        warning("[ddcm] SMM/GMM: J'WJ is singular; standard errors unavailable.")
        NULL
      }
    )
    if (is.null(Ainv)) return(na_mat())

    vc <- (Ainv %*% B %*% Ainv) / n_obs
    dimnames(vc) <- list(nms, nms)
    return(vc)
  }

  # Snapshot variables for closure (avoids capturing the full ddcm object)
  s_ids <- object$state_ids
  a_ids <- object$action_ids
  P     <- object$P
  beta  <- object$beta
  ufn   <- object$util_fn

  # ── Joint model: NLL over c(theta, gamma) ────────────────────────────────────
  is_joint <- n_gamma > 0L && !is.null(object$inner$trans_from)

  if (is_joint && is_infinite) {
    tm_fit     <- object$inner$transition_model
    trans_from <- object$inner$trans_from
    trans_act  <- object$inner$trans_action_id
    trans_to   <- object$inner$trans_to
    al         <- attr(P, "action_levels")

    nll_fn_joint <- function(par) {
      theta <- par[seq_len(n_theta)]
      gamma <- par[n_theta + seq_len(n_gamma)]
      P_g <- tryCatch(
        build_P_from_gamma(tm_fit, gamma, S, K, al),
        error = function(e) NULL
      )
      if (is.null(P_g)) return(1e15)
      util <- tryCatch(
        .base_util_from_fn(ufn, theta, S, K),
        error = function(e) NULL
      )
      if (is.null(util)) return(1e15)
      bel <- tryCatch(
        bellman_operator(util, P_g, beta,
                         opts       = object$opts,
                         error_dist = edist),
        error = function(e) NULL
      )
      if (is.null(bel)) return(1e15)
      choice_ll <- sum(log(pmax(bel$ccp[cbind(s_ids, a_ids)], .Machine$double.eps)))
      P_g_dense <- lapply(P_g, as.matrix)
      trans_ll  <- .trans_loglik_vec(P_g_dense, trans_from, trans_act, trans_to)
      -(choice_ll + trans_ll)
    }

    H <- tryCatch(
      stats::optimHess(c(object$theta, object$gamma), nll_fn_joint),
      error = function(e) {
        warning("[ddcm] Hessian computation failed: ", conditionMessage(e))
        NULL
      }
    )
    if (is.null(H)) return(na_mat())
    vc <- tryCatch(
      solve(H),
      error = function(e) {
        warning("[ddcm] Information matrix is singular; standard errors unavailable.")
        NULL
      }
    )
    if (is.null(vc)) return(na_mat())
    dimnames(vc) <- list(nms, nms)
    return(vc)
  }

  # ── Standard theta-only NLL (NFXP / CCP / MSL) ───────────────────────────────
  if (is_infinite) {
    nll_fn <- function(theta) {
      util  <- .base_util_from_fn(ufn, theta, S, K)
      bel   <- bellman_operator(util, P, beta,
                                opts          = object$opts,
                                error_sep     = esep,
                                n_sim_draws   = nsdraw,
                                shock_process = shproc,
                                util_fn       = ufn,
                                theta         = theta)
      log_p <- log(pmax(bel$ccp[cbind(s_ids, a_ids)], .Machine$double.eps))
      -sum(log_p)
    }
  } else {
    tids <- object$time_ids
    if (is.null(tids)) {
      warning("[ddcm] vcov() for finite-horizon models requires time indices. ",
              "Re-fit with the current package version to enable vcov().")
      return(na_mat())
    }
    T_hor  <- object$horizon
    nll_fn <- function(theta) {
      util  <- .base_util_from_fn(ufn, theta, S, K)
      bel   <- bellman_finite(util, P, beta, T_hor)
      log_p <- vapply(seq_along(s_ids), function(i) {
        log(pmax(bel$ccp[[tids[i]]][s_ids[i], a_ids[i]], .Machine$double.eps))
      }, numeric(1L))
      -sum(log_p)
    }
  }

  H <- tryCatch(
    stats::optimHess(object$theta, nll_fn),
    error = function(e) {
      warning("[ddcm] Hessian computation failed: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(H)) return(na_mat())

  vc <- tryCatch(
    solve(H),
    error = function(e) {
      warning("[ddcm] Information matrix is singular; standard errors unavailable.")
      NULL
    }
  )
  if (is.null(vc)) return(na_mat())

  dimnames(vc) <- list(nms_theta, nms_theta)
  vc
}


# -- nobs -----------------------------------------------------------------------

#' Number of observations used in estimation
#'
#' @param object A `"ddcm"` object.
#' @param ...    Ignored.
#' @return Integer scalar -- number of agent-period observations.
#' @importFrom stats nobs
#' @export
nobs.ddcm <- function(object, ...) object$n_obs


# -- residuals -----------------------------------------------------------------

#' Generalised residuals from a fitted DDC model
#'
#' Returns the difference between observed choice indicators and predicted
#' conditional choice probabilities.
#'
#' @param object A `"ddcm"` object.
#' @param type   Character. `"response"` (default) returns the raw matrix
#'   \eqn{1[a_{it}=k] - \hat{P}(k \mid s_{it};\hat\theta)}.
#'   `"pearson"` standardises each cell by
#'   \eqn{\sqrt{\hat{P}(1-\hat{P})}}.
#' @param ...    Ignored.
#'
#' @return An \eqn{n \times K} numeric matrix.  Column names are the original
#'   action labels.
#' @importFrom stats residuals
#' @export
residuals.ddcm <- function(object, type = c("response", "pearson"), ...) {
  type  <- match.arg(type)
  probs <- predict(object, type = "prob")
  n     <- nrow(probs)
  K     <- ncol(probs)

  obs_mat <- matrix(0.0, n, K)
  for (i in seq_len(n)) obs_mat[i, object$action_ids[i]] <- 1.0

  raw <- obs_mat - probs
  colnames(raw) <- colnames(probs)
  if (type == "response") return(raw)

  denom <- sqrt(pmax(probs * (1.0 - probs), .Machine$double.eps))
  raw / denom
}


# -- plot -----------------------------------------------------------------------

#' Diagnostic plots for a fitted DDC model
#'
#' @param x      A `"ddcm"` object.
#' @param type   Character. One of `"value"`, `"policy"`, `"transitions"`.
#' @param action Integer. Which action's transition matrix to show when
#'   `type = "transitions"`.  Default `1L`.
#' @param period Integer. Which period to plot for finite-horizon models
#'   (ignored for infinite-horizon).  Default `1L`.
#' @param ...    Additional graphical parameters forwarded to the base-graphics
#'   function.
#'
#' @return Invisibly returns `x`.
#' @export
plot.ddcm <- function(x, type = c("value", "policy", "transitions"),
                     action = 1L, period = 1L, ...) {
  type        <- match.arg(type)
  is_infinite <- identical(x$horizon, "infinite")

  if (type == "value") {
    V <- if (is_infinite) x$V else x$V[, min(as.integer(period), ncol(x$V))]
    graphics::plot(
      seq_along(V), V,
      type = "b", pch = 19, col = "steelblue",
      xlab = "State index", ylab = "V(s)",
      main = "Value Function", ...
    )

  } else if (type == "policy") {
    ccp <- if (is_infinite) x$ccp else
      x$ccp[[min(as.integer(period), length(x$ccp))]]
    K   <- ncol(ccp)
    S   <- nrow(ccp)
    al  <- as.character(attr(x$P, "action_levels"))
    pal <- c("steelblue", "firebrick", "seagreen3", "darkorange",
             "mediumpurple", "saddlebrown")
    cols <- pal[seq_len(min(K, length(pal)))]
    graphics::matplot(
      seq_len(S), ccp,
      type = "b", pch = 19, lty = 1, col = cols,
      xlab = "State index", ylab = "P(a | s)",
      main = "Policy Function (Conditional Choice Probabilities)", ...
    )
    graphics::legend("topright", legend = al, col = cols,
                     lty = 1, pch = 19, bty = "n")

  } else if (type == "transitions") {
    action <- as.integer(action)
    if (action < 1L || action > length(x$P)) {
      stop_ddcm("`action` must be an integer in 1:", length(x$P), ".")
    }
    Pk <- as.matrix(x$P[[action]])
    S  <- nrow(Pk)
    al <- as.character(attr(x$P, "action_levels"))
    graphics::image(
      x    = seq_len(S), y = seq_len(S), z = t(Pk),
      zlim = c(0, max(Pk, 1e-9)),
      xlab = "From state (s)", ylab = "To state (s')",
      main = paste0("Transition Matrix - Action: ", al[action]),
      col  = grDevices::colorRampPalette(c("white", "steelblue4"))(50), ...
    )
  }

  invisible(x)
}


# -- ddcm_sim methods ------------------------------------------------------------

#' Print a `ddcm_sim` simulation result
#'
#' @param x A `"ddcm_sim"` object returned by [simulate.ddcm()].
#' @param n Number of rows to show from the underlying path table. Default `6L`.
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.ddcm_sim <- function(x, n = 6L, ...) {
  n_agents  <- attr(x, "n_agents")
  n_periods <- attr(x, "n_periods")
  algorithm <- attr(x, "algorithm")
  theta     <- attr(x, "theta")

  cat(sprintf("<ddcm_sim>  %d agent(s) x %d period(s)  [%s]\n",
              n_agents, n_periods, toupper(algorithm)))
  if (!is.null(theta)) {
    nms <- names(theta)
    if (is.null(nms)) nms <- paste0("theta[", seq_along(theta), "]")
    cat("  theta:", paste(sprintf("%s = %.4f", nms, theta),
                          collapse = ",  "), "\n")
  }
  # Show first n rows of the underlying data.table
  tmp <- x
  class(tmp) <- c("data.table", "data.frame")
  cat("\n")
  print(utils::head(tmp, n))
  invisible(x)
}

#' Summarise a `ddcm_sim` simulation result
#'
#' @param object A `"ddcm_sim"` object.
#' @param ...    Ignored.
#' @return Invisibly returns a list with `$freq` and `$mean_state`.
#' @export
summary.ddcm_sim <- function(object, ...) {
  freq <- object[, .N, by = action][, prop := N / sum(N)]
  data.table::setorderv(freq, "action")

  mean_state <- object[, .(mean_state = mean(state_id)), by = period]
  data.table::setorderv(mean_state, "period")

  cat("<ddcm_sim> Summary\n")
  cat(sprintf("  Agents   : %d\n",   attr(object, "n_agents")))
  cat(sprintf("  Periods  : %d\n",   attr(object, "n_periods")))
  cat(sprintf("  Algorithm: %s\n\n", toupper(attr(object, "algorithm"))))
  cat("Action frequencies:\n")
  print(freq)
  cat("\nMean state index by period (first 10):\n")
  print(utils::head(mean_state, 10L))
  invisible(list(freq = freq, mean_state = mean_state))
}

#' Plot a `ddcm_sim` simulation result
#'
#' Plots the mean simulated state index over time with a horizontal reference
#' line at the overall mean state.
#'
#' @param x   A `"ddcm_sim"` object.
#' @param ... Additional graphical parameters.
#' @return Invisibly returns `x`.
#' @export
plot.ddcm_sim <- function(x, ...) {
  mean_state <- x[, .(mean_state = mean(state_id)), by = period]
  data.table::setorderv(mean_state, "period")
  graphics::plot(
    mean_state$period, mean_state$mean_state,
    type = "l", lwd = 2, col = "steelblue",
    xlab = "Period", ylab = "Mean state index",
    main = "Simulated State Distribution Over Time", ...
  )
  graphics::abline(h = mean(x$state_id), col = "firebrick", lty = 2, lwd = 1.5)
  invisible(x)
}


# -- ddcm_dgp methods -----------------------------------------------------------

#' Print a structural DGP specification
#'
#' @param x   A `"ddcm_dgp"` object returned by [new_dgp()] or [solve_dgp()].
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.ddcm_dgp <- function(x, ...) {
  solved_str <- if (x$solved) "solved" else "unsolved"
  cat(sprintf("<ddcm_dgp>  [%s]  S = %d,  K = %d,  \u03b2 = %.4f\n",
              solved_str, x$n_states, x$n_actions, x$beta))
  cat(sprintf("  Error dist  : %s\n", .error_dist_type(x$error_dist)))
  cat(sprintf("  Initial dist: %s\n",
              if (is.character(x$initial_dist)) x$initial_dist else "custom"))
  if (!is.null(x$obs_design)) {
    flds <- names(x$obs_design)
    cat(sprintf("  Perturbations: %s\n", paste(flds, collapse = ", ")))
  }
  cat("  Actions     :", paste(x$action_levels, collapse = ", "), "\n")
  cat("  True theta  :\n")
  nms <- names(x$theta)
  if (is.null(nms)) nms <- paste0("theta[", seq_along(x$theta), "]")
  for (i in seq_along(x$theta)) {
    cat(sprintf("    %-20s %10.6f\n", nms[i], x$theta[i]))
  }
  if (x$solved) {
    cat(sprintf("  Bellman iter: %s  |  converged: %s\n",
                if (is.na(x$iter)) "(from fitted model)" else x$iter,
                x$converged))
    cat(sprintf("  Stationary distribution range: [%.4f, %.4f]\n",
                min(x$stationary_dist), max(x$stationary_dist)))
  }
  invisible(x)
}

#' Summarise a structural DGP specification
#'
#' @param object A `"ddcm_dgp"` object.
#' @param ...    Ignored.
#' @return Invisibly returns a list with `$policy_summary`, `$stationary_dist`.
#' @importFrom utils head
#' @export
summary.ddcm_dgp <- function(object, ...) {
  cat("<ddcm_dgp> Summary\n")
  cat(strrep("-", 50), "\n", sep = "")
  print(object)
  if (object$solved) {
    cat("\nPolicy (CCP) -- mean P(a | s) across all states:\n")
    mean_ccp <- colMeans(object$ccp)
    names(mean_ccp) <- as.character(object$action_levels)
    print(round(mean_ccp, 4))
    cat("\nTop-5 states by stationary probability:\n")
    ord <- order(object$stationary_dist, decreasing = TRUE)
    top5 <- head(ord, 5L)
    cat(sprintf("  State %d: %.4f\n", top5, object$stationary_dist[top5]),
        sep = "")
  }
  invisible(list(
    policy_summary  = if (object$solved) colMeans(object$ccp) else NULL,
    stationary_dist = object$stationary_dist
  ))
}


# -- ddcm_dgp_sim methods -------------------------------------------------------

#' Print a DGP simulation result
#'
#' @param x A `"ddcm_dgp_sim"` object returned by [simulate_dgp()].
#' @param n Number of rows to display.  Default `6L`.
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.ddcm_dgp_sim <- function(x, n = 6L, ...) {
  n_agents  <- attr(x, "n_agents")
  n_periods <- attr(x, "n_periods")
  ods       <- attr(x, "obs_design")

  perturb_str <- if (!is.null(ods) && length(ods) > 0L) {
    paste("perturbed:", paste(names(ods), collapse = ", "))
  } else {
    "clean"
  }

  cat(sprintf("<ddcm_dgp_sim>  %d agents \u00d7 %d periods  [%s]\n",
              n_agents, n_periods, perturb_str))

  theta <- attr(x, "theta")
  if (!is.null(theta)) {
    nms <- names(theta)
    if (is.null(nms)) nms <- paste0("theta[", seq_along(theta), "]")
    cat("  true theta:", paste(sprintf("%s = %.4f", nms, theta),
                               collapse = ",  "), "\n")
  }
  tmp <- x
  class(tmp) <- c("data.table", "data.frame")
  cat("\n")
  print(utils::head(tmp, n))
  invisible(x)
}


# -- ddcm_mc_study methods ------------------------------------------------------

#' Print a Monte Carlo study result
#'
#' @param x   A `"ddcm_mc_study"` object returned by [monte_carlo_study()].
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.ddcm_mc_study <- function(x, ...) {
  cat(sprintf(
    "<ddcm_mc_study>  %d reps \u00d7 %d estimators  |  %d agents, %d periods\n",
    x$n_reps, length(x$estimators), x$n_agents, x$n_periods
  ))
  cat("  Estimators:", paste(names(x$estimators), collapse = ", "), "\n")
  cat("  Parameters:", paste(unique(x$results$param), collapse = ", "), "\n")
  invisible(x)
}

#' Summarise a Monte Carlo study result
#'
#' Computes and prints bias, root-mean-squared error (RMSE), mean absolute
#' deviation (MAD), and convergence rate for every (estimator, parameter)
#' pair.
#'
#' @param object A `"ddcm_mc_study"` object.
#' @param ...    Ignored.
#' @return Invisibly returns a `data.table` with the summary statistics.
#' @importFrom stats median sd
#' @export
summary.ddcm_mc_study <- function(object, ...) {
  res <- object$results

  # Per-(estimator, param) summary
  smry <- res[, .(
    n_reps      = .N,
    conv_rate   = mean(converged, na.rm = TRUE),
    true_value  = mean(true_value, na.rm = TRUE),
    mean_est    = mean(estimate, na.rm = TRUE),
    bias        = mean(bias, na.rm = TRUE),
    rmse        = sqrt(mean(bias^2, na.rm = TRUE)),
    mad         = stats::median(abs(bias), na.rm = TRUE),
    sd_est      = stats::sd(estimate, na.rm = TRUE)
  ), by = .(estimator, param)]
  data.table::setorderv(smry, c("param", "estimator"))

  cat("\n<ddcm_mc_study> Summary\n")
  cat(strrep("-", 70), "\n", sep = "")
  cat(sprintf("  Replications : %d\n", object$n_reps))
  cat(sprintf("  Agents       : %d   Periods: %d\n",
              object$n_agents, object$n_periods))
  cat(sprintf("  Estimators   : %s\n", paste(names(object$estimators), collapse = ", ")))
  cat(strrep("-", 70), "\n", sep = "")
  cat("\nParameter recovery (bias / RMSE / MAD  |  convergence rate):\n\n")

  params <- unique(smry$param)
  for (p in params) {
    cat(sprintf("  %s  [true = %.4f]\n",
                p, smry[param == p, true_value[1L]]))
    sub <- smry[param == p]
    for (i in seq_len(nrow(sub))) {
      cat(sprintf(
        "    %-20s  bias = %+.5f  RMSE = %.5f  MAD = %.5f  conv = %.0f%%\n",
        sub$estimator[i], sub$bias[i], sub$rmse[i],
        sub$mad[i], 100 * sub$conv_rate[i]
      ))
    }
    cat("\n")
  }
  invisible(smry)
}

#' Plot Monte Carlo study results
#'
#' Produces a panel of violin/box plots showing the sampling distribution
#' of estimates from each estimator relative to the true parameter value.
#'
#' @param x   A `"ddcm_mc_study"` object.
#' @param param Character vector.  Which parameters to plot.  Default: all.
#' @param ...   Additional graphical parameters forwarded to [graphics::boxplot()].
#' @return Invisibly returns `x`.
#' @export
plot.ddcm_mc_study <- function(x, param = NULL, ...) {
  res <- x$results[converged == TRUE | !is.na(estimate)]
  if (!is.null(param)) res <- res[param %in% ..1, .SD, env = list(..1 = param)]
  params     <- unique(res$param)
  estimators <- unique(res$estimator)
  np         <- length(params)

  old_par <- graphics::par(mfrow = c(1L, np), mar = c(5, 4, 4, 1) + 0.1)
  on.exit(graphics::par(old_par))

  pal <- c("steelblue", "firebrick", "seagreen3", "darkorange",
           "mediumpurple", "saddlebrown")

  for (p in params) {
    sub   <- res[res$param == p, ]
    sub$estimator <- as.character(sub$estimator)
    tv    <- sub$true_value[1L]
    grps  <- lapply(estimators, function(e) sub$estimate[sub$estimator == e])
    names(grps) <- estimators

    cols <- pal[seq_along(estimators)]

    graphics::boxplot(
      grps,
      col    = cols,
      main   = p,
      ylab   = "Estimate",
      xaxt   = "n",
      ...
    )
    graphics::axis(1L, at = seq_along(estimators),
                   labels = estimators, las = 2L, cex.axis = 0.85)
    graphics::abline(h = tv, col = "black", lty = 2, lwd = 2)
    graphics::legend("topright",
                     legend = sprintf("true = %.4f", tv),
                     lty = 2L, bty = "n", cex = 0.8)
  }

  invisible(x)
}
