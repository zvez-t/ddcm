# Internal helpers for the top-level ddcm() entrypoint.


# -- Formula parser -------------------------------------------------------------

#' Parse and validate a DDC formula against the data
#'
#' Extends `check_formula()` by also verifying that every variable named in the
#' formula is present in `data`.
#'
#' @param formula A formula of the form `choice ~ sv1 + sv2 | time_var`.
#' @param data    A data.table (already coerced by `check_data()`).
#' @param require_time Logical. If `TRUE`, error when the formula omits
#'   `| time_var`. Default `FALSE`.
#'
#' @return The same named list returned by `check_formula()`:
#'   `list(choice, state_vars, time_var)`.
#' @noRd
parse_ddcm_formula <- function(formula, data, require_time = FALSE) {
  parsed   <- check_formula(formula)

  if (isTRUE(require_time) && is.null(parsed$time_var)) {
    stop_ddcm(
      "A time variable is required for transition estimation. ",
      "Specify it via `| time_var` in the formula (e.g. choice ~ sv | t)."
    )
  }

  all_vars <- c(parsed$choice, parsed$state_vars)
  if (!is.null(parsed$time_var)) all_vars <- c(all_vars, parsed$time_var)

  missing <- setdiff(all_vars, names(data))
  if (length(missing) > 0L) {
    stop_ddcm(
      "Formula variables not found in `data`: ",
      paste(missing, collapse = ", "), "."
    )
  }

  parsed
}


# -- ddcm() pipeline helpers ----------------------------------------------------

.ddcm_validate_and_configure <- function(data, formula, util_fn, beta, horizon,
                                         algorithm, ccp_threshold, npl_iter,
                                         min_obs, inner_algo, engine,
                                         bellman_tol, bellman_iter,
                                         m, k_eval, omega, frac, seed,
                                         n_coarse, coarse_tol,
                                         error_dist, n_sim_draws,
                                         id_var, approx_vf, error_sep,
                                         obs_model, transition_model,
                                         gamma_init) {
  dt          <- check_data(data, required = character(0L))
  parsed      <- parse_ddcm_formula(formula, dt, require_time = TRUE)
  beta        <- check_discount(beta)
  horizon_val <- check_horizon(horizon)
  check_algorithm(algorithm)
  error_dist  <- check_error_dist(error_dist)
  n_sim_draws <- check_positive_integer(n_sim_draws, "n_sim_draws")
  ccp_threshold <- check_positive_integer(ccp_threshold, "ccp_threshold")
  npl_iter      <- check_positive_integer(npl_iter, "npl_iter")
  min_obs       <- check_positive_integer(min_obs + 1L, "min_obs") - 1L
  engine_used   <- .resolve_engine(engine)

  opts <- bellman_opts(
    tol        = bellman_tol,
    max_iter   = bellman_iter,
    inner_algo = inner_algo,
    engine     = engine,
    error_dist = error_dist,
    m          = m,
    k_eval     = k_eval,
    omega      = omega,
    frac       = frac,
    seed       = seed,
    n_coarse   = n_coarse,
    coarse_tol = coarse_tol
  )

  if (!is.null(id_var)) {
    check_data(dt, required = id_var)
  }
  if (!is.null(approx_vf)) {
    approx_vf <- check_approx_vf(approx_vf)
    if (identical(algorithm, "mpec")) {
      stop_ddcm('`approx_vf` is not supported for algorithm = "mpec".')
    }
    if (!algorithm %in% c("auto", "nfxp", "ccp", "smm", "gmm", "msl")) {
      stop_ddcm(
        '`approx_vf` is not supported for algorithm = "', algorithm, '". ',
        'Supported: "nfxp", "ccp", "smm", "gmm", "msl".'
      )
    }
  }

  if (!isTRUE(error_sep) && identical(algorithm, "ccp")) {
    stop_ddcm(
      '`algorithm = "ccp"` is not available when `error_sep = FALSE`. ',
      'Use `algorithm = "msl"` or `"nfxp"` instead.'
    )
  }
  if (identical(algorithm, "msl") && isTRUE(error_sep)) {
    error_sep <- FALSE
  }
  if (!isTRUE(error_sep) && !identical(horizon_val, "infinite")) {
    stop_ddcm(
      "Non-separable / MSL estimation is currently implemented for infinite-horizon models only."
    )
  }

  if (!is.null(obs_model)) {
    check_hmm_obs(obs_model)
    if (!identical(horizon_val, "infinite")) {
      stop_ddcm(
        "HMM filtering (`obs_model`) is currently supported for ",
        "infinite-horizon models only."
      )
    }
    if (!algorithm %in% c("auto", "nfxp")) {
      stop_ddcm(
        '`obs_model` requires algorithm = "nfxp" or "auto".'
      )
    }
  }

  if (!is.null(transition_model)) {
    check_transition_model(transition_model)
    if (is.null(gamma_init)) {
      stop_ddcm(
        "`gamma_init` is required when `transition_model` is specified. ",
        "Pass a numeric vector of starting values for the transition parameters."
      )
    }
    if (!is.numeric(gamma_init) || length(gamma_init) < 1L) {
      stop_ddcm("`gamma_init` must be a non-empty numeric vector.")
    }
    if (!identical(horizon_val, "infinite")) {
      stop_ddcm(
        "Joint transition estimation is only supported for infinite-horizon models."
      )
    }
    if (!algorithm %in% c("auto", "nfxp")) {
      stop_ddcm(
        "Joint transition estimation requires `algorithm = \"nfxp\"` or `\"auto\"`."
      )
    }
    if (!is.null(obs_model)) {
      stop_ddcm(
        "`transition_model` and `obs_model` (HMM) cannot be used simultaneously."
      )
    }
  }

  check_util_spec(util_fn)

  list(
    dt            = dt,
    parsed        = parsed,
    beta          = beta,
    horizon_val   = horizon_val,
    ccp_threshold = ccp_threshold,
    npl_iter      = npl_iter,
    min_obs       = min_obs,
    inner_algo    = inner_algo,
    engine        = engine,
    engine_used   = engine_used,
    opts          = opts,
    error_dist    = error_dist,
    n_sim_draws   = n_sim_draws,
    approx_vf     = approx_vf,
    error_sep     = error_sep
  )
}


.ddcm_prepare_problem <- function(dt, parsed, breaks, min_obs, id_var,
                                  util_fn, theta_names) {
  choice_var <- parsed$choice
  state_vars <- parsed$state_vars
  time_var   <- parsed$time_var

  if (!is.null(breaks)) {
    if (!is.list(breaks) || is.null(names(breaks))) {
      stop_ddcm("`breaks` must be a named list (e.g. list(mileage = 10)).")
    }
    disc_vars    <- names(breaks)
    unknown_vars <- setdiff(disc_vars, names(dt))
    if (length(unknown_vars) > 0L) {
      stop_ddcm(
        "Variables in `breaks` not found in `data`: ",
        paste(unknown_vars, collapse = ", "), "."
      )
    }

    breaks_resolved <- breaks
    for (.col in disc_vars) {
      .brk <- breaks[[.col]]
      if (is.numeric(.brk) && length(.brk) == 1L &&
          !is.na(.brk) && .brk == round(.brk) && .brk >= 2L) {
        .n  <- as.integer(.brk)
        breaks_resolved[[.col]] <- unique(
          stats::quantile(dt[[.col]], probs = seq(0, 1, length.out = .n + 1L),
                          na.rm = TRUE)
        )
      }
    }
    breaks <- breaks_resolved

    dt <- discretize(dt, cols = disc_vars, breaks = breaks)

    disc_in_state <- intersect(disc_vars, state_vars)
    state_vars    <- c(
      setdiff(state_vars, disc_in_state),
      paste0(disc_in_state, "_bin")
    )
    parsed$state_vars <- state_vars
  }

  ss       <- build_state_space(dt, state_vars = state_vars, min_obs = min_obs)
  dt       <- ss$data
  n_states <- ss$n_states

  P <- estimate_transitions(
    dt         = dt,
    state_var  = "state_id",
    action_var = choice_var,
    id_var     = id_var,
    time_var   = time_var,
    n_states   = n_states
  )

  n_actions     <- attr(P, "n_actions")
  action_levels <- attr(P, "action_levels")
  util_fn       <- make_util_fn(util_fn, ss, theta_names, action_levels)

  list(
    dt            = dt,
    parsed        = parsed,
    breaks        = breaks,
    ss            = ss,
    P             = P,
    util_fn       = util_fn,
    n_states      = n_states,
    n_actions     = n_actions,
    action_levels = action_levels,
    choice_var    = choice_var,
    time_var      = time_var
  )
}


.ddcm_resolve_algorithm <- function(n_states, n_actions, algorithm,
                                    ccp_threshold, error_sep, horizon_val) {
  algorithm_used <- ddcm_dispatch(n_states, n_actions, algorithm, ccp_threshold)
  if (!isTRUE(error_sep) && identical(algorithm_used, "nfxp")) {
    algorithm_used <- "msl"
  }

  if (algorithm_used == "mpec" && !identical(horizon_val, "infinite")) {
    stop_ddcm(
      'algorithm = "mpec" is only supported for infinite-horizon models. ',
      'Set horizon = "infinite" or use algorithm = "nfxp".'
    )
  }

  if (algorithm_used %in% c("smm", "gmm") && !identical(horizon_val, "infinite")) {
    stop_ddcm(
      'algorithm = "', algorithm_used, '" is only supported for infinite-horizon models. ',
      'Set horizon = "infinite" or use algorithm = "nfxp".'
    )
  }

  auto_message <- if (algorithm == "auto") {
    sprintf(
      "[ddcm] %d states x %d actions -- selected %s estimator.",
      n_states, n_actions, toupper(algorithm_used)
    )
  } else {
    NULL
  }

  list(algorithm_used = algorithm_used, auto_message = auto_message)
}


.ddcm_state_features <- function(ss) {
  state_feat_cols <- setdiff(names(ss$states), c("state_id", "n_obs"))
  if (length(state_feat_cols) > 0L) {
    as.data.frame(ss$states[, state_feat_cols, with = FALSE])
  } else {
    data.frame(state_id = seq_len(ss$n_states))
  }
}


.ddcm_solve <- function(horizon_val, ss, dt, P, util_fn, theta_init, beta,
                        algorithm_used, choice_var, npl_iter, lower, upper,
                        control, opts, V_init, mpec_tol, mpec_iter,
                        constraint_tol, grad_h, moments_fn, n_sim_smm,
                        weight_matrix, smm_seed, error_sep, n_sim_draws,
                        shock_process, obs_model, hmm_init_dist, id_var,
                        time_var, transition_model, gamma_init, lower_gamma,
                        upper_gamma, approx_vf, engine, error_dist) {
  if (identical(horizon_val, "infinite")) {
    fit <- do.call(ddcm_solve_infinite, list(
      dt               = dt,
      P                = P,
      util_fn          = util_fn,
      theta_init       = theta_init,
      beta             = beta,
      algorithm        = algorithm_used,
      state_var        = "state_id",
      action_var       = choice_var,
      npl_iter         = npl_iter,
      lower            = lower,
      upper            = upper,
      control          = control,
      opts             = opts,
      V_init           = V_init,
      mpec_tol         = mpec_tol,
      mpec_iter        = mpec_iter,
      constraint_tol   = constraint_tol,
      grad_h           = grad_h,
      moments_fn       = moments_fn,
      n_sim_smm        = n_sim_smm,
      weight_matrix    = weight_matrix,
      smm_seed         = smm_seed,
      error_sep        = error_sep,
      n_sim_draws      = n_sim_draws,
      shock_process    = shock_process,
      obs_model        = obs_model,
      hmm_init_dist    = hmm_init_dist,
      id_var           = id_var,
      time_var         = time_var,
      transition_model = transition_model,
      gamma_init       = gamma_init,
      lower_gamma      = lower_gamma,
      upper_gamma      = upper_gamma,
      approx_vf        = approx_vf,
      state_features   = .ddcm_state_features(ss)
    ))
  } else {
    fit <- do.call(ddcm_solve_finite, list(
      dt         = dt,
      P          = P,
      util_fn    = util_fn,
      theta_init = theta_init,
      beta       = beta,
      T          = horizon_val,
      state_var  = "state_id",
      action_var = choice_var,
      time_var   = time_var,
      lower      = lower,
      upper      = upper,
      control    = control,
      engine     = engine,
      error_dist = error_dist
    ))
    algorithm_used <- "nfxp_finite"
  }

  list(fit = fit, algorithm_used = algorithm_used)
}


.ddcm_time_index_info <- function(dt, time_var, horizon_val) {
  time_ids <- if (!is.null(time_var) && !identical(horizon_val, "infinite")) {
    t_raw <- as.integer(dt[[time_var]])
    t_min <- min(t_raw, na.rm = TRUE)
    pmin(t_raw - t_min + 1L, horizon_val)
  } else {
    NULL
  }

  list(
    time_ids = time_ids,
    time_origin = if (!is.null(time_ids)) {
      min(as.integer(dt[[time_var]]), na.rm = TRUE)
    } else {
      NULL
    }
  )
}


# -- S3 constructor -------------------------------------------------------------

#' Construct a \code{"ddcm"} S3 object
#'
#' Low-level constructor.  Prefer [ddcm()] for interactive use.
#'
#' @param call,formula,formula_parsed,beta,algorithm,horizon
#'   Metadata fields -- see [ddcm()] for descriptions.
#' @param theta,loglik,converged Estimation results.
#' @param V Value function (`numeric` vector for infinite horizon, `S x T`
#'   matrix for finite horizon).
#' @param ccp Conditional choice probabilities (`S x K` matrix for infinite
#'   horizon, list of T `S x K` matrices for finite horizon).
#' @param P A `ddcm_transitions` object.
#' @param state_space List returned by [build_state_space()].
#' @param breaks The `breaks` argument that was passed to [ddcm()].
#' @param n_obs Integer. Number of observations in the estimation data.
#' @param state_ids,action_ids Integer vectors of in-sample state and action
#'   indices.
#' @param time_ids Integer vector of in-sample finite-horizon period indices,
#'   or `NULL` for infinite-horizon models.
#' @param time_origin Integer scalar giving the minimum observed calendar time
#'   used to map future data onto finite-horizon period indices.
#' @param util_fn The utility function closure.
#' @param inner The raw solver output (`ddcm_nfxp`, `ddcm_ccp`, or a plain
#'   list for finite-horizon).
#' @param error_sep,n_sim_draws,shock_process Extension-5 settings controlling
#'   non-separable errors and the latent shock process.
#'
#' @return An object of class `"ddcm"`.
#' @noRd
new_ddcm <- function(call, formula, formula_parsed, beta, algorithm, horizon,
                     theta, loglik, converged, V, ccp, P, state_space,
                     breaks, n_obs, state_ids, action_ids, util_fn, inner,
                     time_ids    = NULL,
                     time_origin = NULL,
                     engine      = "auto",
                     engine_used = NULL,
                     inner_algo  = "vfi",
                     opts         = bellman_opts(),
                     error_dist   = "ev1",
                     error_sep    = TRUE,
                     n_sim_draws  = 500L,
                     shock_process = NULL,
                     obs_model     = NULL,
                     hmm_init_dist = "uniform",
                     belief_states = NULL,
                     gamma         = NULL,
                     transition_model = NULL) {
  out <- structure(
    list(
      call           = call,
      formula        = formula,
      formula_parsed = formula_parsed,
      beta           = beta,
      algorithm      = algorithm,
      horizon        = horizon,
      theta          = theta,
      loglik         = loglik,
      converged      = converged,
      V              = V,
      ccp            = ccp,
      P              = P,
      state_space    = state_space,
      breaks         = breaks,
      n_obs          = n_obs,
      state_ids      = state_ids,
      action_ids     = action_ids,
      util_fn        = util_fn,
      inner          = inner,
      engine         = engine,
      engine_used    = engine_used,
      inner_algo     = inner_algo,
      opts           = opts,
      time_ids       = time_ids,
      time_origin    = time_origin,
      error_dist     = error_dist,
      error_sep      = error_sep,
      n_sim_draws    = n_sim_draws,
      shock_process  = shock_process,
      obs_model      = obs_model,
      hmm_init_dist  = hmm_init_dist,
      belief_states  = belief_states,
      gamma          = gamma,
      transition_model = transition_model
    ),
    class = "ddcm"
  )
  .validate_ddcm_fit(out)
  out
}