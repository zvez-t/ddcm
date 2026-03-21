# Smart algorithm selection and solver dispatching.
# These internal functions measure the state space dimensions and route
# execution to either NFXP or CCP.  They are called by ddcm() and should not
# be invoked directly by users.


# ── Algorithm selection heuristic ─────────────────────────────────────────────

#' Select the estimation algorithm based on state space characteristics
#'
#' When `algorithm = "auto"`, compares `n_states` against `ccp_threshold`
#' and returns `"nfxp"` for small state spaces and `"ccp"` for large ones.
#'
#' @param n_states      Integer. Number of discrete states S.
#' @param n_actions     Integer. Number of discrete actions K.
#' @param algorithm     Character. One of `"auto"`, `"nfxp"`, `"ccp"`,
#'   `"mpec"`, `"smm"`, `"gmm"`, or `"msl"`.  Explicit choices are returned
#'   unchanged. `"auto"` routes to `"nfxp"` or `"ccp"` based on state-space
#'   cardinality; it does **not** automatically select MPEC, SMM, GMM, or MSL.
#' @param ccp_threshold Integer. States above this threshold use CCP when
#'   `algorithm = "auto"`.
#'
#' @return Character scalar — `"nfxp"`, `"ccp"`, `"mpec"`, `"smm"`, `"gmm"`,
#'   or `"msl"`.
#' @keywords internal
ddcm_dispatch <- function(n_states, n_actions, algorithm,
                          ccp_threshold = 500L) {
  algorithm <- check_algorithm(algorithm)

  if (algorithm != "auto") return(algorithm)

  # Auto: NFXP inner loop is O(S * K * iter), CCP avoids it.
  # MPEC is never selected automatically — specify it explicitly.
  if (n_states <= ccp_threshold) "nfxp" else "ccp"
}


# ── Infinite-horizon dispatcher ────────────────────────────────────────────────

#' Route to the appropriate infinite-horizon solver
#'
#' Wraps [nfxp_solve()] and [ccp_solve()] behind a common interface so that
#' [ddcm()] only needs to know which algorithm to use.
#'
#' @param dt           data.table with state_var and action_var columns.
#' @param P            ddcm_transitions object.
#' @param util_fn      Utility closure `function(theta, S, K)`.
#' @param theta_init   Numeric vector of starting values.
#' @param beta         Discount factor.
#' @param algorithm    Character, `"nfxp"` or `"ccp"`.
#' @param state_var    Name of the state-id column in `dt`.
#' @param action_var   Name of the action column in `dt`.
#' @param npl_iter     NPL iterations (CCP only).
#' @param lower,upper  Parameter bounds.
#' @param control      `nlminb` control list.
#' @param bellman_tol  VFI convergence tolerance (NFXP only).
#' @param bellman_iter Maximum VFI iterations (NFXP only).
#' @param inner_algo   Inner-loop algorithm.  One of `"auto"`, `"vfi"`,
#'   `"howard"`, `"aitken"`, `"steffensen"`, `"squarem"`, `"anderson"`,
#'   `"epsilon"`, `"newton_mpi"`, `"sor"`, `"randomized"`, `"multigrid"`,
#'   or `"concave_monotone"`.  Ignored for MPEC, SMM, and GMM.
#' @param engine       Compute engine, `"auto"`, `"cpp"`, or `"r"`.
#' @param V_init       Optional numeric vector (length S).  MPEC warm-start
#'   value function.  Default `NULL` (auto from Bellman at `theta_init`).
#' @param mpec_tol     SLSQP convergence tolerance for MPEC.  Default `1e-6`.
#' @param mpec_iter    Max SLSQP iterations for MPEC.  Default `2000L`.
#' @param constraint_tol Max allowed Bellman residual norm at the MPEC
#'   solution.  Default `1e-6`.
#' @param grad_h       Finite-difference step for MPEC theta gradients.
#'   Default `1e-6`.
#' @param moments_fn   Optional function `function(dt, P)` for custom moment
#'   conditions.  `NULL` (default) uses joint state-action frequencies.
#'   Passed to [smm_solve()] and [gmm_solve()].
#' @param n_sim_smm    Integer.  Agents simulated per SMM evaluation.
#'   Default `200L`.
#' @param weight_matrix Optional SMM/GMM weight matrix.  Default `NULL`
#'   (identity).  Use [hac_weight()] for the efficient weight.
#' @param smm_seed     Integer random seed for SMM forward simulation.
#'   Default `42L`.
#' @param error_sep    Logical.  `FALSE` activates the non-separable / MSL
#'   Bellman path.
#' @param n_sim_draws  Positive integer.  Simulation draws used by MSL.
#' @param shock_process Optional shock-process specification used by the
#'   non-separable path.
#'
#' @return A `ddcm_nfxp`, `ddcm_ccp`, `ddcm_mpec`, `ddcm_smm`, or
#'   `ddcm_gmm` object.
#' @keywords internal
ddcm_solve_infinite <- function(dt, P, util_fn, theta_init, beta,
                                algorithm, state_var, action_var,
                                npl_iter, lower, upper, control,
                                bellman_tol, bellman_iter,
                                inner_algo      = "vfi",
                                engine          = "auto",
                                m               = 5L,
                                k_eval          = 20L,
                                omega           = 1.5,
                                frac            = 0.3,
                                seed            = 42L,
                                n_coarse        = NULL,
                                coarse_tol      = NULL,
                                V_init          = NULL,
                                mpec_tol        = 1e-6,
                                mpec_iter       = 2000L,
                                constraint_tol  = 1e-6,
                                grad_h          = 1e-6,
                                moments_fn      = NULL,
                                n_sim_smm       = 200L,
                                weight_matrix   = NULL,
                                smm_seed        = 42L,
                                error_dist      = "ev1",
                                error_sep       = TRUE,
                                n_sim_draws     = 500L,
                                shock_process   = NULL,
                                obs_model       = NULL,
                                hmm_init_dist   = "uniform",
                                id_var          = NULL,
                                time_var        = NULL,
                                transition_model = NULL,
                                gamma_init      = NULL,
                                lower_gamma     = -Inf,
                                upper_gamma     =  Inf) {
  if (algorithm %in% c("nfxp", "msl")) {
    # Joint transition path: when transition_model is specified, jointly
    # estimate utility and transition parameters.
    if (!is.null(transition_model) && algorithm == "nfxp") {
      return(do.call(nfxp_solve_joint, list(
        dt               = dt,
        P                = P,
        util_fn          = util_fn,
        theta_init       = theta_init,
        gamma_init       = gamma_init,
        beta             = beta,
        transition_model = transition_model,
        state_var        = state_var,
        action_var       = action_var,
        id_var           = id_var,
        time_var         = time_var,
        lower            = lower,
        upper            = upper,
        lower_gamma      = lower_gamma,
        upper_gamma      = upper_gamma,
        control          = control,
        bellman_tol      = bellman_tol,
        bellman_iter     = bellman_iter,
        inner_algo       = inner_algo,
        engine           = engine,
        error_dist       = error_dist,
        m                = m,
        k_eval           = k_eval,
        omega            = omega,
        frac             = frac,
        seed             = seed,
        n_coarse         = n_coarse,
        coarse_tol       = coarse_tol
      )))
    }

    # HMM path: when obs_model is specified, use HMM forward-algorithm
    # likelihood instead of the standard CCP log-likelihood.
    if (!is.null(obs_model) && algorithm == "nfxp") {
      return(do.call(nfxp_solve_hmm, list(
        dt            = dt,
        P             = P,
        util_fn       = util_fn,
        theta_init    = theta_init,
        beta          = beta,
        state_var     = state_var,
        action_var    = action_var,
        obs_model     = obs_model,
        id_var        = id_var,
        time_var      = time_var,
        hmm_init_dist = hmm_init_dist,
        lower         = lower,
        upper         = upper,
        control       = control,
        bellman_tol   = bellman_tol,
        bellman_iter  = bellman_iter,
        inner_algo    = inner_algo,
        engine        = engine,
        error_dist    = error_dist,
        m             = m,
        k_eval        = k_eval,
        omega         = omega,
        frac          = frac,
        seed          = seed,
        n_coarse      = n_coarse,
        coarse_tol    = coarse_tol
      )))
    }
    do.call(nfxp_solve, list(
      dt           = dt,
      P            = P,
      util_fn      = util_fn,
      theta_init   = theta_init,
      beta         = beta,
      state_var    = state_var,
      action_var   = action_var,
      lower        = lower,
      upper        = upper,
      control      = control,
      bellman_tol  = bellman_tol,
      bellman_iter = bellman_iter,
      inner_algo   = inner_algo,
      engine       = engine,
      m            = m,
      k_eval       = k_eval,
      omega        = omega,
      frac         = frac,
      seed         = seed,
      n_coarse     = n_coarse,
      coarse_tol   = coarse_tol,
      error_dist   = error_dist,
      error_sep    = if (algorithm == "msl") FALSE else error_sep,
      n_sim_draws  = n_sim_draws,
      shock_process = shock_process
    ))
  } else if (algorithm == "mpec") {
    mpec_solve(
      dt             = dt,
      P              = P,
      util_fn        = util_fn,
      theta_init     = theta_init,
      beta           = beta,
      state_var      = state_var,
      action_var     = action_var,
      lower          = lower,
      upper          = upper,
      V_init         = V_init,
      mpec_tol       = mpec_tol,
      mpec_iter      = mpec_iter,
      constraint_tol = constraint_tol,
      engine         = engine,
      grad_h         = grad_h
    )
  } else if (algorithm == "smm") {
    do.call(smm_solve, list(
      dt            = dt,
      P             = P,
      util_fn       = util_fn,
      theta_init    = theta_init,
      beta          = beta,
      state_var     = state_var,
      action_var    = action_var,
      moments_fn    = moments_fn,
      n_sim_smm     = n_sim_smm,
      weight_matrix = weight_matrix,
      smm_seed      = smm_seed,
      lower         = lower,
      upper         = upper,
      control       = control,
      bellman_tol   = bellman_tol,
      bellman_iter  = bellman_iter,
      inner_algo    = inner_algo,
      engine        = engine,
      error_dist    = error_dist,
      error_sep     = error_sep,
      n_sim_draws   = n_sim_draws,
      shock_process = shock_process
    ))
  } else if (algorithm == "gmm") {
    do.call(gmm_solve, list(
      dt            = dt,
      P             = P,
      util_fn       = util_fn,
      theta_init    = theta_init,
      beta          = beta,
      state_var     = state_var,
      action_var    = action_var,
      moments_fn    = moments_fn,
      n_sim_smm     = n_sim_smm,
      weight_matrix = weight_matrix,
      smm_seed      = smm_seed,
      lower         = lower,
      upper         = upper,
      control       = control,
      bellman_tol   = bellman_tol,
      bellman_iter  = bellman_iter,
      inner_algo    = inner_algo,
      engine        = engine,
      error_dist    = error_dist,
      error_sep     = error_sep,
      n_sim_draws   = n_sim_draws,
      shock_process = shock_process
    ))
  } else {
    do.call(ccp_solve, list(
      dt         = dt,
      P          = P,
      util_fn    = util_fn,
      theta_init = theta_init,
      beta       = beta,
      state_var  = state_var,
      action_var = action_var,
      npl_iter   = npl_iter,
      lower      = lower,
      upper      = upper,
      control    = control,
      engine     = engine,
      error_dist = error_dist
    ))
  }
}


# ── Finite-horizon solver ──────────────────────────────────────────────────────

#' Finite-horizon DDC estimator via backward induction + MLE
#'
#' Uses [bellman_finite()] as the inner solver inside a negative
#' log-likelihood minimisation.  The outer optimiser is [stats::nlminb()].
#' Choice-specific value functions and CCPs vary across periods.
#'
#' @param dt         data.table with `state_var`, `action_var`, and
#'   `time_var` columns.
#' @param P          A `ddcm_transitions` object.
#' @param util_fn    Utility closure `function(theta, S, K)` returning an
#'   \eqn{S \times K} matrix of flow utilities.
#' @param theta_init Numeric starting values.
#' @param beta       Discount factor.
#' @param T          Integer horizon length (number of periods).
#' @param state_var  Name of the state-id column.
#' @param action_var Name of the choice column.
#' @param time_var   Name of the time/period column.
#' @param lower,upper Parameter bounds for `nlminb`.
#' @param control    `nlminb` control list.
#' @param engine     Compute engine, `"auto"`, `"cpp"`, or `"r"`.
#'
#' @return A list with elements:
#'   \describe{
#'     \item{`theta`}{Estimated parameter vector.}
#'     \item{`loglik`}{Maximised log-likelihood.}
#'     \item{`V`}{S x T value function matrix.}
#'     \item{`ccp`}{List of T S x K CCP matrices.}
#'     \item{`optimizer`}{Raw `nlminb` output.}
#'     \item{`converged`}{Logical convergence flag.}
#'   }
#' @keywords internal
ddcm_solve_finite <- function(dt, P, util_fn, theta_init, beta, T,
                              state_var, action_var, time_var,
                              lower, upper, control,
                              engine     = "auto",
                              error_dist = "ev1") {
  S             <- attr(P, "n_states")
  K             <- attr(P, "n_actions")
  action_levels <- attr(P, "action_levels")

  obs_state  <- as.integer(dt[[state_var]])
  obs_action <- match(
    as.character(dt[[action_var]]),
    as.character(action_levels)
  )
  obs_time   <- as.integer(dt[[time_var]])

  # Map calendar time to 1..T indices; clip any overflow at the horizon
  t_min     <- min(obs_time, na.rm = TRUE)
  obs_t_idx <- pmin(obs_time - t_min + 1L, T)

  nll <- function(theta) {
    util <- .base_util_from_fn(util_fn, theta, S, K)
    bel  <- bellman_finite(util, P, beta, T, engine = engine,
                           error_dist = error_dist)

    log_p <- numeric(nrow(dt))
    for (i in seq_along(log_p)) {
      p_ia      <- bel$ccp[[obs_t_idx[i]]][obs_state[i], obs_action[i]]
      log_p[i]  <- log(max(p_ia, .Machine$double.eps))
    }
    -sum(log_p)
  }

  nlminb_scale  <- if (!is.null(control$scale)) control$scale else
                     pmax(abs(theta_init), 1e-4)
  control$scale <- NULL

  opt <- stats::nlminb(
    start     = theta_init,
    objective = nll,
    scale     = nlminb_scale,
    lower     = lower,
    upper     = upper,
    control   = control
  )

  theta_hat <- opt$par
  if (!is.null(names(theta_init))) names(theta_hat) <- names(theta_init)

  util_hat <- .base_util_from_fn(util_fn, theta_hat, S, K)
  bel_hat  <- bellman_finite(util_hat, P, beta, T, engine = engine,
                             error_dist = error_dist)

  list(
    theta     = theta_hat,
    loglik    = -opt$objective,
    V         = bel_hat$V,       # S x T matrix
    ccp       = bel_hat$ccp,     # list of T S x K matrices
    optimizer = opt,
    converged = (opt$convergence == 0L)
  )
}
