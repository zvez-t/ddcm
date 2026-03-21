# Nested Fixed Point (NFXP) estimator — Rust (1987).
#
# The NFXP algorithm solves a two-level problem:
#
#   outer: maximize the log-likelihood of observed choices over structural
#          parameters theta (via nlminb)
#   inner: for each candidate theta, solve the fixed-point Bellman equation
#          V = T(V; theta) using bellman_operator()
#
# The utility specification is supplied by the caller as a closure
# `util_fn(theta, s, a)` so the estimator is model-agnostic.
#
# When the package is compiled with Rcpp/Armadillo, the Bellman inner loop
# and the log-likelihood extraction both delegate to C++ for a substantial
# speed-up.  Pass engine = "r" to force the pure-R fallback.


#' Estimate a DDC model via the Nested Fixed Point algorithm
#'
#' @description
#' Maximises the conditional log-likelihood of observed discrete choices:
#' \deqn{\ell(\theta) = \sum_{i,t} \log P(a_{it} \mid s_{it};\,\theta)}
#' where \eqn{P(a \mid s;\,\theta)} is the logit CCP implied by solving the
#' Bellman fixed point at parameter \eqn{\theta}.
#'
#' The inner Bellman loop is solved with [bellman_operator()], which supports
#' both the pure-R reference implementation and the compiled C++ engine.
#'
#' @section Utility function convention:
#' `util_fn` must accept `(theta, S, K)` and return an **S × K** numeric
#' matrix of per-period utilities, where `S = attr(P, "n_states")` and
#' `K = attr(P, "n_actions")`.
#'
#' @param dt          A `data.frame` or `data.table` with columns
#'   `state_var` and `action_var`.
#' @param P           A `ddcm_transitions` object from [estimate_transitions()].
#' @param util_fn     A function `(theta, S, K) -> matrix(S, K)` evaluating
#'   per-period utilities at the candidate parameter vector `theta`.
#' @param theta_init  Numeric vector.  Starting values for the optimizer.
#' @param beta        Numeric scalar in [0, 1).  Discount factor.
#' @param state_var   Character scalar.  State index column.  Default
#'   `"state_id"`.
#' @param action_var  Character scalar.  Observed choice column.
#' @param lower       Numeric vector (or `-Inf`).  Lower bounds passed to
#'   [stats::nlminb()].
#' @param upper       Numeric vector (or `+Inf`).  Upper bounds.
#' @param control     Named list of control parameters forwarded to
#'   [stats::nlminb()].
#' @param bellman_tol Convergence tolerance for the inner Bellman loop.
#'   Default `1e-10`.
#' @param bellman_iter Maximum Bellman iterations.  Default `10000L`.
#' @param inner_algo Character.  Inner-loop algorithm for the Bellman operator.
#'   One of `"auto"` (heuristic selection by state-space size), `"vfi"`,
#'   `"howard"`, `"aitken"`, `"steffensen"`, `"squarem"`, `"anderson"`,
#'   `"epsilon"`, `"newton_mpi"`, `"sor"`, `"randomized"`, `"multigrid"`,
#'   or `"concave_monotone"`.  See [bellman_operator()] for details.
#' @param engine Character.  Compute engine for the Bellman loop and
#'   log-likelihood extraction: `"auto"` (default), `"cpp"`, or `"r"`.
#'   `"auto"` picks C++ when the package was compiled with Rcpp; `"r"` forces
#'   the pure-R reference path regardless.
#' @param m Integer.  Anderson-mixing window size.  Passed to
#'   [bellman_operator()] when `inner_algo = "anderson"`.  Default `5L`.
#' @param k_eval Integer.  Policy-evaluation steps per Newton-MPI sweep.
#'   Passed to [bellman_operator()] when `inner_algo = "newton_mpi"`.
#'   Default `20L`.
#' @param omega Numeric.  SOR relaxation parameter in (0, 2).  Passed to
#'   [bellman_operator()] when `inner_algo = "sor"`.  Default `1.5`.
#' @param frac Numeric.  Fraction of states updated per randomized sweep.
#'   Passed to [bellman_operator()] when `inner_algo = "randomized"`.
#'   Default `0.3`.
#' @param seed Integer.  Random seed for the randomized async sweep.  Passed
#'   to [bellman_operator()] when `inner_algo = "randomized"`.  Default `42L`.
#' @param n_coarse Integer.  Number of coarse state groups for multigrid warm
#'   start.  Passed to [bellman_operator()] when `inner_algo = "multigrid"`.
#'   Default `NULL` (auto-sized to `max(2, min(S/5, 20))`).
#' @param coarse_tol Numeric.  Coarse-grid convergence tolerance for multigrid.
#'   Passed to [bellman_operator()] when `inner_algo = "multigrid"`.
#'   Default `NULL` (auto-set to `bellman_tol * 100`).
#' @param error_dist Character scalar or object from [make_error_dist()].
#'   Controls the private-information shock distribution used when solving the
#'   Bellman fixed point and mapping value functions into CCPs. Supported
#'   values are `"ev1"` (default), `"normal"`, `"gev"`, and `"custom"`.
#'   Non-EV1 distributions bypass the EV1-specific C++ log-likelihood path.
#' @param error_sep Logical.  `TRUE` (default) assumes additive-separable
#'   utility.  `FALSE` activates the non-separable Maximum Simulated
#'   Likelihood path.
#' @param n_sim_draws Positive integer.  Number of Monte Carlo draws used by
#'   the non-separable Bellman / MSL path.
#' @param shock_process Optional shock-process specification passed to
#'   [draw_shocks()] when `error_sep = FALSE`.
#'
#' @return An S3 object of class `"ddcm_nfxp"` with elements:
#' \describe{
#'   \item{`theta`}{Named numeric vector of estimated parameters.}
#'   \item{`loglik`}{Scalar log-likelihood at the optimum.}
#'   \item{`V`}{Converged value function (length S).}
#'   \item{`ccp`}{S × K matrix of conditional choice probabilities.}
#'   \item{`bellman`}{Full output of [bellman_operator()] at the optimum.}
#'   \item{`optimizer`}{Raw [stats::nlminb()] output.}
#'   \item{`converged`}{Logical — did both the inner and outer loops converge?}
#' }
#'
#' @seealso [bellman_operator()], [ccp_solve()], [estimate_transitions()]
#' @export
nfxp_solve <- function(dt,
                        P,
                        util_fn,
                        theta_init,
                        beta,
                        state_var    = "state_id",
                        action_var,
                        lower        = -Inf,
                        upper        =  Inf,
                        control      = list(),
                        bellman_tol  = 1e-10,
                        bellman_iter = 10000L,
                        inner_algo   = c("auto", "vfi", "howard",
                                         "aitken", "steffensen", "squarem",
                                         "anderson", "epsilon", "newton_mpi",
                                         "sor", "randomized", "multigrid",
                                         "concave_monotone"),
                        engine       = c("auto", "cpp", "r"),
                        m            = 5L,
                        k_eval       = 20L,
                        omega        = 1.5,
                        frac         = 0.3,
                        seed         = 42L,
                        n_coarse     = NULL,
                        coarse_tol   = NULL,
                        error_dist   = "ev1",
                        error_sep    = TRUE,
                        n_sim_draws  = 500L,
                        shock_process = NULL) {

  dt <- check_data(dt, required = c(state_var, action_var))
  check_discount(beta)

  if (!inherits(P, "ddcm_transitions")) {
    stop_ddcm("`P` must be a ddcm_transitions object from estimate_transitions().")
  }
  if (!is.function(util_fn)) {
    stop_ddcm("`util_fn` must be a function(theta, S, K) -> matrix(S, K).")
  }
  if (!is.numeric(theta_init) || length(theta_init) < 1L) {
    stop_ddcm("`theta_init` must be a non-empty numeric vector.")
  }
  n_sim_draws <- check_positive_integer(n_sim_draws, "n_sim_draws")

  S <- attr(P, "n_states")
  K <- attr(P, "n_actions")

  # Resolve engine once so every nll() call uses the same path
  inner_algo <- match.arg(inner_algo)
  eng        <- .resolve_engine(engine)

  # Pre-convert transition matrices to plain CSC arrays once.
  # bellman_prebuilt_cpp / howard_prebuilt_cpp then skip the S4 slot parse
  # on every likelihood evaluation (can be called thousands of times).
  P_prebuilt <- .ddcm_prebuilt_transitions(P)

  # Map observed actions to 1-indexed integers aligned with P
  action_levels <- attr(P, "action_levels")
  obs_action_idx <- match(dt[[action_var]], action_levels)
  if (anyNA(obs_action_idx)) {
    stop_ddcm(
      "Some observed actions in `action_var` are not present in `P`. ",
      "Ensure `P` was estimated on the same data."
    )
  }
  obs_state_idx <- as.integer(dt[[state_var]])

  # ── Objective: negative log-likelihood ───────────────────────────────────────
  nll <- function(theta) {
    util <- tryCatch(
      .base_util_from_fn(util_fn, theta, S, K),
      error = function(e) {
        stop_ddcm("util_fn() threw an error: ", conditionMessage(e))
      }
    )
    if (!is.matrix(util) || !identical(dim(util), c(S, K))) {
      stop_ddcm(
        "util_fn() must return an S x K matrix (", S, " x ", K, ")."
      )
    }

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
      error_sep  = error_sep,
      n_sim_draws = n_sim_draws,
      shock_process = shock_process,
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

    if (isTRUE(error_sep) && eng == "cpp" && identical(.error_dist_type(error_dist), "ev1")) {
      # C++ fast-path: ddcm_loglik_cpp() operates on choice-specific values
      # directly, saving one extra softmax allocation vs. indexing ccp[]
      EV  <- bel$EV
      v   <- util + beta * EV
      return(-ddcm_loglik_cpp(v, obs_state_idx, obs_action_idx))
    }

    ccp   <- bel$ccp   # S x K  (correctly computed for any error_dist)
    log_p <- log(pmax(ccp[cbind(obs_state_idx, obs_action_idx)], .Machine$double.eps))
    -sum(log_p)
  }

  # ── Outer optimisation ────────────────────────────────────────────────────────
  # Extract 'scale' from control if the user supplied it there (nlminb takes it
  # as a separate argument).  Fall back to abs(theta_init) so all parameters are
  # optimised on their natural scale — this prevents false-convergence code 8
  # when parameters span very different orders of magnitude.
  nlminb_scale <- if (!is.null(control$scale)) control$scale else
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

  # Solve once more at the optimum to recover full Bellman output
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
    error_sep  = error_sep,
    n_sim_draws = n_sim_draws,
    shock_process = shock_process,
    util_fn    = util_fn,
    theta      = theta_hat
  )

  structure(
    list(
      theta     = theta_hat,
      loglik    = -opt$objective,
      V         = bel_hat$V,
      ccp       = bel_hat$ccp,
      bellman   = bel_hat,
      optimizer = opt,
      converged = (opt$convergence == 0L) && bel_hat$converged
    ),
    class = "ddcm_nfxp"
  )
}


# ── S3 methods ────────────────────────────────────────────────────────────────

#' @export
print.ddcm_nfxp <- function(x, ...) {
  cat("<ddcm_nfxp>\n")
  cat(sprintf("  Converged   : %s\n", x$converged))
  cat(sprintf("  Log-lik     : %.6f\n", x$loglik))
  cat(sprintf("  Parameters  : %s\n",
              paste(names(x$theta), sprintf("%.4f", x$theta),
                    sep = " = ", collapse = ",  ")))
  cat(sprintf("  Bellman iter: %d  (tol = %.2e)\n",
              x$bellman$iter, x$bellman$tol_achieved))
  invisible(x)
}

#' @export
coef.ddcm_nfxp <- function(object, ...) object$theta

#' @export
logLik.ddcm_nfxp <- function(object, ...) {
  val <- object$loglik
  attr(val, "df") <- length(object$theta)
  class(val) <- "logLik"
  val
}


# ── Joint NFXP: jointly estimated utility + transition parameters ─────────────

#' Estimate a DDC model via NFXP with jointly estimated transition parameters
#'
#' @description
#' Maximises the **joint** conditional log-likelihood:
#' \deqn{\ell(\theta, \gamma) = \sum_{i,t} \bigl[\log P(a_{it} \mid s_{it};
#'   \theta, \gamma) + \log P(s_{i,t+1} \mid s_{it}, a_{it}; \gamma)\bigr]}
#' The transition matrix \eqn{P(\cdot\mid\cdot;\gamma)} is rebuilt from the
#' parametric model at every outer-loop call so that both the choice
#' log-likelihood and the transition log-likelihood contribute to the score.
#'
#' @section Transition model:
#' The `transition_model` argument must be a `"ddcm_transition_model"` object
#' created by [new_transition_model()].  The three supported types are
#' `"ordered_logit"`, `"mnl"`, and `"custom"`.
#'
#' @param dt               data.table with state/action/(optional) id/time.
#' @param P                A `ddcm_transitions` object used for dimensions and
#'   action labels.  The actual transition probabilities used during estimation
#'   are determined by `transition_model` and `gamma_init`, not by `P`.
#' @param util_fn          Utility closure `function(theta, S, K) -> matrix(S,K)`.
#' @param theta_init       Starting values for utility parameters.
#' @param gamma_init       Starting values for transition parameters.
#' @param beta             Discount factor.
#' @param transition_model A `"ddcm_transition_model"` from
#'   [new_transition_model()].
#' @param state_var        Name of the integer state-index column.
#' @param action_var       Name of the observed-action column.
#' @param id_var           Panel unit identifier column, or `NULL`.
#' @param time_var         Integer time-period column, or `NULL`.
#' @param lower,upper      Bounds on `theta`.
#' @param lower_gamma,upper_gamma  Bounds on `gamma`.
#' @param control          `nlminb` control list.
#' @param bellman_tol      Bellman convergence tolerance.  Default `1e-10`.
#' @param bellman_iter     Maximum Bellman iterations.  Default `10000L`.
#' @param inner_algo       Inner-loop algorithm for [bellman_operator()].
#' @param engine           Compute engine (`"auto"`, `"cpp"`, or `"r"`).
#' @param m,k_eval,omega,frac,seed,n_coarse,coarse_tol
#'   Tuning arguments forwarded to [bellman_operator()].
#' @param error_dist       Private-information shock distribution.
#'
#' @return A `"ddcm_nfxp"` object.  In addition to the standard fields
#'   returned by [nfxp_solve()], the following are set:
#'   \describe{
#'     \item{`gamma`}{Estimated transition parameter vector \eqn{\hat\gamma}.}
#'     \item{`P`}{Final fitted transition matrix \eqn{P(\cdot\mid\cdot;
#'       \hat\gamma)}.}
#'     \item{`transition_model`}{The (possibly enriched) model spec.}
#'     \item{`choice_loglik`}{Choice component of the total log-likelihood.}
#'     \item{`transition_loglik`}{Transition component.}
#'     \item{`trans_from`,`trans_action_id`,`trans_to`}{Observed consecutive
#'       transition triples used in the objective.}
#'   }
#'
#' @seealso [new_transition_model()], [nfxp_solve()], [build_P_from_gamma()]
#' @export
nfxp_solve_joint <- function(dt,
                              P,
                              util_fn,
                              theta_init,
                              gamma_init,
                              beta,
                              transition_model,
                              state_var     = "state_id",
                              action_var,
                              id_var        = NULL,
                              time_var      = NULL,
                              lower         = -Inf,
                              upper         =  Inf,
                              lower_gamma   = -Inf,
                              upper_gamma   =  Inf,
                              control       = list(),
                              bellman_tol   = 1e-10,
                              bellman_iter  = 10000L,
                              inner_algo    = c("auto", "vfi", "howard",
                                                "aitken", "steffensen",
                                                "squarem", "anderson",
                                                "epsilon", "newton_mpi",
                                                "sor", "randomized",
                                                "multigrid",
                                                "concave_monotone"),
                              engine        = c("auto", "cpp", "r"),
                              m             = 5L,
                              k_eval        = 20L,
                              omega         = 1.5,
                              frac          = 0.3,
                              seed          = 42L,
                              n_coarse      = NULL,
                              coarse_tol    = NULL,
                              error_dist    = "ev1") {

  dt <- check_data(dt, required = c(state_var, action_var))
  check_discount(beta)
  check_transition_model(transition_model)

  if (!is.function(util_fn)) {
    stop_ddcm("`util_fn` must be a function(theta, S, K) -> matrix(S, K).")
  }
  if (!is.numeric(theta_init) || length(theta_init) < 1L) {
    stop_ddcm("`theta_init` must be a non-empty numeric vector.")
  }
  if (!is.numeric(gamma_init) || length(gamma_init) < 1L) {
    stop_ddcm("`gamma_init` must be a non-empty numeric vector.")
  }

  S             <- attr(P, "n_states")
  K             <- attr(P, "n_actions")
  action_levels <- attr(P, "action_levels")
  n_theta       <- length(theta_init)
  n_gamma       <- length(gamma_init)

  # Validate gamma dimension when determinable from model type
  exp_gamma <- gamma_dim(transition_model, S, K)
  if (!is.na(exp_gamma) && n_gamma != exp_gamma) {
    stop_ddcm(
      "`gamma_init` has length ", n_gamma, " but the transition model ",
      "requires ", exp_gamma, " parameters for S = ", S, ", K = ", K, "."
    )
  }

  inner_algo <- match.arg(inner_algo)

  # Precompute MNL feature tensor once (no-op for ordered_logit/custom)
  tm <- precompute_mnl_features(transition_model, S, K)

  # Pre-extract consecutive (from_state, action_id, to_state) triples once
  trans_pairs <- .extract_trans_pairs(dt, state_var, action_var,
                                      action_levels, id_var, time_var)

  # Map observed choices for the choice log-likelihood
  obs_state  <- as.integer(dt[[state_var]])
  obs_action <- match(dt[[action_var]], action_levels)
  if (anyNA(obs_action)) {
    stop_ddcm(
      "Some observed actions in `action_var` are not present in `P`. ",
      "Ensure `P` was estimated on the same data."
    )
  }

  # ── Joint negative log-likelihood ────────────────────────────────────────────
  nll_joint <- function(par) {
    theta <- par[seq_len(n_theta)]
    gamma <- par[n_theta + seq_len(n_gamma)]

    # Rebuild parametric transition matrix at current gamma
    P_g <- tryCatch(
      build_P_from_gamma(tm, gamma, S, K, action_levels),
      error = function(e) NULL
    )
    if (is.null(P_g)) return(1e15)

    # Utility at current theta
    util <- tryCatch(
      .base_util_from_fn(util_fn, theta, S, K),
      error = function(e) NULL
    )
    if (is.null(util)) return(1e15)

    # Bellman inner loop with the current parametric transitions
    bel <- tryCatch(
      bellman_operator(util, P_g, beta,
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
                       coarse_tol = coarse_tol),
      error = function(e) NULL
    )
    if (is.null(bel)) return(1e15)

    # Choice component: log P(a_it | s_it; theta, gamma)
    choice_ll <- sum(log(pmax(
      bel$ccp[cbind(obs_state, obs_action)], .Machine$double.eps
    )))

    # Transition component: log P(s_{t+1} | s_t, a_t; gamma)
    P_g_dense <- lapply(P_g, as.matrix)
    trans_ll  <- .trans_loglik_vec(P_g_dense,
                                   trans_pairs$from,
                                   trans_pairs$action_id,
                                   trans_pairs$to)

    -(choice_ll + trans_ll)
  }

  # ── Joint bounds ─────────────────────────────────────────────────────────────
  lower_theta_  <- if (length(lower)       == 1L) rep(lower,       n_theta) else lower
  upper_theta_  <- if (length(upper)       == 1L) rep(upper,       n_theta) else upper
  lower_gamma_  <- if (length(lower_gamma) == 1L) rep(lower_gamma, n_gamma) else lower_gamma
  upper_gamma_  <- if (length(upper_gamma) == 1L) rep(upper_gamma, n_gamma) else upper_gamma
  lower_joint   <- c(lower_theta_, lower_gamma_)
  upper_joint   <- c(upper_theta_, upper_gamma_)

  par_init      <- c(theta_init, gamma_init)
  nlminb_scale  <- if (!is.null(control$scale)) control$scale else
                     pmax(abs(par_init), 1e-4)
  control$scale <- NULL

  opt <- stats::nlminb(
    start     = par_init,
    objective = nll_joint,
    scale     = nlminb_scale,
    lower     = lower_joint,
    upper     = upper_joint,
    control   = control
  )

  par_hat   <- opt$par
  theta_hat <- par_hat[seq_len(n_theta)]
  gamma_hat <- par_hat[n_theta + seq_len(n_gamma)]

  if (!is.null(names(theta_init))) names(theta_hat) <- names(theta_init)
  g_nms <- gamma_names_default(tm, S, K, action_levels)
  if (is.null(g_nms) && !is.null(names(gamma_init))) g_nms <- names(gamma_init)
  if (!is.null(g_nms)) names(gamma_hat) <- g_nms

  # ── Final evaluation at the optimum ──────────────────────────────────────────
  P_hat    <- build_P_from_gamma(tm, gamma_hat, S, K, action_levels)
  util_hat <- .base_util_from_fn(util_fn, theta_hat, S, K)
  bel_hat  <- bellman_operator(util_hat, P_hat, beta,
                               tol        = bellman_tol,
                               max_iter   = bellman_iter,
                               inner_algo = inner_algo,
                               engine     = engine,
                               error_dist = error_dist,
                               m          = m,   k_eval = k_eval,
                               omega      = omega, frac = frac,
                               seed       = seed, n_coarse = n_coarse,
                               coarse_tol = coarse_tol)

  P_hat_dense   <- lapply(P_hat, as.matrix)
  trans_ll_hat  <- .trans_loglik_vec(P_hat_dense,
                                     trans_pairs$from,
                                     trans_pairs$action_id,
                                     trans_pairs$to)
  choice_ll_hat <- sum(log(pmax(
    bel_hat$ccp[cbind(obs_state, obs_action)], .Machine$double.eps
  )))

  structure(
    list(
      theta             = theta_hat,
      gamma             = gamma_hat,
      loglik            = choice_ll_hat + trans_ll_hat,
      choice_loglik     = choice_ll_hat,
      transition_loglik = trans_ll_hat,
      V                 = bel_hat$V,
      ccp               = bel_hat$ccp,
      bellman           = bel_hat,
      optimizer         = opt,
      converged         = (opt$convergence == 0L) && bel_hat$converged,
      P                 = P_hat,           # final fitted transition matrix
      transition_model  = tm,              # spec (enriched with precomputed features)
      trans_from        = trans_pairs$from,
      trans_action_id   = trans_pairs$action_id,
      trans_to          = trans_pairs$to
    ),
    class = "ddcm_nfxp"
  )
}
