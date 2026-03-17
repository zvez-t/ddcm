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
