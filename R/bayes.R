# Full Bayesian Estimation
#
# Two methods are provided behind a single `ddcm_bayes()` entry point:
#
#   method = "ijc"  (default)
#     Imai, Jain & Ching (2009, Econometrica) Gibbs/MH sampler.
#     At each MCMC step, V is updated by ONE application of the Bellman
#     operator (not iterated to convergence); theta is drawn via
#     Metropolis-Hastings treating the current V as fixed.
#     Works with any util_fn closure.  No optional dependencies.
#
#   method = "hmc"
#     Hamiltonian Monte Carlo via Stan (rstan).
#     Bellman fixed point embedded inside each Stan leapfrog step via
#     500 Bellman iterations in the transformed parameters block.
#     Requires formula-style util_fn and Suggests: rstan.
#
# Shared infrastructure:
#   make_prior()           -- prior specification constructor
#   .ijc_logprior()        -- prior log-density evaluation
#   .bayes_obs_indices()   -- extract obs_s, obs_a from dt
#   as.ddcm.ddcm_bayes()   -- convert posterior mean to ddcm object
#
# Bellman calls always use bellman_opts() (R0a) and .solve_model() /
# bellman_operator() (R0b) — no ad-hoc Bellman code.


# ── make_prior ────────────────────────────────────────────────────────────────

#' Specify a prior distribution for a DDC utility parameter
#'
#' Constructs a prior specification for one scalar parameter that is consumed
#' by [ddcm_bayes()].  Pass a list of `make_prior()` calls as the `prior`
#' argument to set per-parameter priors.  Parameters without an explicit prior
#' receive a weakly-informative `Normal(0, 10)` default.
#'
#' @param param Character scalar.  Name of the parameter as it appears in
#'   `names(theta_init)`.
#' @param dist  Character scalar.  One of `"normal"`, `"student_t"`,
#'   `"cauchy"`, `"uniform"`, or `"flat"`.
#' @param ...   Distribution hyperparameters passed by name:
#'   \describe{
#'     \item{`mean`, `sd`}{For `"normal"` (defaults: 0, 10).}
#'     \item{`df`, `location`, `scale`}{For `"student_t"` (defaults: 3, 0, 2.5).}
#'     \item{`location`, `scale`}{For `"cauchy"` (defaults: 0, 2.5).}
#'     \item{`lower`, `upper`}{For `"uniform"`; both bounds must be finite.}
#'     \item{none}{For `"flat"`; contributes no prior density term.}
#'   }
#'
#' @return A list of class `"ddcm_prior"`.
#'
#' @examples
#' make_prior("cost", "normal", mean = 0, sd = 5)
#' make_prior("RC",   "student_t", df = 3, location = -9, scale = 2)
#'
#' @seealso [ddcm_bayes()]
#' @export
make_prior <- function(param, dist = "normal", ...) {
  valid_dists <- c("normal", "student_t", "cauchy", "uniform", "flat")
  if (!is.character(param) || length(param) != 1L || nchar(param) == 0L) {
    stop_ddcm("`param` must be a non-empty character scalar.")
  }
  dist <- tryCatch(
    match.arg(dist, valid_dists),
    error = function(e) {
      stop_ddcm(
        '`dist` must be one of: ',
        paste(paste0('"', valid_dists, '"'), collapse = ", "),
        '. Got: "', dist, '".'
      )
    }
  )
  hyper <- list(...)

  # Fill defaults
  hyper <- switch(dist,
    normal    = utils::modifyList(list(mean = 0, sd = 10),   hyper),
    student_t = utils::modifyList(list(df = 3, location = 0, scale = 2.5), hyper),
    cauchy    = utils::modifyList(list(location = 0, scale = 2.5), hyper),
    uniform   = utils::modifyList(list(lower = NA_real_, upper = NA_real_), hyper),
    flat      = list()
  )

  # Basic hyper validation
  if (dist == "normal" && hyper$sd <= 0)
    stop_ddcm("`sd` must be positive for a normal prior.")
  if (dist %in% c("student_t", "cauchy") && hyper$scale <= 0)
    stop_ddcm("`scale` must be positive for a ", dist, " prior.")
  if (dist == "student_t" && hyper$df <= 0)
    stop_ddcm("`df` must be positive for a student_t prior.")
  if (dist == "uniform") {
    if (!is.numeric(hyper$lower) || length(hyper$lower) != 1L ||
        !is.numeric(hyper$upper) || length(hyper$upper) != 1L ||
        !is.finite(hyper$lower) || !is.finite(hyper$upper)) {
      stop_ddcm(
        "`lower` and `upper` must be finite numeric scalars for a uniform prior. ",
        "Use `dist = \"flat\"` for an improper flat prior."
      )
    }
    if (hyper$lower >= hyper$upper) {
      stop_ddcm("`lower` must be strictly less than `upper` for a uniform prior.")
    }
  }

  structure(list(param = param, dist = dist, hyper = hyper),
            class = "ddcm_prior")
}

#' @export
print.ddcm_prior <- function(x, ...) {
  h <- x$hyper
  hp_str <- paste(names(h), unlist(h), sep = " = ", collapse = ", ")
  cat(sprintf("<ddcm_prior> %s ~ %s(%s)\n", x$param, x$dist, hp_str))
  invisible(x)
}


# ── ddcm_bayes ────────────────────────────────────────────────────────────────

#' Bayesian estimation of a dynamic discrete choice model
#'
#' @description
#' Draws from the posterior distribution
#' \eqn{p(\theta \mid \text{data}) \propto p(\text{data} \mid \theta)\,p(\theta)}
#' using one of two methods:
#'
#' \describe{
#'   \item{`"ijc"` (default)}{
#'     The Gibbs / Metropolis-Hastings algorithm of Imai, Jain & Ching (2009,
#'     *Econometrica*).  At each MCMC step, the value function \eqn{V} is
#'     advanced by **one** Bellman iteration (not iterated to convergence), then
#'     \eqn{\theta} is drawn via random-walk MH treating the current \eqn{V} as
#'     fixed.  The joint chain \eqn{(\theta^{(m)}, V^{(m)})} is ergodic with
#'     invariant distribution \eqn{p(\theta, V \mid \text{data})}.  Requires no
#'     optional dependencies and works with any `util_fn` specification.
#'   }
#'   \item{`"hmc"`}{
#'     Hamiltonian Monte Carlo via Stan (\pkg{rstan}).  The Bellman fixed point
#'     is embedded inside each Stan leapfrog step, with the iteration budget
#'     controlled by `stan_control$bellman_iter` (default `500L`).  Better
#'     mixing than IJC but more expensive per step.  Requires a formula-based
#'     `util_fn` and \pkg{rstan}.
#'   }
#' }
#'
#' @param dt         A `data.frame` or `data.table` with state and action
#'   columns.
#' @param P          A `"ddcm_transitions"` object from
#'   [estimate_transitions()].
#' @param util_fn    Utility function `(theta, S, K) -> matrix(S, K)`, or a
#'   formula / list-of-formulas (required for `method = "hmc"`).
#' @param beta       Numeric scalar in \eqn{[0,1)}.  Discount factor.
#' @param method     Character.  `"ijc"` (default) or `"hmc"`.
#' @param prior      A list of [make_prior()] objects.  Parameters not listed
#'   receive a weakly-informative `Normal(0, 10)` prior.  `NULL` uses the
#'   default prior for all parameters.
#' @param theta_init Named numeric vector of starting values (required).
#'   Used both as the NFXP warm-start seed and as the initial MCMC state.
#' @param n_iter     Number of post-warmup MCMC draws per chain.  Default
#'   `10000L`.
#' @param n_warmup   Number of warmup draws per chain (discarded).  Default
#'   `1000L`.
#' @param n_chains   Number of independent chains.  Default `4L`.
#' @param lower,upper Numeric bounds for \eqn{\theta}; used by the MH
#'   proposal (IJC only).
#' @param state_var  Character scalar.  State index column.  Default
#'   `"state_id"`.
#' @param action_var Character scalar.  Observed choice column.
#' @param horizon    `Inf` (default) for infinite-horizon models; a positive
#'   integer for finite-horizon (IJC only).
#' @param opts       A [bellman_opts()] object.  Controls engine, error
#'   distribution, and algorithm for the IJC Bellman step.
#' @param proposal_sd Starting random-walk proposal standard deviation for
#'   `method = "ijc"`.  Adapted during warmup.  Default `0.1`.
#' @param seed       Integer random seed.  Default `42L`.
#' @param stan_control Named list forwarded to `rstan::sampling()` for
#'   `method = "hmc"`.  Common keys: `adapt_delta` (default 0.8),
#'   `max_treedepth` (default 10), `refresh` (default 0), and
#'   `bellman_iter` (default `500L`) for the Stan-side Bellman iteration
#'   budget.
#'
#' @return An S3 object of class `"ddcm_bayes"` with elements:
#' \describe{
#'   \item{`draws_theta`}{Matrix of posterior draws, rows = draws, cols = params.}
#'   \item{`prior`}{The resolved list of [make_prior()] objects.}
#'   \item{`method`}{`"ijc"` or `"hmc"`.}
#'   \item{`theta_mle`}{MLE estimate from the warm-start NFXP solve.}
#'   \item{`loglik_mle`}{Log-likelihood at the MLE.}
#'   \item{`accept_rates`}{Per-chain MH acceptance rates (IJC) or
#'     NUTS acceptance statistics (HMC).}
#'   \item{`n_chains`, `n_iter`, `n_warmup`}{Sampling configuration.}
#'   \item{`util_fn`, `P`, `beta`, `opts`}{Inputs for [as.ddcm.ddcm_bayes()].}
#'   \item{`fit_stan`}{Raw `rstan` fit object (HMC only).}
#' }
#'
#' @references
#' Imai, S., Jain, N., & Ching, A. (2009). Bayesian estimation of dynamic
#' discrete choice models. *Econometrica*, 77(6), 1865–1899.
#'
#' @seealso [make_prior()], [as.ddcm.ddcm_bayes()], [ddcm()], [nfxp_solve()]
#'
#' @examples
#' \dontrun{
#' fit_bayes <- ddcm_bayes(
#'   dt       = bus_dt,
#'   P        = P_est,
#'   util_fn  = util_bus,
#'   beta     = 0.9,
#'   method   = "ijc",
#'   prior    = list(make_prior("cost", "normal", mean = 0, sd = 5),
#'                   make_prior("RC",   "normal", mean = -9, sd = 3)),
#'   theta_init = c(cost = -0.08, RC = -9.0),
#'   action_var = "decision",
#'   n_iter   = 5000L
#' )
#' summary(fit_bayes)
#' as.ddcm(fit_bayes)
#' }
#' @export
ddcm_bayes <- function(dt,
                        P,
                        util_fn,
                        beta,
                        method       = "ijc",
                        prior        = NULL,
                        theta_init   = NULL,
                        n_iter       = 10000L,
                        n_warmup     = 1000L,
                        n_chains     = 4L,
                        lower        = -Inf,
                        upper        =  Inf,
                        state_var    = "state_id",
                        action_var,
                        horizon      = Inf,
                        opts         = bellman_opts(),
                        proposal_sd  = 0.1,
                        seed         = 42L,
                        stan_control = list()) {

  # ── Input validation ─────────────────────────────────────────────────────────
  dt <- check_data(dt, required = c(state_var, action_var))
  check_discount(beta)

  method <- tryCatch(
    match.arg(method, c("ijc", "hmc")),
    error = function(e) stop_ddcm('`method` must be "ijc" or "hmc".')
  )
  if (!inherits(P, "ddcm_transitions")) {
    stop_ddcm("`P` must be a ddcm_transitions object from estimate_transitions().")
  }
  if (!inherits(opts, "bellman_opts")) {
    stop_ddcm("`opts` must be a `bellman_opts` object from bellman_opts().")
  }

  n_iter   <- check_positive_integer(n_iter,   "n_iter")
  n_warmup <- check_positive_integer(n_warmup, "n_warmup")
  n_chains <- check_positive_integer(n_chains, "n_chains")
  seed     <- as.integer(seed)

  S <- attr(P, "n_states")
  K <- attr(P, "n_actions")

  # Resolve util_fn.
  # - IJC path requires a callable closure (theta, S, K) -> matrix(S, K).
  # - HMC path accepts a formula/list (compiled to Stan);
  #   for warm-start NFXP we build a closure over the design array.
  util_fn_resolved <- if (is.function(util_fn)) {
    util_fn
  } else if (inherits(util_fn, c("formula", "list"))) {
    if (method == "ijc") {
      stop_ddcm(
        "Formula-based `util_fn` is not supported for `method = \"ijc\"`. ",
        "Supply a closure `function(theta, S, K)` instead."
      )
    }
    # HMC: build design array now so the warm-start NFXP can use a closure.
    local({
      par_names_ws <- if (!is.null(names(theta_init))) names(theta_init)
                      else paste0("theta[", seq_along(theta_init), "]")
      X_arr_ws <- .build_X_arr(util_fn, P, S, K, par_names_ws)
      function(theta, S_arg, K_arg) {
        mat <- matrix(0.0, nrow = S_arg, ncol = K_arg)
        for (k in seq_len(K_arg)) {
          Xk <- matrix(X_arr_ws[, k, ], nrow = S_arg)
          mat[, k] <- drop(Xk %*% theta)
        }
        mat
      }
    })
  } else {
    stop_ddcm("`util_fn` must be a function, formula, or named list of formulas.")
  }

  # ── Prior list normalisation ──────────────────────────────────────────────────
  prior_list <- if (is.null(prior)) list() else {
    if (!is.list(prior)) prior <- list(prior)
    for (pp in prior) {
      if (!inherits(pp, "ddcm_prior"))
        stop_ddcm("Each element of `prior` must be a `ddcm_prior` from make_prior().")
    }
    prior
  }

  # ── Warm start: NFXP to get theta_init and V_init ────────────────────────────
  if (is.null(theta_init)) {
    stop_ddcm(
      "`theta_init` must be a named numeric vector. ",
      "Supply starting values for the sampler."
    )
  }
  if (!is.numeric(theta_init) || length(theta_init) < 1L) {
    stop_ddcm("`theta_init` must be a non-empty numeric vector.")
  }
  if (is.null(names(theta_init))) {
    names(theta_init) <- paste0("theta[", seq_along(theta_init), "]")
  }

  # Expand lower/upper to match theta length
  lower <- rep_len(lower, length(theta_init))
  upper <- rep_len(upper, length(theta_init))

  message("[ddcm_bayes] Running warm-start NFXP to initialise sampler ...")
  nfxp_warm <- tryCatch(
    nfxp_solve(
      dt         = dt,
      P          = P,
      util_fn    = util_fn_resolved,
      theta_init = theta_init,
      beta       = beta,
      state_var  = state_var,
      action_var = action_var,
      lower      = lower,
      upper      = upper,
      opts       = opts
    ),
    error = function(e) {
      message("[ddcm_bayes] Warm-start NFXP failed (", conditionMessage(e),
              "). Proceeding with theta_init and zero V_init.")
      NULL
    }
  )

  theta_mle  <- if (!is.null(nfxp_warm)) nfxp_warm$theta else theta_init
  loglik_mle <- if (!is.null(nfxp_warm)) nfxp_warm$loglik else NA_real_
  V_init     <- if (!is.null(nfxp_warm)) nfxp_warm$V else rep(0.0, S)

  # Overwrite named theta_init with MLE for chain start
  theta_start <- theta_mle

  # ── Observation indices ───────────────────────────────────────────────────────
  idx   <- .bayes_obs_indices(dt, state_var, action_var, P)
  obs_s <- idx$obs_s
  obs_a <- idx$obs_a

  # ── Dispatch to sampler ───────────────────────────────────────────────────────
  if (method == "ijc") {
    message(sprintf(
      "[ddcm_bayes] Running IJC sampler: %d chains x %d warmup + %d draws ...",
      n_chains, n_warmup, n_iter
    ))
    result <- .ijc_sampler(
      theta_init  = theta_start,
      V_init      = V_init,
      util_fn     = util_fn_resolved,
      P           = P,
      beta        = beta,
      S           = S,
      K           = K,
      obs_s       = obs_s,
      obs_a       = obs_a,
      prior_list  = prior_list,
      opts        = opts,
      lower       = lower,
      upper       = upper,
      n_iter      = n_iter,
      n_warmup    = n_warmup,
      n_chains    = n_chains,
      proposal_sd = proposal_sd,
      seed        = seed
    )
  } else {
    if (!is.finite(horizon)) {
      # HMC uses the infinite-horizon Stan model only.
      bellman_iter <- if (is.null(stan_control$bellman_iter)) {
        500L
      } else {
        check_positive_integer(stan_control$bellman_iter,
                               "stan_control$bellman_iter")
      }
      if (beta >= 0.98 && bellman_iter < 1000L) {
        warning(
          "[ddcm_bayes] `beta` is close to one and `stan_control$bellman_iter` is low. ",
          "Consider increasing it and checking Bellman residuals from the warm start."
        )
      }
      message(sprintf(
        paste0(
          "[ddcm_bayes] Running HMC sampler (rstan): %d chains x %d warmup + %d draws ",
          "with %d Stan Bellman iterations ..."
        ),
        n_chains, n_warmup, n_iter, bellman_iter
      ))
      stan_data <- .build_stan_data(
        dt         = dt,
        P          = P,
        util_fn    = util_fn,
        beta       = beta,
        S          = S,
        K          = K,
        obs_s      = obs_s,
        obs_a      = obs_a,
        theta_init = theta_start,
        V_init     = V_init,
        prior_list = prior_list,
        par_names  = names(theta_start),
        bellman_iter = bellman_iter
      )
      result <- .hmc_sampler(
        stan_data    = stan_data,
        theta_init   = theta_start,
        n_iter       = n_iter,
        n_warmup     = n_warmup,
        n_chains     = n_chains,
        seed         = seed,
        stan_control = stan_control[setdiff(names(stan_control), "bellman_iter")]
      )
    } else {
      stop_ddcm(
        '`method = "hmc"` is only supported for infinite-horizon models. ',
        'Use `method = "ijc"` for finite-horizon estimation.'
      )
    }
  }

  # ── Build return object ───────────────────────────────────────────────────────
  structure(
    list(
      draws_theta  = result$draws_theta,
      draws_V      = result$draws_V,
      ll_path      = result$ll_path,
      prior        = prior_list,
      method       = method,
      theta_mle    = theta_mle,
      loglik_mle   = loglik_mle,
      accept_rates = result$accept_rates,
      proposal_sds = result$proposal_sds,
      n_chains     = n_chains,
      n_iter       = n_iter,
      n_warmup     = n_warmup,
      util_fn      = util_fn_resolved,
      P            = P,
      beta         = beta,
      opts         = opts,
      state_var    = state_var,
      action_var   = action_var,
      horizon      = horizon,
      lower        = lower,
      upper        = upper,
      n_obs        = nrow(dt),
      fit_stan     = result$fit_stan
    ),
    class = "ddcm_bayes"
  )
}


# ── as.ddcm generic and method ────────────────────────────────────────────────

#' Convert a fitted object to a `"ddcm"` model
#'
#' Generic function for converting fitted model objects to a standard
#' `"ddcm"` object so that downstream methods such as `predict()`,
#' `simulate()`, `coef()`, and `vcov()` can be applied.
#'
#' @param x   A fitted model object.
#' @param ... Additional arguments passed to methods.
#' @return A `"ddcm"` object.
#' @export
as.ddcm <- function(x, ...) UseMethod("as.ddcm")

#' Convert a Bayesian DDC fit to a point-estimate `"ddcm"` object
#'
#' Extracts the posterior mean of \eqn{\theta}, solves the Bellman equation
#' to full convergence at that point, and wraps the result as a
#' `"ddcm_nfxp"`-like object.  Standard S3 methods such as `predict()` and
#' `simulate()` work on the result; use [vcov.ddcm_bayes()] for posterior
#' uncertainty — `vcov()` on the converted object gives an MLE-style Hessian
#' at the posterior mean.
#'
#' @param x   A `"ddcm_bayes"` object from [ddcm_bayes()].
#' @param ... Ignored.
#' @return A list of class `c("ddcm_nfxp", "ddcm")`.
#'
#' @seealso [ddcm_bayes()], [nfxp_solve()]
#' @export
as.ddcm.ddcm_bayes <- function(x, ...) {
  theta_mean <- colMeans(x$draws_theta)
  names(theta_mean) <- colnames(x$draws_theta)

  P   <- x$P
  S   <- attr(P, "n_states")
  K   <- attr(P, "n_actions")

  sol <- .solve_model(
    theta          = theta_mean,
    util_fn        = x$util_fn,
    P              = P,
    beta           = x$beta,
    S              = S,
    K              = K,
    opts           = x$opts
  )
  if (is.null(sol)) {
    stop_ddcm(
      "Bellman solve failed at the posterior mean theta. ",
      "Check that the model is well-specified."
    )
  }

  loglik_val <- x$loglik_mle  # report the MLE reference log-lik from warm-start

  structure(
    list(
      theta      = theta_mean,
      loglik     = loglik_val,
      V          = sol$V,
      ccp        = sol$ccp,
      bellman    = sol$bel,
      optimizer  = NULL,
      converged  = sol$bel$converged %||% TRUE,
      algorithm  = paste0("bayes_", x$method),
      horizon    = x$horizon,
      beta       = x$beta,
      P          = P,
      util_fn    = x$util_fn,
      opts       = x$opts,
      n_obs      = x$n_obs,
      state_space = list(n_states = S, n_actions = K),
      engine     = x$opts$engine,
      inner_algo = x$opts$inner_algo,
      error_dist = x$opts$error_dist,
      error_sep  = TRUE,
      formula    = NULL,  # not available for closure-based util_fn
      bayes_fit  = x
    ),
    class = c("ddcm_nfxp", "ddcm")
  )
}
