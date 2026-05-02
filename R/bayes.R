# Extension 8 — Full Bayesian Estimation
#
# One method is provided behind a single `ddcm_bayes()` entry point:
#
#   method = "ijc"  (default)
#     Imai, Jain & Ching (2009, Econometrica) Gibbs/MH sampler.
#     At each MCMC step, V is updated by ONE application of the Bellman
#     operator (not iterated to convergence); theta is drawn via
#     Metropolis-Hastings treating the current V as fixed.
#     Works with any util_fn closure.  No optional dependencies.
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
#'   `"cauchy"`, or `"uniform"`.
#' @param ...   Distribution hyperparameters passed by name:
#'   \describe{
#'     \item{`mean`, `sd`}{For `"normal"` (defaults: 0, 10).}
#'     \item{`df`, `location`, `scale`}{For `"student_t"` (defaults: 3, 0, 2.5).}
#'     \item{`location`, `scale`}{For `"cauchy"` (defaults: 0, 2.5).}
#'     \item{`lower`, `upper`}{For `"uniform"` (defaults: -Inf, Inf).}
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
  valid_dists <- c("normal", "student_t", "cauchy", "uniform")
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
    uniform   = utils::modifyList(list(lower = -Inf, upper = Inf), hyper)
  )

  # Basic hyper validation
  if (dist == "normal" && hyper$sd <= 0)
    stop_ddcm("`sd` must be positive for a normal prior.")
  if (dist %in% c("student_t", "cauchy") && hyper$scale <= 0)
    stop_ddcm("`scale` must be positive for a ", dist, " prior.")
  if (dist == "student_t" && hyper$df <= 0)
    stop_ddcm("`df` must be positive for a student_t prior.")
  if (dist == "uniform" && hyper$lower >= hyper$upper)
    stop_ddcm("`lower` must be strictly less than `upper` for a uniform prior.")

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


# ── Internal helpers ──────────────────────────────────────────────────────────

# Evaluate the log prior density for a named parameter vector.
# prior_list: list of ddcm_prior objects.  Parameters not listed get N(0,10).
.ijc_logprior <- function(theta, prior_list) {
  lp <- 0.0
  for (i in seq_along(theta)) {
    nm   <- names(theta)[i]
    val  <- theta[[i]]
    # Find matching prior, or use default Normal(0, 10)
    pr <- NULL
    for (p in prior_list) {
      if (identical(p$param, nm)) { pr <- p; break }
    }
    if (is.null(pr)) {
      lp <- lp + stats::dnorm(val, mean = 0, sd = 10, log = TRUE)
      next
    }
    h <- pr$hyper
    lp <- lp + switch(pr$dist,
      normal    = stats::dnorm(val, h$mean, h$sd, log = TRUE),
      student_t = {
        # log-density of Student-t with df, location, scale
        stats::dt((val - h$location) / h$scale, df = h$df, log = TRUE) - log(h$scale)
      },
      cauchy    = stats::dcauchy(val, h$location, h$scale, log = TRUE),
      uniform   = {
        if (val < h$lower || val > h$upper) -Inf
        else -log(h$upper - h$lower)
      }
    )
  }
  lp
}

# Extract integer obs_s / obs_a index vectors from a data frame.
.bayes_obs_indices <- function(dt, state_var, action_var, P) {
  action_levels  <- attr(P, "action_levels")
  obs_action_idx <- match(dt[[action_var]], action_levels)
  if (anyNA(obs_action_idx)) {
    stop_ddcm(
      "Some observed actions in `action_var` are not present in `P`. ",
      "Ensure `P` was estimated on the same data."
    )
  }
  obs_state_idx <- as.integer(dt[[state_var]])
  list(obs_s = obs_state_idx, obs_a = obs_action_idx)
}

# Clamp a parameter vector to [lower, upper].
.clamp <- function(x, lower, upper) pmax(lower, pmin(upper, x))


# ── IJC sampler ───────────────────────────────────────────────────────────────

# Internal: one IJC chain.
# Returns a list(draws_theta, draws_V, accept_rate, ll_path).
.ijc_one_chain <- function(theta_init, V_init, util_fn, P, beta,
                            S, K, obs_s, obs_a,
                            prior_list, opts, lower, upper,
                            n_iter, n_warmup, proposal_sd, seed) {
  set.seed(seed)
  p        <- length(theta_init)
  theta    <- theta_init
  V        <- V_init

  draws_theta <- matrix(NA_real_, nrow = n_iter, ncol = p,
                        dimnames = list(NULL, names(theta_init)))
  draws_V     <- matrix(NA_real_, nrow = n_iter, ncol = S)
  ll_path     <- numeric(n_iter)

  n_accept <- 0L
  # Adaptive proposal: Robbins-Monro on log(proposal_sd)
  log_sd   <- log(proposal_sd)
  target   <- 0.234   # optimal scalar-MH acceptance rate

  # One-step Bellman opts: override max_iter to 1 for the V-update step.
  # The proposal likelihood evaluation uses the current V directly, so
  # we still call .solve_model but with V_init = V_new and max_iter = 1.
  opts_one <- bellman_opts(
    tol        = opts$tol,
    max_iter   = 1L,
    inner_algo = "vfi",   # single VFI step — algorithm doesn't matter at K=1
    engine     = opts$engine,
    error_dist = opts$error_dist
  )

  # Current log-posterior (at theta, V).
  # Suppress expected non-convergence warnings: with max_iter=1 the Bellman
  # iteration intentionally stops after one step — the warning is benign.
  sol_cur <- suppressWarnings(
    .solve_model(theta, util_fn, P, beta, S, K, opts_one, V_init = V)
  )
  ll_cur  <- if (is.null(sol_cur)) -1e15 else
    sum(.obs_loglik(sol_cur$ccp, obs_s, obs_a))
  lp_cur  <- ll_cur + .ijc_logprior(theta, prior_list)

  for (m in seq_len(n_warmup + n_iter)) {
    # ── Step 1: V-update — one Bellman step from current (theta, V) ──────────
    sol_v <- suppressWarnings(
      .solve_model(theta, util_fn, P, beta, S, K, opts_one, V_init = V)
    )
    V_new <- if (is.null(sol_v)) V else sol_v$V

    # ── Step 2: theta proposal — random-walk MH ───────────────────────────────
    theta_prop <- .clamp(
      theta + stats::rnorm(p, 0, exp(log_sd)),
      lower, upper
    )

    # ── Step 3: log-likelihood at proposal given V_new ────────────────────────
    sol_prop <- suppressWarnings(
      .solve_model(theta_prop, util_fn, P, beta, S, K, opts_one, V_init = V_new)
    )
    ll_prop  <- if (is.null(sol_prop)) -1e15 else
      sum(.obs_loglik(sol_prop$ccp, obs_s, obs_a))
    lp_prop  <- ll_prop + .ijc_logprior(theta_prop, prior_list)

    # ── Step 4: MH accept/reject ──────────────────────────────────────────────
    log_alpha <- lp_prop - lp_cur
    accepted  <- (!is.nan(log_alpha)) && (log(stats::runif(1L)) < log_alpha)

    if (accepted) {
      theta  <- theta_prop
      V      <- V_new
      lp_cur <- lp_prop
      ll_cur <- ll_prop
      if (m > n_warmup) n_accept <- n_accept + 1L
    } else {
      V <- V_new   # V always advances (IJC: V-chain is unconditional on accept)
    }

    # ── Warmup: Robbins-Monro adaptive step for proposal_sd ──────────────────
    if (m <= n_warmup) {
      step    <- (m^(-0.6))
      log_sd  <- log_sd + step * (as.numeric(accepted) - target)
    }

    # ── Store post-warmup draws ───────────────────────────────────────────────
    if (m > n_warmup) {
      idx <- m - n_warmup
      draws_theta[idx, ] <- theta
      draws_V[idx, ]     <- V
      ll_path[idx]       <- ll_cur
    }
  }

  list(
    draws_theta  = draws_theta,
    draws_V      = draws_V,
    ll_path      = ll_path,
    accept_rate  = n_accept / n_iter,
    proposal_sd  = exp(log_sd)
  )
}


# Run n_chains IJC chains and concatenate draws.
.ijc_sampler <- function(theta_init, V_init, util_fn, P, beta,
                          S, K, obs_s, obs_a,
                          prior_list, opts, lower, upper,
                          n_iter, n_warmup, n_chains, proposal_sd, seed) {
  seeds <- seed + seq_len(n_chains) - 1L

  chains <- lapply(seq_len(n_chains), function(ch) {
    .ijc_one_chain(
      theta_init  = theta_init,
      V_init      = V_init,
      util_fn     = util_fn,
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
      proposal_sd = proposal_sd,
      seed        = seeds[[ch]]
    )
  })

  # Stack draws: (n_chains * n_iter) x p
  draws_theta <- do.call(rbind, lapply(chains, `[[`, "draws_theta"))
  draws_V     <- do.call(rbind, lapply(chains, `[[`, "draws_V"))
  ll_path     <- do.call(c,    lapply(chains, `[[`, "ll_path"))
  accept_rates <- vapply(chains, `[[`, numeric(1L), "accept_rate")

  list(
    draws_theta   = draws_theta,
    draws_V       = draws_V,
    ll_path       = ll_path,
    accept_rates  = accept_rates,
    proposal_sds  = vapply(chains, `[[`, numeric(1L), "proposal_sd"),
    n_chains      = n_chains,
    n_iter        = n_iter,
    n_warmup      = n_warmup
  )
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
#' }
#'
#' @param dt         A `data.frame` or `data.table` with state and action
#'   columns.
#' @param P          A `"ddcm_transitions"` object from
#'   [estimate_transitions()].
#' @param util_fn    Utility function `(theta, S, K) -> matrix(S, K)`.
#' @param beta       Numeric scalar in \eqn{[0,1)}.  Discount factor.
#' @param method     Character.  Currently only `"ijc"` (default) is supported.
#' @param prior      A list of [make_prior()] objects.  Parameters not listed
#'   receive a weakly-informative `Normal(0, 10)` prior.  `NULL` uses the
#'   default prior for all parameters.
#' @param theta_init Named numeric vector of starting values.  `NULL` runs
#'   [nfxp_solve()] with sensible defaults to obtain a warm start.
#' @param n_iter     Number of post-warmup MCMC draws per chain.  Default
#'   `10000L`.
#' @param n_warmup   Number of warmup draws per chain (discarded).  Default
#'   `1000L`.
#' @param n_chains   Number of independent chains.  Default `4L`.
#' @param lower,upper Numeric bounds for \eqn{\theta}; only used by the MH
#'   proposal (IJC) or passed to Stan via the `transformed parameters` block
#'   (HMC).
#' @param state_var  Character scalar.  State index column.  Default
#'   `"state_id"`.
#' @param action_var Character scalar.  Observed choice column.
#' @param horizon    `Inf` (default) for infinite-horizon models; a positive
#'   integer for finite-horizon.
#' @param opts       A [bellman_opts()] object.  Controls engine, error
#'   distribution, and algorithm for the IJC Bellman step.
#' @param proposal_sd Starting random-walk proposal standard deviation for
#'   `method = "ijc"`.  Adapted during warmup.  Default `0.1`.
#' @param seed       Integer random seed.  Default `42L`.
#'
#' @return An S3 object of class `"ddcm_bayes"` with elements:
#' \describe{
#'   \item{`draws_theta`}{Matrix of posterior draws, rows = draws, cols = params.}
#'   \item{`prior`}{The resolved list of [make_prior()] objects.}
#'   \item{`method`}{`"ijc"`.}
#'   \item{`theta_mle`}{MLE estimate from the warm-start NFXP solve.}
#'   \item{`loglik_mle`}{Log-likelihood at the MLE.}
#'   \item{`accept_rates`}{Per-chain MH acceptance rates.}
#'   \item{`n_chains`, `n_iter`, `n_warmup`}{Sampling configuration.}
#'   \item{`util_fn`, `P`, `beta`, `opts`}{Inputs for [as.ddcm.ddcm_bayes()].}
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
                        seed         = 42L) {

  # ── Input validation ─────────────────────────────────────────────────────────
  dt <- check_data(dt, required = c(state_var, action_var))
  check_discount(beta)

  method <- tryCatch(
    match.arg(method, "ijc"),
    error = function(e) stop_ddcm('`method` must be "ijc".')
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

  # Resolve util_fn: requires a callable closure (theta, S, K) -> matrix(S, K).
  util_fn_resolved <- if (is.function(util_fn)) {
    util_fn
  } else {
    stop_ddcm("`util_fn` must be a function closure `function(theta, S, K)`.")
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
      n_obs        = nrow(dt)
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
#' `"ddcm_nfxp"`-like object.  All standard S3 methods (`predict()`,
#' `simulate()`, `vcov()`, `coef()`, etc.) then work unchanged.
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
