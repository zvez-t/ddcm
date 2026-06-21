# Internal helpers for Bayesian estimation.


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
      },
      flat      = 0.0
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
.clamp <- function(x, lower, upper) {
  out <- pmax(lower, pmin(upper, x))
  names(out) <- names(x)
  out
}


# ── IJC sampler ───────────────────────────────────────────────────────────────

# Internal: one IJC chain.
# Returns a list(draws_theta, draws_V, accept_rate, ll_path).
.ijc_one_chain <- function(theta_init, V_init, util_fn, P, beta,
                           S, K, obs_s, obs_a,
                           prior_list, opts, lower, upper,
                           n_iter, n_warmup, proposal_sd, seed) {
  .ddcm_restore_seed <- .ddcm_seed_guard(seed)
  on.exit(.ddcm_restore_seed(), add = TRUE)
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


# ── HMC sampler (Stan via rstan) ──────────────────────────────────────────────

# Build the design array X[s, k, j] from a formula or named list of formulas.
# Returns an array(dim = c(S, K, p)) where
#   X[s, k, j] = the j-th feature value for state s under action k.
.build_X_arr <- function(util_fn, P, S, K, par_names) {
  action_levels <- attr(P, "action_levels")
  p             <- length(par_names)
  state_df      <- data.frame(state_id = seq_len(S))
  X_arr         <- array(0.0, dim = c(S, K, p))

  if (inherits(util_fn, "formula")) {
    sa_list <- lapply(seq_along(action_levels), function(k) {
      d <- state_df
      for (ak in as.character(action_levels)) d[[as.character(ak)]] <- 0L
      d[[as.character(action_levels[k])]] <- 1L
      d
    })
    sa_df  <- do.call(rbind, sa_list)
    X_full <- tryCatch(
      .clean_model_colnames(stats::model.matrix(util_fn, data = sa_df)),
      error = function(e) stop_ddcm(
        "Could not evaluate `util_fn` formula in model.matrix: ",
        conditionMessage(e),
        ".\nAvailable predictors: state_id (1:", S, ") and action indicators ",
        paste(as.character(action_levels), collapse = ", "), "."
      )
    )
    unknown <- setdiff(colnames(X_full), par_names)
    if (length(unknown) > 0L) {
      stop_ddcm(
        "Formula produces design-matrix column(s) not found in ",
        "`names(theta_init)`: ", paste(unknown, collapse = ", "),
        ".\nRename the corresponding element(s) in `theta_init` to match."
      )
    }
    for (k in seq_len(K)) {
      row_idx <- ((k - 1L) * S + 1L):(k * S)
      for (j in seq_len(p)) {
        nm <- par_names[j]
        if (nm %in% colnames(X_full)) X_arr[, k, j] <- X_full[row_idx, nm]
      }
    }
  } else {
    # Named list of per-action formulas.
    ak_chars   <- as.character(action_levels)
    missing_ak <- setdiff(ak_chars, names(util_fn))
    if (length(missing_ak) > 0L) {
      stop_ddcm(
        "List `util_fn` must have one entry per action level. ",
        "Missing: ", paste(missing_ak, collapse = ", "), "."
      )
    }
    for (k in seq_along(action_levels)) {
      ak  <- ak_chars[k]
      fml <- util_fn[[ak]]
      X_k <- tryCatch(
        .clean_model_colnames(stats::model.matrix(fml, data = state_df)),
        error = function(e) stop_ddcm(
          "Could not evaluate formula for action '", ak, "': ",
          conditionMessage(e)
        )
      )
      for (j in seq_len(p)) {
        nm <- par_names[j]
        if (nm %in% colnames(X_k)) X_arr[, k, j] <- X_k[, nm]
      }
    }
  }
  X_arr
}

# Build Stan data list for the HMC path.
.build_stan_data <- function(dt, P, util_fn, beta, S, K,
                             obs_s, obs_a, theta_init, V_init,
                             prior_list, par_names,
                             bellman_iter = 500L) {
  if (!inherits(util_fn, c("formula", "list"))) {
    stop_ddcm(
      "`util_fn` must be a formula (e.g. ~ cost * miles + RC * replace) when ",
      '`method = "hmc"`. Arbitrary R function closures cannot be translated to ',
      'Stan. Use `method = "ijc"` for closure-based utility specifications.'
    )
  }

  X_arr  <- .build_X_arr(util_fn, P, S, K, par_names)
  p      <- length(par_names)

  # Flatten transitions into a 3-D array [from-state, action, to-state]
  P_dense <- .as_dense_P(P)
  P_flat  <- array(0.0, dim = c(S, K, S))
  for (a in seq_len(K)) P_flat[, a, ] <- P_dense[[a]]

  # Prior hyperparameters (one entry per theta component)
  prior_mean  <- numeric(p)
  prior_sd    <- numeric(p)
  prior_type  <- integer(p)   # 1=normal, 2=student_t, 3=cauchy, 4=uniform, 5=flat
  prior_df    <- rep(3.0, p)
  prior_lower <- rep(-Inf, p)
  prior_upper <- rep(Inf,  p)

  for (j in seq_len(p)) {
    nm <- par_names[[j]]
    pr <- NULL
    for (pp in prior_list) if (identical(pp$param, nm)) { pr <- pp; break }
    if (is.null(pr)) {
      prior_type[[j]] <- 1L; prior_mean[[j]] <- 0; prior_sd[[j]] <- 10
    } else {
      h <- pr$hyper
      prior_type[[j]] <- switch(pr$dist,
        normal = 1L, student_t = 2L, cauchy = 3L, uniform = 4L, flat = 5L)
      prior_mean[[j]]  <- h$mean    %||% h$location %||% 0
      prior_sd[[j]]    <- h$sd      %||% h$scale    %||% 10
      prior_df[[j]]    <- h$df      %||% 3
      prior_lower[[j]] <- h$lower   %||% -Inf
      prior_upper[[j]] <- h$upper   %||%  Inf
    }
  }

  list(
    S           = S,
    K           = K,
    p           = p,
    N           = length(obs_s),
    beta        = beta,
    bellman_iter = as.integer(bellman_iter),
    X           = X_arr,
    P_flat      = P_flat,
    obs_s       = obs_s,
    obs_a       = obs_a,
    V_init      = V_init,
    prior_type  = prior_type,
    prior_mean  = prior_mean,
    prior_sd    = prior_sd,
    prior_df    = prior_df,
    prior_lower = prior_lower,
    prior_upper = prior_upper
  )
}

# Run HMC via rstan.
.hmc_sampler <- function(stan_data, theta_init, n_iter, n_warmup,
                         n_chains, seed, stan_control) {
  if (!requireNamespace("rstan", quietly = TRUE)) {
    stop_ddcm(
      'Package "rstan" is required for `method = "hmc"`. ',
      'Install it with: install.packages("rstan").'
    )
  }

  if (!requireNamespace("RcppEigen", quietly = TRUE)) {
    stop_ddcm(
      'Package "RcppEigen" is required for `method = "hmc"`. ',
      'Install it with: install.packages("RcppEigen").'
    )
  }

  stan_file <- system.file("stan", "ddcm_infinite.stan", package = "ddcm")
  if (!nzchar(stan_file)) {
    stop_ddcm(
      'Stan model file not found. ',
      'Please reinstall the ddcm package from source.'
    )
  }

  # Suppress RStan's per-chain output unless the user explicitly sets refresh.
  refresh <- if (!is.null(stan_control$refresh)) stan_control$refresh else 0L

  # rstan::sampling accepts adapt_delta, max_treedepth etc. via its `control`
  # argument, not as top-level arguments.
  ctrl_keys <- c("adapt_delta", "max_treedepth", "stepsize", "stepsize_jitter",
                 "adapt_engaged", "adapt_init_buffer", "adapt_term_buffer",
                 "adapt_window")
  ctrl_vals <- stan_control[intersect(names(stan_control), ctrl_keys)]
  extra     <- stan_control[setdiff(names(stan_control), c("refresh", ctrl_keys))]

  # Compile model (cached by rstan after first call).
  model <- rstan::stan_model(stan_file)

  init_fn <- lapply(seq_len(n_chains), function(ch) list(theta = theta_init))

  fit_args <- c(
    list(
      object  = model,
      data    = stan_data,
      chains  = n_chains,
      iter    = n_warmup + n_iter,
      warmup  = n_warmup,
      seed    = seed,
      init    = init_fn,
      refresh = refresh
    ),
    extra
  )
  if (length(ctrl_vals) > 0L) fit_args$control <- ctrl_vals

  fit <- do.call(rstan::sampling, fit_args)

  # Extract post-warmup draws: array [n_iter, n_chains, p] -> matrix [n_iter*n_chains, p]
  draws_arr   <- rstan::extract(fit, pars = "theta", permuted = FALSE,
                                inc_warmup = FALSE)
  draws_theta <- matrix(draws_arr,
                        nrow = dim(draws_arr)[1L] * dim(draws_arr)[2L],
                        ncol = dim(draws_arr)[3L])
  colnames(draws_theta) <- names(theta_init)

  # Per-chain acceptance rates from NUTS sampler diagnostics.
  sp_list      <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  accept_rates <- vapply(sp_list,
                         function(sp) mean(sp[, "accept_stat__"]),
                         numeric(1L))

  list(
    draws_theta  = draws_theta,
    draws_V      = NULL,
    ll_path      = NULL,
    accept_rates = accept_rates,
    proposal_sds = NULL,
    n_chains     = n_chains,
    n_iter       = n_iter,
    n_warmup     = n_warmup,
    fit_stan     = fit
  )
}