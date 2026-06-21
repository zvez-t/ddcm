# Equilibrium solvers for dynamic games
#
# Three functions are exported:
#
#   compute_mpe()       — MPE fixed-point CCP iteration (all agents)
#   npl_game()          — Two-step NPL estimator (Aguirregabiria & Mira 2007)
#   bbl_estimate()      — BBL linear-regression estimator (Bajari et al. 2007)
#
# One exported helper:
#   check_equilibrium() — verify best-response conditions at a solution
#   equilibrium_ccps()  — extract per-agent CCP matrices from a ddcm_game fit
#
# All functions are called by ddcm_game() in game.R; they should not
# typically be called directly by users, but are exported for advanced use.


# ── Internal helper: empirical CCPs ───────────────────────────────────────────

# Compute empirical conditional choice probabilities from observed data.
# Returns an S × K matrix with Laplace-smoothed entries (add-0.5 to every
# cell) so no action frequency is exactly 0.
.empirical_ccp <- function(dt, state_var, action_var, n_states, action_levels) {
  K    <- length(action_levels)
  freq <- matrix(0.5, nrow = n_states, ncol = K)   # Laplace smoothing

  s_idx <- as.integer(dt[[state_var]])
  a_raw <- dt[[action_var]]
  a_idx <- match(a_raw, action_levels)

  valid <- !is.na(s_idx) & !is.na(a_idx) &
    s_idx >= 1L & s_idx <= n_states &
    a_idx >= 1L & a_idx <= K

  for (i in seq_along(s_idx)[valid]) {
    freq[s_idx[i], a_idx[i]] <- freq[s_idx[i], a_idx[i]] + 1.0
  }

  # Row-normalise → conditional probabilities
  row_sums <- rowSums(freq)
  freq / row_sums
}


# ── Internal helper: value function from fixed CCP ────────────────────────────

# Given a utility matrix and a (per-opponent) fixed CCP, compute each agent's
# value function using the policy-value linear system from ccp_policy_value().
# This is the same call as inside ccp_solve() — we delegate to it directly.
.agent_value_from_ccp <- function(util, P, ccp, beta, S) {
  ccp_policy_value(util = util, P = P, ccp = ccp, beta = beta)
}


# ── Internal helper: logit CCP from value differences ──────────────────────────

# Given choice-specific values v (S × K matrix), compute logit CCPs.
.logit_ccp <- function(v) {
  v_max <- apply(v, 1L, max)
  ev    <- exp(v - v_max)
  ev / rowSums(ev)
}


# ── compute_mpe ───────────────────────────────────────────────────────────────

#' Fixed-point MPE CCP iteration
#'
#' @description
#' Iterates the mutual best-response mapping until all agents' CCP matrices
#' converge.  At each iteration each agent solves its individual value function
#' — treating the other agents' CCPs as fixed — and updates its own CCP to the
#' implied best-response logit CCP.
#'
#' This function computes equilibrium CCPs given *known* payoff parameters
#' (e.g. at the solution of NPPL or BBL).  It is called by
#' [npl_game()] and [check_equilibrium()].
#'
#' @param theta_list  Named list of per-agent parameter vectors.
#' @param game        A `ddcm_game_spec` from [new_game()].
#' @param agent_P     Named list of per-agent `ddcm_transitions` objects.
#' @param n_states    Integer vector (length N) or single integer.  Number of
#'   states per agent.
#' @param ccp_init    Optional named list of initial S × K CCP matrices.
#'   `NULL` (default) uses equal-probability initialisation.
#' @param tol         Convergence tolerance (sup-norm).  Default `1e-8`.
#' @param max_iter    Maximum iterations.  Default `500L`.
#'
#' @return A named list with elements:
#' \describe{
#'   \item{`ccps`}{Named list of per-agent S × K CCP matrices.}
#'   \item{`converged`}{Logical.}
#'   \item{`iter`}{Number of iterations performed.}
#'   \item{`max_dev`}{Supremum norm of the final CCP update.}
#' }
#'
#' @export
compute_mpe <- function(theta_list, game, agent_P, n_states,
                        ccp_init = NULL, tol = 1e-8, max_iter = 500L) {

  check_game(game)
  agent_names <- game$agent_names
  N  <- game$n_agents
  K  <- length(game$action_sets[[1L]])
  beta <- game$beta

  # Normalise n_states to a vector
  if (length(n_states) == 1L) {
    n_states <- rep(as.integer(n_states), N)
  }
  names(n_states) <- agent_names

  # Initialise CCPs
  if (is.null(ccp_init)) {
    ccp_list <- lapply(seq_len(N), function(i) {
      S_i <- n_states[[i]]
      matrix(1.0 / K, nrow = S_i, ncol = K)
    })
    names(ccp_list) <- agent_names
  } else {
    ccp_list <- ccp_init
  }

  iter    <- 0L
  max_dev <- Inf

  while (iter < max_iter && max_dev > tol) {
    ccp_old  <- ccp_list
    max_dev  <- 0.0

    for (nm in agent_names) {
      S_i    <- n_states[[nm]]
      P_i    <- agent_P[[nm]]
      fn_i   <- game$payoff_fns[[nm]]
      th_i   <- theta_list[[nm]]
      acts_i <- game$action_sets[[nm]]

      util_i <- tryCatch(
        .base_util_from_fn(fn_i, th_i, S_i, K),
        error = function(e) {
          stop_ddcm(
            "payoff_fns[['", nm, "']] threw an error: ", conditionMessage(e)
          )
        }
      )

      # Policy value under current CCP
      V_i <- .agent_value_from_ccp(util_i, P_i, ccp_list[[nm]], beta, S_i)

      # Choice-specific values: v(s,a) = u(s,a) + beta * EV(s,a)
      P_dense <- .as_dense_P(P_i)
      EV_i    <- do.call(cbind, lapply(P_dense, function(Pa) as.numeric(Pa %*% V_i)))
      v_i     <- util_i + beta * EV_i

      # Update CCP via best-response logit
      ccp_new_i <- .logit_ccp(v_i)

      dev <- max(abs(ccp_new_i - ccp_list[[nm]]))
      if (dev > max_dev) max_dev <- dev
      ccp_list[[nm]] <- ccp_new_i
    }

    iter <- iter + 1L
  }

  list(
    ccps      = ccp_list,
    converged = (max_dev <= tol),
    iter      = iter,
    max_dev   = max_dev
  )
}


# ── npl_game ──────────────────────────────────────────────────────────────────

#' Two-step NPL estimator for dynamic games
#'
#' @description
#' Implements the Nested Pseudo-Likelihood (NPL) algorithm of Aguirregabiria &
#' Mira (2007) for N-player dynamic games.
#'
#' Algorithm:
#' \enumerate{
#'   \item Initialise with empirical CCPs from observed choice frequencies.
#'   \item Outer NPL loop (up to `npl_iter` times):
#'     \enumerate{
#'       \item For each agent (sequentially or in parallel): holding all other
#'         agents' CCPs fixed, maximise the pseudo-log-likelihood over own
#'         payoff parameters.  Update own CCP to the implied logit best
#'         response.
#'       \item Check convergence on joint (theta, CCP) vector.
#'     }
#' }
#'
#' @param data             A `data.table` with per-agent state/action columns
#'   and optional `id_var` / `time_var` columns.
#' @param game             A `ddcm_game_spec` from [new_game()].
#' @param agent_ss         Named list of per-agent `ddcm_space` objects.
#' @param agent_P          Named list of per-agent `ddcm_transitions` objects.
#' @param agent_state_vars Named list of state variable column names per agent.
#' @param agent_action_vars Named list of action column names per agent.
#' @param theta_init       Named list of starting parameter vectors per agent.
#' @param npl_iter         Max NPL outer iterations. Default `5L`.
#' @param lower,upper      Named lists of per-agent bounds (or scalar / vector,
#'   recycled to all agents).
#' @param control          [stats::nlminb()] control list.
#' @param opts             A [bellman_opts()] object.
#' @param parallel         Logical.  Use `future.apply::future_lapply()`.
#'   Default `FALSE`.  `future` and `future.apply` must be installed when
#'   `TRUE`.
#' @param tol_theta        Convergence tolerance on parameter vector
#'   (sup-norm).  Default `1e-6`.
#'
#' @return A list with fields `theta`, `ccps`, `loglik`, `converged`,
#'   `npl_iter_done`, `optimizer_list`.
#'
#' @export
npl_game <- function(data,
                     game,
                     agent_ss,
                     agent_P,
                     agent_state_vars,
                     agent_action_vars,
                     theta_init,
                     npl_iter   = 5L,
                     lower      = list(),
                     upper      = list(),
                     control    = list(),
                     opts       = bellman_opts(),
                     parallel   = FALSE,
                     tol_theta  = 1e-6) {

  agent_names <- game$agent_names
  N    <- game$n_agents
  K    <- length(game$action_sets[[1L]])
  beta <- game$beta

  # ── Initialise empirical CCPs ──────────────────────────────────────────────
  ccp_list <- lapply(agent_names, function(nm) {
    sid_col <- paste0(nm, "_state_id")
    S_i     <- agent_ss[[nm]]$n_states
    acts_i  <- game$action_sets[[nm]]
    .empirical_ccp(data, sid_col, agent_action_vars[[nm]], S_i, acts_i)
  })
  names(ccp_list) <- agent_names

  theta_list  <- theta_init
  opt_list    <- stats::setNames(vector("list", N), agent_names)
  converged   <- FALSE
  iter_done   <- 0L
  last_loglik <- NA_real_

  # ── NPL outer loop ─────────────────────────────────────────────────────────
  for (iter in seq_len(npl_iter)) {
    theta_old <- theta_list

    # Agent update function — maximise pseudo-likelihood for one agent
    update_agent <- function(nm) {
      sid_col <- paste0(nm, "_state_id")
      S_i     <- agent_ss[[nm]]$n_states
      P_i     <- agent_P[[nm]]
      fn_i    <- game$payoff_fns[[nm]]
      acts_i  <- game$action_sets[[nm]]

      obs_s <- as.integer(data[[sid_col]])
      obs_a <- match(data[[agent_action_vars[[nm]]]], acts_i)

      valid <- !is.na(obs_s) & !is.na(obs_a)

      # Value function under current CCP (policy-value linear system)
      # We pass the current CCP as the "fixed" policy.
      ccp_cur <- ccp_list[[nm]]

      nll_agent <- function(theta_i) {
        util_i <- tryCatch(
          .base_util_from_fn(fn_i, theta_i, S_i, K),
          error = function(e) return(1e10)
        )
        if (!is.matrix(util_i) || !identical(dim(util_i), c(S_i, K))) {
          return(1e10)
        }

        # Value function under the fixed CCP
        V_i     <- tryCatch(
          .agent_value_from_ccp(util_i, P_i, ccp_cur, beta, S_i),
          error = function(e) return(rep(NA_real_, S_i))
        )
        if (anyNA(V_i)) return(1e10)

        # Choice-specific continuation values
        P_dense <- .as_dense_P(P_i)
        EV_i    <- do.call(cbind, lapply(P_dense, function(Pa) as.numeric(Pa %*% V_i)))
        v_i     <- util_i + beta * EV_i

        ccp_new <- .logit_ccp(v_i)
        ll      <- sum(.obs_loglik(ccp_new, obs_s[valid], obs_a[valid]))
        -ll
      }

      th_init_i <- theta_list[[nm]]
      lo_i      <- if (!is.null(lower[[nm]])) lower[[nm]] else -Inf
      up_i      <- if (!is.null(upper[[nm]])) upper[[nm]] else  Inf

      sc     <- .extract_nlminb_scale(th_init_i, control)
      opt_i  <- stats::nlminb(
        start     = th_init_i,
        objective = nll_agent,
        scale     = sc$scale,
        lower     = lo_i,
        upper     = up_i,
        control   = sc$control
      )

      # Updated CCP implied by new theta
      theta_new_i <- opt_i$par
      util_new    <- tryCatch(
        .base_util_from_fn(fn_i, theta_new_i, S_i, K),
        error = function(e) NULL
      )
      ccp_new_i <- if (!is.null(util_new)) {
        V_new  <- .agent_value_from_ccp(util_new, P_i, ccp_cur, beta, S_i)
        P_d    <- .as_dense_P(P_i)
        EV_new <- do.call(cbind, lapply(P_d, function(Pa) as.numeric(Pa %*% V_new)))
        .logit_ccp(util_new + beta * EV_new)
      } else {
        ccp_cur
      }

      list(
        theta   = theta_new_i,
        ccp     = ccp_new_i,
        opt     = opt_i,
        loglik  = -opt_i$objective
      )
    }

    # Sequential or parallel agent updates.
    # Parallelism is active when either the `parallel` argument is TRUE or
    # the global ddcm.workers option is > 1 (set via ddcm_parallel_plan()).
    use_par_npl <- isTRUE(parallel) ||
                   (getOption("ddcm.workers", 1L) > 1L &&
                    requireNamespace("future.apply", quietly = TRUE))

    if (use_par_npl) {
      agent_results <- future.apply::future_lapply(agent_names, update_agent)
    } else {
      agent_results <- lapply(agent_names, update_agent)
    }
    names(agent_results) <- agent_names

    for (nm in agent_names) {
      theta_list[[nm]]  <- agent_results[[nm]]$theta
      ccp_list[[nm]]    <- agent_results[[nm]]$ccp
      opt_list[[nm]]    <- agent_results[[nm]]$opt
    }

    last_loglik <- sum(vapply(agent_results, function(r) r$loglik, numeric(1L)))
    iter_done   <- iter

    # Convergence check: sup-norm on all agent parameter vectors
    max_delta <- max(vapply(agent_names, function(nm) {
      max(abs(theta_list[[nm]] - theta_old[[nm]]))
    }, numeric(1L)))

    if (max_delta < tol_theta) {
      converged <- TRUE
      break
    }
  }

  list(
    theta          = theta_list,
    ccps           = ccp_list,
    loglik         = last_loglik,
    converged      = converged,
    npl_iter_done  = iter_done,
    optimizer_list = opt_list
  )
}


# ── bbl_estimate ──────────────────────────────────────────────────────────────

#' BBL forward-simulation estimator for dynamic games
#'
#' @description
#' Implements the Bajari, Benkard & Levin (2007) estimator for dynamic games.
#'
#' Algorithm:
#' \enumerate{
#'   \item Estimate equilibrium CCPs non-parametrically from the data
#'     (same empirical CCP as NPL initialisation).
#'   \item Forward-simulate payoffs from each state under the equilibrium
#'     policy and under a grid of deviation policies.
#'   \item Construct linear (in theta) moment conditions from the equilibrium
#'     inequalities: expected equilibrium payoff ≥ expected deviation payoff.
#'   \item Solve for theta via OLS on the stacked moment conditions.
#' }
#'
#' @param data             A `data.table`.
#' @param game             A `ddcm_game_spec`.
#' @param agent_ss         Named list of `ddcm_space` objects.
#' @param agent_P          Named list of `ddcm_transitions` objects.
#' @param agent_state_vars Named list of state variable column names.
#' @param agent_action_vars Named list of action column names.
#' @param theta_init       Named list of starting parameter vectors (used
#'   only for dimensionality; BBL does not iterate from theta_init).
#' @param n_sim            Number of forward-simulation draws.  Default `500L`.
#' @param lower,upper      Per-agent bounds (not used in OLS, but stored for
#'   reference in the returned object).
#' @param seed             Random seed.  Default `42L`.
#'
#' @return A list with fields `theta`, `ccps`, `loglik` (`NA`), `converged`
#'   (`TRUE` always — BBL is not iterative), `bbl_moments`.
#'   This is a simplified forward-simulation implementation of the BBL
#'   moment conditions, not the full estimator of Bajari, Benkard & Levin (2007).
#'
#' @noRd
bbl_estimate <- function(data,
                         game,
                         agent_ss,
                         agent_P,
                         agent_state_vars,
                         agent_action_vars,
                         theta_init,
                         n_sim  = 500L,
                         lower  = list(),
                         upper  = list(),
                         seed   = 42L) {

  .ddcm_restore_seed <- .ddcm_seed_guard(seed)
  on.exit(.ddcm_restore_seed(), add = TRUE)
  agent_names <- game$agent_names
  N    <- game$n_agents
  K    <- length(game$action_sets[[1L]])
  beta <- game$beta

  # ── Step 1: Empirical equilibrium CCPs ─────────────────────────────────────
  ccp_list <- lapply(agent_names, function(nm) {
    sid_col <- paste0(nm, "_state_id")
    S_i     <- agent_ss[[nm]]$n_states
    acts_i  <- game$action_sets[[nm]]
    .empirical_ccp(data, sid_col, agent_action_vars[[nm]], S_i, acts_i)
  })
  names(ccp_list) <- agent_names

  # ── Step 2 & 3: For each agent, build linear moment system ─────────────────
  # Under the BBL assumption that payoffs are linear in theta, the equilibrium
  # condition E[V^*(s; theta)] >= E[V^d(s; theta)] for all deviations d
  # gives: M_eq * theta >= M_dev * theta, i.e. (M_eq - M_dev) * theta >= 0.
  # With n_sim random starting states, stack into a regression:
  #   (M_eq - M_dev) * theta = 0   (moment condition)
  # and solve via OLS: theta = pinv(M_diff) %*% 0.
  # In the absence of known deviation policies, we use the OLS fit of payoffs
  # that minimises deviation from the equilibrium moment conditions.

  theta_list  <- theta_init
  bbl_moments <- vector("list", N)
  names(bbl_moments) <- agent_names

  for (nm in agent_names) {
    sid_col <- paste0(nm, "_state_id")
    S_i     <- agent_ss[[nm]]$n_states
    P_i     <- agent_P[[nm]]
    fn_i    <- game$payoff_fns[[nm]]
    th_dim  <- length(theta_init[[nm]])
    acts_i  <- game$action_sets[[nm]]
    ccp_i   <- ccp_list[[nm]]

    # Sample starting states
    start_states <- sample.int(S_i, n_sim, replace = TRUE)

    # Forward-simulate T steps under equilibrium policy to compute
    # discounted sum of utility bases.
    T_sim  <- 20L          # simulation horizon
    P_d    <- .as_dense_P(P_i)

    # Collect: M_eq[sim, dim_theta] — expected discounted payoff under eq CCP
    M_eq  <- matrix(0.0, nrow = n_sim, ncol = th_dim)
    M_dev <- matrix(0.0, nrow = n_sim, ncol = th_dim)

    for (sim_idx in seq_len(n_sim)) {
      s_cur <- start_states[sim_idx]

      # We evaluate payoff as a function of theta by running util_fn at a
      # unit basis direction and summing the discounted trajectory.
      # This gives columns of a linear operator M such that V_theta = M %*% theta.

      # Equilibrium trajectory
      eq_contrib  <- numeric(th_dim)
      dev_contrib <- numeric(th_dim)
      discount    <- 1.0
      s_eq        <- s_cur

      for (tt in seq_len(T_sim)) {
        # Per-basis utility contribution
        for (d_idx in seq_len(th_dim)) {
          e_d    <- numeric(th_dim)
          e_d[d_idx] <- 1.0
          u_basis <- tryCatch(
            .base_util_from_fn(fn_i, e_d, S_i, K),
            error = function(e) matrix(0.0, S_i, K)
          )
          # Expected utility under equilibrium CCP at state s_eq
          eq_contrib[d_idx] <- eq_contrib[d_idx] +
            discount * sum(ccp_i[s_eq, ] * u_basis[s_eq, ])
        }

        # Transition under equilibrium policy:
        # next_probs[s'] = sum_a ccp_i[s_eq, a] * P_d[[a]][s_eq, s']
        # P_d[[a]][s_eq, ] is a length-S vector; stack into K×S matrix,
        # weight each row by ccp_i[s_eq, a], then sum over rows.
        P_rows      <- do.call(rbind, lapply(P_d, function(Pa) Pa[s_eq, ]))
        next_probs  <- as.numeric(ccp_i[s_eq, ] %*% P_rows)
        s_eq <- sample.int(S_i, 1L, prob = pmax(next_probs, 0))
        discount <- discount * beta
      }

      # Deviation: one-period deviation to each action, then follow equilibrium.
      dev_contrib <- rep(-Inf, th_dim)
      for (a_dev in seq_len(K)) {
        s_dev    <- s_cur
        discount <- 1.0
        path_contrib <- numeric(th_dim)

        for (tt in seq_len(T_sim)) {
          ccp_use <- if (tt == 1L) {
            one_hot <- matrix(0.0, nrow = S_i, ncol = K)
            one_hot[, a_dev] <- 1.0
            one_hot
          } else {
            ccp_i
          }
          for (d_idx in seq_len(th_dim)) {
            e_d    <- numeric(th_dim)
            e_d[d_idx] <- 1.0
            u_basis <- tryCatch(
              .base_util_from_fn(fn_i, e_d, S_i, K),
              error = function(e) matrix(0.0, S_i, K)
            )
            path_contrib[d_idx] <- path_contrib[d_idx] +
              discount * sum(ccp_use[s_dev, ] * u_basis[s_dev, ])
          }

          if (tt == 1L) {
            next_probs_dev <- P_d[[a_dev]][s_dev, ]
          } else {
            P_rows <- do.call(rbind, lapply(P_d, function(Pa) Pa[s_dev, ]))
            next_probs_dev <- as.numeric(ccp_i[s_dev, ] %*% P_rows)
          }
          s_dev <- sample.int(S_i, 1L, prob = pmax(next_probs_dev, 0))
          discount <- discount * beta
        }

        dev_contrib <- pmax(dev_contrib, path_contrib)
      }

      M_eq[sim_idx,  ] <- eq_contrib
      M_dev[sim_idx, ] <- dev_contrib
    }

    # Solve (M_eq - M_dev) theta = 0 via OLS with intercept suppressed
    M_diff <- M_eq - M_dev
    y_zero <- numeric(n_sim)

    # Only solve if M_diff has rank >= th_dim; otherwise return theta_init
    rank_check <- tryCatch(
      qr(M_diff)$rank,
      error = function(e) 0L
    )

    if (rank_check >= th_dim) {
      theta_bbl <- tryCatch(
        {
          fit <- stats::lm.fit(M_diff, y_zero)
          fit$coefficients
        },
        error = function(e) theta_init[[nm]]
      )
      # Homogeneous system: lm.fit(..., y = 0) always returns zero for scalar
      # theta.  Fallback for th_dim == 1: cross-moment projection of eq vs
      # deviation path bases (Me ~ Md without intercept).
      if (th_dim == 1L &&
          (length(theta_bbl) == 0L || !is.finite(theta_bbl[1L]) ||
           abs(theta_bbl[1L]) < 1e-10)) {
        md <- as.numeric(M_dev)
        me <- as.numeric(M_eq)
        ok <- abs(md) > .Machine$double.eps
        if (any(ok)) {
          theta_bbl[1L] <- sum(md[ok] * me[ok]) / sum(md[ok]^2)
        }
      }
    } else {
      theta_bbl <- theta_init[[nm]]
    }

    # Store with original names
    if (!is.null(names(theta_init[[nm]]))) {
      names(theta_bbl) <- names(theta_init[[nm]])
    }

    theta_list[[nm]]  <- theta_bbl
    bbl_moments[[nm]] <- list(M_eq = M_eq, M_dev = M_dev, M_diff = M_diff)
  }

  list(
    theta       = theta_list,
    ccps        = ccp_list,
    loglik      = NA_real_,
    converged   = TRUE,   # BBL is non-iterative
    bbl_moments = bbl_moments
  )
}


# ── check_equilibrium ─────────────────────────────────────────────────────────

#' Verify best-response conditions at an estimated MPE
#'
#' @description
#' For each agent, computes the maximum deviation from the best-response CCP
#' implied by the estimated payoff parameters and the estimated CCPs of all
#' other agents.  An estimated equilibrium should have `max_dev < tol`.
#'
#' @param result  A `ddcm_game` object from [ddcm_game()], or any named list
#'   with elements `theta`, `ccps`, `game`, `agent_state_spaces`,
#'   `agent_transitions`.
#' @param tol     Numeric scalar.  Tolerance for the max-deviation check.
#'   Default `1e-4`.
#'
#' @return A named list:
#' \describe{
#'   \item{`max_dev`}{Named numeric vector — per-agent maximum CCP deviation.}
#'   \item{`is_equilibrium`}{Logical — all deviations are below `tol`.}
#'   \item{`tol`}{The tolerance used.}
#' }
#'
#' @export
check_equilibrium <- function(result, tol = 1e-4) {
  game        <- result$game
  theta_list  <- result$theta
  ccp_est     <- result$ccps
  agent_P     <- result$agent_transitions
  agent_ss    <- result$agent_state_spaces

  check_game(game)
  agent_names <- game$agent_names
  K    <- length(game$action_sets[[1L]])
  beta <- game$beta

  max_dev <- vapply(agent_names, function(nm) {
    S_i  <- agent_ss[[nm]]$n_states
    P_i  <- agent_P[[nm]]
    fn_i <- game$payoff_fns[[nm]]
    th_i <- theta_list[[nm]]

    util_i <- tryCatch(
      .base_util_from_fn(fn_i, th_i, S_i, K),
      error = function(e) matrix(0.0, S_i, K)
    )

    V_i    <- .agent_value_from_ccp(util_i, P_i, ccp_est[[nm]], beta, S_i)
    P_dense <- .as_dense_P(P_i)
    EV_i    <- do.call(cbind, lapply(P_dense, function(Pa) as.numeric(Pa %*% V_i)))
    v_i     <- util_i + beta * EV_i

    br_ccp  <- .logit_ccp(v_i)
    max(abs(br_ccp - ccp_est[[nm]]))
  }, numeric(1L))

  list(
    max_dev        = max_dev,
    is_equilibrium = all(max_dev < tol),
    tol            = tol
  )
}


# ── equilibrium_ccps ──────────────────────────────────────────────────────────

#' Extract per-agent CCP matrices from a fitted game model
#'
#' @param x A `ddcm_game` object from [ddcm_game()].
#'
#' @return A named list of S × K numeric matrices, one per agent.
#'
#' @export
equilibrium_ccps <- function(x) {
  if (!inherits(x, "ddcm_game")) {
    stop_ddcm("`x` must be a `ddcm_game` object from ddcm_game().")
  }
  x$ccps
}
