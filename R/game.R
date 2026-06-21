# Multi-Agent Framework / Dynamic Games
#
# Provides the game specification object and top-level estimator that wraps
# the equilibrium solvers in equilibrium.R.
#
# Architecture:
#   new_game()   – construct a validated ddcm_game_spec
#   check_game() – validate an existing ddcm_game_spec (called internally)
#   ddcm_game()  – top-level estimator dispatching to npl_game() / bbl_estimate()
#
# All three estimators (npl_game, bbl_estimate) live in equilibrium.R.
# S3 methods for "ddcm_game" objects live in methods_game.R.


# ── new_game ──────────────────────────────────────────────────────────────────

#' Specify a multi-agent dynamic game
#'
#' @description
#' Constructs a `ddcm_game_spec` object that bundles the structural
#' ingredients of an N-player dynamic game: the number of agents, their action
#' sets, utility closures, discount factor, and observability assumption.
#' Pass the result to [ddcm_game()] for estimation.
#'
#' @param n_agents    Positive integer.  Number of strategic agents.
#' @param action_sets Named list of length `n_agents`.  Each element is a
#'   numeric or integer vector giving the discrete actions available to that
#'   agent.  All agents must have the same number of actions (K); extend with
#'   padding if needed.
#' @param payoff_fns  Named list of utility closures, one per agent.  Each
#'   closure must accept `(theta, S, K)` and return an S × K numeric matrix of
#'   per-period utilities — the same convention as the single-agent `util_fn`.
#'   Names must match `names(action_sets)`.
#' @param beta        Numeric scalar in [0, 1).  Common discount factor applied
#'   to all agents.  Per-agent discount factors are not supported.
#' @param obs         Character scalar.  One of `"full"` (default, all agents
#'   observe the full joint state) or `"hetero"` (reserved for future use:
#'   each agent would observe only its own state plus aggregate state; not yet
#'   implemented in equilibrium solvers).
#'
#' @return An S3 object of class `"ddcm_game_spec"` with fields:
#' \describe{
#'   \item{`n_agents`}{Integer scalar.}
#'   \item{`agent_names`}{Character vector of agent names.}
#'   \item{`action_sets`}{Named list of action vectors.}
#'   \item{`payoff_fns`}{Named list of utility closures.}
#'   \item{`beta`}{Numeric scalar.}
#'   \item{`obs`}{Character scalar, `"full"` or `"hetero"`.}
#' }
#'
#' @seealso [ddcm_game()], [check_game()]
#' @export
new_game <- function(n_agents, action_sets, payoff_fns, beta,
                     obs = "full") {

  # ── Validate n_agents ──────────────────────────────────────────────────────
  check_positive_integer(n_agents, "n_agents")
  n_agents <- as.integer(n_agents)

  # ── Validate obs ───────────────────────────────────────────────────────────
  obs <- tryCatch(
    match.arg(obs, c("full", "hetero")),
    error = function(e) {
      stop_ddcm('`obs` must be "full" or "hetero". Got: "', obs, '".')
    }
  )

  if (identical(obs, "hetero")) {
    warning(
      '[ddcm] `obs = "hetero"` is not yet implemented; equilibrium solvers ',
      'assume full joint-state observability.',
      call. = FALSE
    )
  }

  # ── Validate action_sets ───────────────────────────────────────────────────
  if (!is.list(action_sets) || length(action_sets) != n_agents) {
    stop_ddcm(
      "`action_sets` must be a list of length `n_agents` (", n_agents, ")."
    )
  }
  if (is.null(names(action_sets)) || any(nchar(names(action_sets)) == 0L)) {
    stop_ddcm("`action_sets` must be a named list (one name per agent).")
  }
  for (nm in names(action_sets)) {
    acts <- action_sets[[nm]]
    if (!is.numeric(acts) && !is.integer(acts)) {
      stop_ddcm(
        "`action_sets[['", nm, "']]` must be a numeric or integer vector."
      )
    }
    if (length(acts) < 1L) {
      stop_ddcm(
        "`action_sets[['", nm, "']]` must have at least one action."
      )
    }
  }

  # All agents must have the same number of actions
  K_per_agent <- vapply(action_sets, length, integer(1L))
  if (length(unique(K_per_agent)) != 1L) {
    stop_ddcm(
      "All agents must have the same number of actions. Got: ",
      paste(names(action_sets), K_per_agent, sep = "=", collapse = ", "), "."
    )
  }

  # ── Validate payoff_fns ────────────────────────────────────────────────────
  if (!is.list(payoff_fns) || length(payoff_fns) != n_agents) {
    stop_ddcm(
      "`payoff_fns` must be a list of length `n_agents` (", n_agents, ")."
    )
  }
  if (is.null(names(payoff_fns))) {
    stop_ddcm("`payoff_fns` must be a named list (one name per agent).")
  }
  # Align names
  if (!identical(sort(names(action_sets)), sort(names(payoff_fns)))) {
    stop_ddcm(
      "`payoff_fns` names must match `action_sets` names.\n",
      "  action_sets: ", paste(names(action_sets), collapse = ", "), "\n",
      "  payoff_fns : ", paste(names(payoff_fns),  collapse = ", ")
    )
  }
  for (nm in names(payoff_fns)) {
    if (!is.function(payoff_fns[[nm]])) {
      stop_ddcm(
        "`payoff_fns[['", nm, "']]` must be a function(theta, S, K)."
      )
    }
  }

  # ── Validate beta ──────────────────────────────────────────────────────────
  check_discount(beta)

  structure(
    list(
      n_agents    = n_agents,
      agent_names = names(action_sets),
      action_sets = action_sets,
      payoff_fns  = payoff_fns,
      beta        = beta,
      obs         = obs
    ),
    class = "ddcm_game_spec"
  )
}


# ── check_game ────────────────────────────────────────────────────────────────

#' Validate a game specification object
#'
#' Called internally by [ddcm_game()] before estimation.  Users can also call
#' it manually to verify a game spec prior to running potentially slow
#' optimisations.
#'
#' @param game A `"ddcm_game_spec"` object from [new_game()].
#'
#' @return Invisibly returns `game` if valid; throws a `ddcm_error` otherwise.
#'
#' @export
check_game <- function(game) {
  if (!inherits(game, "ddcm_game_spec")) {
    stop_ddcm("`game` must be a `ddcm_game_spec` object from new_game().")
  }
  # Structural consistency checks already performed in new_game(); here we
  # simply re-verify the class and required fields.
  required <- c("n_agents", "agent_names", "action_sets", "payoff_fns",
                "beta", "obs")
  missing_fields <- setdiff(required, names(game))
  if (length(missing_fields) > 0L) {
    stop_ddcm(
      "game spec is missing required fields: ",
      paste(missing_fields, collapse = ", "), "."
    )
  }
  invisible(game)
}


# ── print.ddcm_game_spec ──────────────────────────────────────────────────────

#' Print a game specification
#'
#' @param x   A `"ddcm_game_spec"` object.
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.ddcm_game_spec <- function(x, ...) {
  K <- length(x$action_sets[[1L]])
  cat(sprintf("<ddcm_game_spec>  %d-player game\n", x$n_agents))
  cat(sprintf("  Agents   : %s\n", paste(x$agent_names, collapse = ", ")))
  cat(sprintf("  Actions  : %d per agent\n", K))
  cat(sprintf("  Beta     : %.4f\n", x$beta))
  cat(sprintf("  Obs type : %s\n", x$obs))
  invisible(x)
}


# ── ddcm_game ─────────────────────────────────────────────────────────────────

#' Estimate a multi-agent dynamic game model
#'
#' @description
#' Top-level estimator for N-player Markov Perfect Equilibrium (MPE) models.
#' Dispatches to the NPL-game two-step estimator (Aguirregabiria & Mira, 2007)
#' or the BBL linear regression estimator (Bajari, Benkard & Levin, 2007)
#' depending on `algorithm`.
#'
#' @section Estimation algorithms:
#' \describe{
#'   \item{`"npl_game"` (default)}{Two-step Nested Pseudo-Likelihood for
#'     dynamic games.  Estimates per-agent CCPs non-parametrically from the
#'     data, then maximises each agent's pseudo-likelihood holding the other
#'     agents' CCPs fixed; iterates until all agents converge.}
#'   \item{`"bbl"`}{Bajari-Benkard-Levin (2007) forward-simulation estimator.
#'     Constructs linear moment conditions from forward-simulated payoffs and
#'     solves via OLS.  Computationally cheaper; less efficient.}
#' }
#'
#' @param data         A `data.frame` or `data.table` with columns for each
#'   agent's state and action.  Must include a `time_var` for transition
#'   estimation and, when `id_var` is specified, a panel identifier.
#' @param game         A `ddcm_game_spec` from [new_game()].
#' @param agent_state_vars Named list (one character vector per agent) giving
#'   state variable column names in `data`.
#' @param agent_action_vars Named list (one character scalar per agent) giving
#'   action column names in `data`.
#' @param theta_init  Named list (one numeric vector per agent) of starting
#'   values for parameter optimisation.  Names must match `game$agent_names`.
#' @param algorithm   Character.  `"npl_game"` (default) or `"bbl"`.
#' @param npl_iter    Positive integer.  Number of NPL outer iterations.
#'   Ignored for `"bbl"`.  Default `5L`.
#' @param n_sim       Positive integer.  Forward-simulation draws used by
#'   `"bbl"`.  Ignored for `"npl_game"`.  Default `500L`.
#' @param id_var      Character scalar or `NULL`.  Panel unit identifier.
#' @param time_var    Character scalar or `NULL`.  Time index column.
#' @param lower       Numeric vector or named list of per-agent lower bounds.
#'   Default `-Inf`.
#' @param upper       Numeric vector or named list of per-agent upper bounds.
#'   Default `+Inf`.
#' @param control     Named list of [stats::nlminb()] control parameters.
#' @param opts        A [bellman_opts()] object; passed to the inner Bellman
#'   solver inside each agent's pseudo-likelihood.
#' @param parallel    Logical.  When `TRUE`, agents are solved in parallel
#'   using the `future` and `future.apply` packages (both must be installed).
#'   Default `FALSE`.
#' @param bbl_seed    Integer random seed for `"bbl"` forward simulation.
#'   Default `42L`.
#'
#' @return A `ddcm_game` S3 object.  Key fields:
#' \describe{
#'   \item{`theta`}{Named list of per-agent parameter vectors.}
#'   \item{`ccps`}{Named list of per-agent S × K CCP matrices.}
#'   \item{`loglik`}{Numeric scalar — total pseudo-log-likelihood (NPL only).}
#'   \item{`converged`}{Logical — did the equilibrium CCP iterations converge?}
#'   \item{`game`}{The input `ddcm_game_spec`.}
#'   \item{`algorithm`}{Character — `"npl_game"` or `"bbl"`.}
#'   \item{`joint_state_space`}{The `ddcm_space` Cartesian-product state index.}
#' }
#'
#' @seealso [new_game()], [equilibrium_ccps()], [check_equilibrium()]
#' @export
ddcm_game <- function(data,
                      game,
                      agent_state_vars,
                      agent_action_vars,
                      theta_init,
                      algorithm  = "npl_game",
                      npl_iter   = 5L,
                      n_sim      = 500L,
                      id_var     = NULL,
                      time_var   = NULL,
                      lower      = -Inf,
                      upper      =  Inf,
                      control    = list(),
                      opts       = bellman_opts(),
                      parallel   = FALSE,
                      bbl_seed   = 42L) {

  # ── Optional dependency guards ──────────────────────────────────────────────
  if (isTRUE(parallel)) {
    if (!requireNamespace("future", quietly = TRUE)) {
      stop_ddcm(
        'Package "future" is required for parallel game solving. ',
        'Install it with: install.packages("future")'
      )
    }
    if (!requireNamespace("future.apply", quietly = TRUE)) {
      stop_ddcm(
        'Package "future.apply" is required for parallel game solving. ',
        'Install it with: install.packages("future.apply")'
      )
    }
  }

  # ── Validate inputs ─────────────────────────────────────────────────────────
  check_game(game)
  algorithm <- tryCatch(
    match.arg(algorithm, c("npl_game", "bbl")),
    error = function(e) {
      stop_ddcm('`algorithm` must be "npl_game" or "bbl". Got: "', algorithm, '".')
    }
  )
  npl_iter <- check_positive_integer(npl_iter, "npl_iter")
  n_sim    <- check_positive_integer(n_sim,    "n_sim")

  data <- check_data(data)
  agent_names <- game$agent_names
  N <- game$n_agents

  # ── Validate per-agent variable lists ──────────────────────────────────────
  for (nm in agent_names) {
    if (is.null(agent_state_vars[[nm]])) {
      stop_ddcm("No state variables specified for agent '", nm, "'.")
    }
    if (is.null(agent_action_vars[[nm]])) {
      stop_ddcm("No action variable specified for agent '", nm, "'.")
    }
    if (is.null(theta_init[[nm]])) {
      stop_ddcm("No starting values (theta_init) specified for agent '", nm, "'.")
    }
  }

  # ── Per-agent bounds: expand scalar to list if needed ─────────────────────
  if (!is.list(lower)) lower <- stats::setNames(rep(list(lower), N), agent_names)
  if (!is.list(upper)) upper <- stats::setNames(rep(list(upper), N), agent_names)

  # ── Build per-agent state spaces ────────────────────────────────────────────
  agent_ss <- lapply(agent_names, function(nm) {
    build_state_space(data, state_vars = agent_state_vars[[nm]])
  })
  names(agent_ss) <- agent_names

  # Merge per-agent state_ids back into data
  for (nm in agent_names) {
    sid_col <- paste0(nm, "_state_id")
    data[, (sid_col) := agent_ss[[nm]]$data$state_id]
  }

  # ── Joint state space ───────────────────────────────────────────────────────
  jss <- build_joint_state_space(agent_ss)

  # ── Per-agent transition matrices ───────────────────────────────────────────
  agent_P <- lapply(agent_names, function(nm) {
    sid_col <- paste0(nm, "_state_id")
    estimate_transitions(
      dt         = data,
      state_var  = sid_col,
      action_var = agent_action_vars[[nm]],
      id_var     = id_var,
      time_var   = time_var,
      n_states   = agent_ss[[nm]]$n_states
    )
  })
  names(agent_P) <- agent_names

  # ── Dispatch to equilibrium solver ─────────────────────────────────────────
  if (algorithm == "npl_game") {
    result <- npl_game(
      data             = data,
      game             = game,
      agent_ss         = agent_ss,
      agent_P          = agent_P,
      agent_state_vars = agent_state_vars,
      agent_action_vars= agent_action_vars,
      theta_init       = theta_init,
      npl_iter         = npl_iter,
      lower            = lower,
      upper            = upper,
      control          = control,
      opts             = opts,
      parallel         = parallel
    )
  } else {
    result <- bbl_estimate(
      data             = data,
      game             = game,
      agent_ss         = agent_ss,
      agent_P          = agent_P,
      agent_state_vars = agent_state_vars,
      agent_action_vars= agent_action_vars,
      theta_init       = theta_init,
      n_sim            = n_sim,
      lower            = lower,
      upper            = upper,
      seed             = bbl_seed
    )
  }

  .new_ddcm_game(
    result = result,
    game = game,
    algorithm = algorithm,
    joint_state_space = jss,
    agent_state_spaces = agent_ss,
    agent_transitions = agent_P,
    n_agents = N,
    agent_names = agent_names
  )
}
