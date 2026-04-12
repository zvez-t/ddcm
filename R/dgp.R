# Structural Synthetic-Data Laboratory -- Extension 4b.
#
# Provides first-class DGP (Data-Generating Process) specifications designed
# for pre-estimation experimentation, Monte Carlo estimator comparisons, power
# studies, and assumption stress-tests.
#
# Main user-facing functions:
#   new_dgp()           -- declare a structural DGP specification
#   solve_dgp()         -- Bellman-solve + compute policy + stationary dist
#   simulate_dgp()      -- generate synthetic agent-period panel paths
#   perturb_dgp()       -- inject controlled assumption violations
#   monte_carlo_study() -- repeated generate-and-estimate experiment
#   as_dgp()            -- create a DGP spec from a fitted "ddcm" object
#
# Internal helpers (not exported):
#   .coerce_transitions()     -- coerce list of matrices to ddcm_transitions
#   .check_initial_dist()     -- validate initial_dist argument
#   .check_obs_design()       -- validate obs_design list
#   .compute_stationary()     -- compute stationary distribution of CCP-mixed chain
#   .apply_obs_design()       -- apply observation-layer perturbations to panel data
#   .dgp_minimal_ss()         -- build minimal state_space for formula utilities


# -- Internal helpers ----------------------------------------------------------

# Coerce a list of matrices to a ddcm_transitions object.
.coerce_transitions <- function(x) {
  if (inherits(x, "ddcm_transitions")) return(x)

  if (is.list(x) && length(x) > 0L && !is.null(names(x))) {
    K  <- length(x)
    al <- names(x)

    # Coerce each element to a dgCMatrix
    P <- lapply(x, function(m) {
      if (inherits(m, "sparseMatrix")) return(methods::as(m, "CsparseMatrix"))
      methods::as(Matrix::Matrix(as.matrix(m), sparse = TRUE), "CsparseMatrix")
    })

    dims <- vapply(P, function(m) nrow(m), integer(1L))
    if (length(unique(dims)) != 1L) {
      stop_ddcm(
        "All transition matrices in `transitions` must have the same number ",
        "of rows (states)."
      )
    }
    S <- dims[1L]

    return(structure(
      P,
      class         = c("ddcm_transitions", "ddcm_transition", "list"),
      n_states      = as.integer(S),
      n_actions     = as.integer(K),
      action_levels = al
    ))
  }

  stop_ddcm(
    "`transitions` must be a `ddcm_transitions` object (from ",
    "estimate_transitions()) or a named list of S \u00d7 S matrices ",
    "(one matrix per action)."
  )
}

# Validate the initial_dist argument.
.check_initial_dist <- function(initial_dist, S) {
  if (is.character(initial_dist) && length(initial_dist) == 1L) {
    return(match.arg(initial_dist, c("ergodic", "uniform")))
  }
  if (is.numeric(initial_dist) && length(initial_dist) == S &&
      !anyNA(initial_dist) && all(initial_dist >= 0)) {
    s <- sum(initial_dist)
    if (s <= 0) stop_ddcm("`initial_dist` numeric vector must have positive sum.")
    return(initial_dist / s)   # normalise
  }
  stop_ddcm(
    '`initial_dist` must be "ergodic", "uniform", or a numeric probability ',
    "vector of length S = ", S, "."
  )
}

# Validate the obs_design list.
.check_obs_design <- function(obs, S, K) {
  if (!is.list(obs)) stop_ddcm("`obs_design` must be a named list or NULL.")

  valid_keys <- c("measurement_error", "action_misclass",
                  "missing_rate", "unmodelled_hetero")
  bad <- setdiff(names(obs), valid_keys)
  if (length(bad) > 0L) {
    stop_ddcm(
      "Unknown obs_design field(s): ", paste(bad, collapse = ", "), ". ",
      "Valid fields: ", paste(valid_keys, collapse = ", "), "."
    )
  }

  me <- obs[["measurement_error"]]
  if (!is.null(me)) {
    if (!is.numeric(me) || length(me) != 1L || me < 0 || me >= 1) {
      stop_ddcm("`obs_design$measurement_error` must be a number in [0, 1).")
    }
  }

  ac <- obs[["action_misclass"]]
  if (!is.matrix(ac) && !is.null(ac)) {
    stop_ddcm("`obs_design$action_misclass` must be a K \u00d7 K numeric matrix or NULL.")
  }
  if (is.matrix(ac)) {
    if (!isTRUE(all.equal(dim(ac), c(K, K)))) {
      stop_ddcm("`obs_design$action_misclass` must be a ", K, " \u00d7 ", K, " matrix.")
    }
    if (any(ac < 0)) stop_ddcm("`obs_design$action_misclass` must have non-negative entries.")
    row_sums <- rowSums(ac)
    if (!isTRUE(all.equal(row_sums, rep(1.0, K), tolerance = 1e-8))) {
      stop_ddcm("`obs_design$action_misclass` rows must sum to 1.")
    }
  }

  mr <- obs[["missing_rate"]]
  if (!is.null(mr)) {
    if (!is.numeric(mr) || length(mr) != 1L || mr < 0 || mr >= 1) {
      stop_ddcm("`obs_design$missing_rate` must be a number in [0, 1).")
    }
  }

  uh <- obs[["unmodelled_hetero"]]
  if (!is.null(uh)) {
    if (!is.numeric(uh) || length(uh) != 1L || uh < 0) {
      stop_ddcm("`obs_design$unmodelled_hetero` must be a non-negative number.")
    }
  }

  invisible(NULL)
}

# Compute the stationary distribution of the CCP-weighted Markov chain.
# ccp: S x K matrix of conditional choice probabilities.
# P  : ddcm_transitions object (list of K S x S sparse matrices).
.dgp_minimal_ss <- function(S) {
  states <- data.table::data.table(state_id = seq_len(S), n_obs = 1L)
  structure(
    list(n_states = S, states = states, grid = seq_len(S)),
    class = "ddcm_space"
  )
}

# Apply the observation-layer perturbations to a simulated panel.
# data: data.table with columns state_id (int), action (character).
# obs_design: validated obs_design list.
# S, K: number of states and actions.
# action_levels: character vector of K action labels.
# Returns data.table with obs_state_id and obs_action columns added.
# -- new_dgp -------------------------------------------------------------------

#' Declare a structural DGP for synthetic data generation
#'
#' Creates a named, validated structural Data-Generating Process (DGP)
#' specification from primitives: a utility function, true parameters,
#' transition law, discount factor, and error distribution.  The DGP is *not*
#' solved until [solve_dgp()] is called; this keeps construction cheap.
#'
#' @param util_fn Per-period flow utility.  The same three specification styles
#'   accepted by [ddcm()] are supported:
#'   \describe{
#'     \item{Function}{`function(theta, S, K)` returning an S x K numeric
#'       matrix.  This is the most natural form for structural DGPs.}
#'     \item{Formula}{A single formula (e.g. `~ 0 + state_id`).  Requires
#'       `state_space` to be provided.}
#'     \item{Named list of per-action formulas}{e.g.
#'       `list(maintain = ~ 0 + state_id, replace = ~ 1)`.  Requires
#'       `state_space`.}
#'   }
#' @param theta Named numeric vector of structural parameters -- the "ground
#'   truth" used to generate data.
#' @param transitions A `ddcm_transitions` object (as returned by
#'   [estimate_transitions()]) or a named list of \eqn{S \times S} matrices
#'   (sparse or dense), one per action.
#' @param beta Discount factor in [0, 1).
#' @param error_dist Character scalar or [make_error_dist()] object.  Controls
#'   the private-information shock distribution.  Default `"ev1"`.
#' @param initial_dist Initial-state distribution used by [simulate_dgp()].
#'   One of `"ergodic"` (default, draws from the CCP-induced stationary
#'   distribution), `"uniform"` (uniform over states), or a numeric
#'   probability vector of length S.
#' @param obs_design Optional named list specifying an observation-layer
#'   transformation applied to latent trajectories when [simulate_dgp()] is
#'   called.  See [simulate_dgp()] for supported fields:
#'   `measurement_error`, `action_misclass`, `missing_rate`,
#'   `unmodelled_hetero`.
#' @param error_sep Logical.  `TRUE` (default) assumes additive-separable
#'   utility.  `FALSE` activates the non-separable Monte Carlo Bellman path.
#' @param n_sim_draws Positive integer.  Simulation draws used by the
#'   non-separable Bellman path.  Default `500L`.
#' @param shock_process Optional shock-process specification used when
#'   `error_sep = FALSE`.
#' @param state_space Optional list returned by [build_state_space()], required
#'   only when `util_fn` is a formula or named list of formulas.  When
#'   `util_fn` is a plain function, `state_space` is ignored.
#'
#' @return An unsolved object of class `"ddcm_dgp"`.  Call [solve_dgp()] to
#'   populate `$V`, `$ccp`, and `$stationary_dist`.
#'
#' @seealso [solve_dgp()], [simulate_dgp()], [perturb_dgp()],
#'   [monte_carlo_study()], [as_dgp()]
#'
#' @examples
#' \dontrun{
#' # Bus-replacement DGP: 10 mileage states, 2 actions.
#' P_maintain <- Matrix::bandSparse(10, 10, k = 1,       # always advance
#'   diagonals = list(c(rep(0.7, 9)), c(rep(0.3, 9))))
#' P_maintain[10, 10] <- 1
#' P_replace  <- Matrix::sparseMatrix(1:10, rep(1L, 10), dims = c(10, 10))
#' P_list <- list(maintain = P_maintain, replace = P_replace)
#'
#' util_bus <- function(theta, S, K) {
#'   cbind(theta["cost"] * seq_len(S), rep(theta["cost"] + theta["RC"], S))
#' }
#'
#' dgp <- new_dgp(
#'   util_fn    = util_bus,
#'   theta      = c(cost = -0.08, RC = -9.0),
#'   transitions = P_list,
#'   beta       = 0.9
#' )
#'
#' dgp <- solve_dgp(dgp)
#' syn <- simulate_dgp(dgp, n_agents = 200, n_periods = 60)
#' }
#'
#' @export
new_dgp <- function(util_fn,
                    theta,
                    transitions,
                    beta,
                    error_dist   = "ev1",
                    initial_dist = "ergodic",
                    obs_design   = NULL,
                    error_sep    = TRUE,
                    n_sim_draws  = 500L,
                    shock_process = NULL,
                    state_space  = NULL) {
  # -- Validate ----------------------------------------------------------------
  check_util_spec(util_fn)

  if (!is.numeric(theta) || length(theta) < 1L) {
    stop_ddcm("`theta` must be a non-empty numeric vector.")
  }
  beta       <- check_discount(beta)
  error_dist <- check_error_dist(error_dist)
  n_sim_draws <- check_positive_integer(n_sim_draws, "n_sim_draws")
  trans      <- .coerce_transitions(transitions)

  S             <- attr(trans, "n_states")
  K             <- attr(trans, "n_actions")
  action_levels <- attr(trans, "action_levels")

  initial_dist <- .check_initial_dist(initial_dist, S)
  if (!is.null(obs_design)) .check_obs_design(obs_design, S, K)

  # Convert utility spec to a standard function
  spec_type <- check_util_spec(util_fn)
  if (spec_type == "function") {
    util_fn_std <- util_fn
  } else {
    # Formula or list: require a state_space
    if (is.null(state_space)) {
      message(
        "[ddcm] new_dgp: building a minimal state space (state_id = 1:",
        S, ") for formula utility.  For richer features, supply `state_space`."
      )
      state_space <- .dgp_minimal_ss(S)
    }
    util_fn_std <- make_util_fn(util_fn, state_space, names(theta), action_levels)
  }

  structure(
    list(
      util_fn       = util_fn_std,
      theta         = theta,
      transitions   = trans,
      beta          = beta,
      error_dist    = error_dist,
      error_sep     = error_sep,
      n_sim_draws   = n_sim_draws,
      shock_process = shock_process,
      initial_dist  = initial_dist,
      obs_design    = obs_design,
      n_states      = S,
      n_actions     = K,
      action_levels = action_levels,
      solved        = FALSE,
      V             = NULL,
      ccp           = NULL,
      stationary_dist = NULL
    ),
    class = "ddcm_dgp"
  )
}


# -- solve_dgp -----------------------------------------------------------------

#' Solve the Bellman equation for a structural DGP
#'
#' Runs the Bellman contraction to convergence, storing the value function, the
#' conditional choice probabilities (CCPs / policy), and the ergodic stationary
#' distribution of the CCP-induced Markov chain in the returned DGP object.
#'
#' @param dgp A `"ddcm_dgp"` object created by [new_dgp()].
#' @param tol Numeric.  Bellman convergence tolerance.  Default `1e-10`.
#' @param max_iter Integer.  Maximum Bellman iterations.  Default `10000L`.
#' @param inner_algo Character.  Inner-loop algorithm for `bellman_operator()`.
#'   Default `"auto"`.
#' @param engine Character.  Compute engine: `"auto"`, `"cpp"`, or `"r"`.
#'   Default `"auto"`.
#' @param opts Optional [bellman_opts()] object.  When supplied, provides
#'   defaults for `tol`, `max_iter`, `inner_algo`, and `engine`; any
#'   explicitly named argument still takes precedence.
#' @param ... Additional arguments passed to [bellman_operator()].
#'
#' @return The `"ddcm_dgp"` object with `$V`, `$ccp`, `$stationary_dist`,
#'   `$iter`, `$converged`, and `$solved = TRUE` populated.
#'
#' @seealso [new_dgp()], [simulate_dgp()]
#'
#' @export
solve_dgp <- function(dgp, tol = 1e-10, max_iter = 10000L,
                      inner_algo = "auto", engine = "auto",
                      opts = NULL, ...) {
  if (!inherits(dgp, "ddcm_dgp")) {
    stop_ddcm("`dgp` must be a `\"ddcm_dgp\"` object from new_dgp().")
  }

  # Coalesce individual params and opts; individual named args take precedence
  if (is.null(opts)) {
    opts <- bellman_opts(tol = tol, max_iter = max_iter,
                         inner_algo = inner_algo, engine = engine)
  } else {
    if (!missing(tol))        opts$tol        <- tol
    if (!missing(max_iter))   opts$max_iter   <- as.integer(max_iter)
    if (!missing(inner_algo)) opts$inner_algo <- inner_algo
    if (!missing(engine))     opts$engine     <- engine
  }

  # Dispatch: solve each component DGP for mixture objects
  if (inherits(dgp, "ddcm_mixture_dgp")) {
    dgp$dgp_list <- lapply(dgp$dgp_list, function(d) {
      if (!d$solved) solve_dgp(d, opts = opts, ...)
      else d
    })
    dgp$solved <- TRUE
    return(dgp)
  }

  S    <- dgp$n_states
  K    <- dgp$n_actions
  util <- .base_util_from_fn(dgp$util_fn, dgp$theta, S, K)

  bel <- bellman_operator(
    util          = util,
    P             = dgp$transitions,
    beta          = dgp$beta,
    opts          = opts,
    error_sep     = dgp$error_sep %||% TRUE,
    n_sim_draws   = dgp$n_sim_draws %||% 500L,
    shock_process = dgp$shock_process,
    util_fn       = dgp$util_fn,
    theta         = dgp$theta,
    ...
  )

  stat_dist <- .compute_stationary(bel$ccp, dgp$transitions)

  dgp$V             <- bel$V
  dgp$ccp           <- bel$ccp
  dgp$stationary_dist <- stat_dist
  dgp$iter          <- bel$iter
  dgp$converged     <- bel$converged
  dgp$solved        <- TRUE

  dgp
}


