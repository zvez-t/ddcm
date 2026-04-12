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
.compute_stationary <- function(ccp, P) {
  S <- nrow(ccp)
  K <- ncol(ccp)

  # Mixed transition matrix: M[s, s'] = sum_k ccp[s,k] * P[[k]][s,s']
  M <- matrix(0.0, S, S)
  for (k in seq_len(K)) {
    M <- M + as.matrix(P[[k]]) * ccp[, k]
  }
  # Fix any zero-sum rows (states never visited under the optimal policy)
  rs <- rowSums(M)
  if (any(rs == 0)) M[rs == 0, ] <- 1.0 / S

  # Left eigenvector corresponding to eigenvalue 1 of M
  # i.e. right eigenvector of t(M)
  ev  <- eigen(t(M), symmetric = FALSE)
  idx <- which.min(abs(ev$values - 1.0))
  mu  <- Re(ev$vectors[, idx])
  mu  <- abs(mu)
  if (sum(mu) == 0) mu <- rep(1.0 / S, S)
  mu / sum(mu)
}

# Build a minimal synthetic state_space for formula/list utility specs
# when no real state_space is available.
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
.apply_obs_design <- function(data, obs_design, S, K, action_levels) {
  n   <- nrow(data)
  obs <- data.table::copy(data)

  obs[, c("obs_state_id", "obs_action") := .(state_id, action)]

  # (1) State measurement error: shift state index by +/-1 with probability p
  me <- obs_design[["measurement_error"]]
  if (!is.null(me) && me > 0) {
    flip   <- stats::runif(n) < me
    dir    <- sample(c(-1L, 1L), n, replace = TRUE)
    s_new  <- obs$obs_state_id + as.integer(flip) * dir
    s_new  <- pmax(1L, pmin(S, s_new))
    obs[, "obs_state_id" := s_new]
  }

  # (2) Action misclassification: draw observed action from misclass matrix
  ac <- obs_design[["action_misclass"]]
  if (!is.null(ac)) {
    true_idx <- match(obs$obs_action, action_levels)
    obs_idx  <- vapply(true_idx, function(k) {
      if (is.na(k)) return(1L)
      sample.int(K, 1L, prob = ac[k, ])
    }, integer(1L))
    obs[, "obs_action" := action_levels[obs_idx]]
  }

  # (3) Missing-at-random: drop rows with probability missing_rate
  mr <- obs_design[["missing_rate"]]
  if (!is.null(mr) && mr > 0) {
    keep <- stats::runif(n) >= mr
    obs  <- obs[keep, ]
  }

  obs
}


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


# -- simulate_dgp --------------------------------------------------------------

#' Generate synthetic panel data from a structural DGP
#'
#' Forward-simulates `n_agents` independent agents over `burn_in + n_periods`
#' periods by drawing actions from the structural CCP and next states from the
#' structural transition matrices.  An optional observation-layer
#' (`obs_design`) can inject measurement error, action misclassification, or
#' missing data to produce datasets that violate the maintained assumptions of
#' the structural estimator.
#'
#' @param dgp A `"ddcm_dgp"` object.  If `dgp$solved == FALSE`,
#'   [solve_dgp()] is called automatically.
#' @param n_agents Positive integer.  Number of agents to simulate.
#'   Default `200L`.
#' @param n_periods Positive integer.  Number of periods to record per agent
#'   (after burn-in).  Default `60L`.
#' @param burn_in Non-negative integer.  Number of periods to discard before
#'   recording begins (initialises the chain near its stationary distribution).
#'   Default `50L`.
#' @param obs_design Optional named list of observation-layer perturbations.
#'   Overrides `dgp$obs_design` when non-`NULL`.  Supported fields:
#'   \describe{
#'     \item{`measurement_error`}{Numeric in [0, 1).  Each recorded state is
#'       shifted by +/-1 with this probability (bounded to \eqn{[1, S]}).}
#'     \item{`action_misclass`}{\eqn{K \times K} matrix.  Row \eqn{k} gives
#'       the conditional distribution of the observed action given the true
#'       action is \eqn{k}.}
#'     \item{`missing_rate`}{Numeric in [0, 1).  Each agent-period row is
#'       independently dropped with this probability.}
#'     \item{`unmodelled_hetero`}{Numeric \eqn{\geq 0}.  Standard deviation
#'       of iid Gaussian shocks added to each action's log-value before the
#'       action draw, generating agent-level preference heterogeneity not
#'       captured by the structural model.}
#'   }
#' @param seed Optional integer seed for reproducibility.
#' @param verbose Logical.  Print simulation progress.  Default `FALSE`.
#'
#' @return A `data.table` with class `c("ddcm_dgp_sim", "data.table",
#'   "data.frame")` and columns:
#'   \describe{
#'     \item{`agent_id`}{Integer agent identifier.}
#'     \item{`period`}{Integer period (1 to `n_periods`).}
#'     \item{`state_id`}{Integer true-state index (1 to S).}
#'     \item{`action`}{True action label.}
#'     \item{`obs_state_id`}{Observed state (may differ when
#'       `measurement_error > 0`; otherwise equals `state_id`).}
#'     \item{`obs_action`}{Observed action (may differ when
#'       `action_misclass` is supplied; otherwise equals `action`).}
#'   }
#'   Rows with `missing_rate > 0` are omitted entirely.  The returned object
#'   carries metadata as attributes: `n_agents`, `n_periods`, `theta`,
#'   `error_dist`, `obs_design`.
#'
#' @seealso [new_dgp()], [solve_dgp()], [monte_carlo_study()]
#'
#' @export
simulate_dgp <- function(dgp,
                         n_agents  = 200L,
                         n_periods = 60L,
                         burn_in   = 50L,
                         obs_design = NULL,
                         seed      = NULL,
                         verbose   = FALSE) {
  if (!inherits(dgp, "ddcm_dgp")) {
    stop_ddcm("`dgp` must be a `\"ddcm_dgp\"` object from new_dgp().")
  }

  # ── Dispatch: mixture DGP ─────────────────────────────────────────────────
  if (inherits(dgp, "ddcm_mixture_dgp")) {
    return(
      .simulate_mixture_dgp(
        dgp       = dgp,
        n_agents  = n_agents,
        n_periods = n_periods,
        burn_in   = burn_in,
        obs_design = obs_design,
        seed      = seed,
        verbose   = verbose
      )
    )
  }

  if (!dgp$solved) {
    if (verbose) message("[ddcm] simulate_dgp: calling solve_dgp() automatically.")
    dgp <- solve_dgp(dgp)
  }

  n_agents  <- check_positive_integer(n_agents,  "n_agents")
  n_periods <- check_positive_integer(n_periods, "n_periods")
  burn_in   <- as.integer(burn_in)
  if (burn_in < 0L) stop_ddcm("`burn_in` must be a non-negative integer.")

  # Resolve obs_design: argument overrides dgp$obs_design
  ods <- obs_design %||% dgp$obs_design

  S             <- dgp$n_states
  K             <- dgp$n_actions
  action_levels <- as.character(dgp$action_levels)
  ccp           <- dgp$ccp          # S x K
  theta         <- dgp$theta
  uh_sigma      <- if (!is.null(ods)) ods[["unmodelled_hetero"]] %||% 0 else 0

  if (!isTRUE(dgp$error_sep)) {
    shock_proc_use <- dgp$shock_process
    if (is.null(shock_proc_use)) {
      ed_type <- .error_dist_type(dgp$error_dist %||% "normal")
      shock_proc_use <- if (identical(ed_type, "nonsep") && is.list(dgp$error_dist)) {
        dgp$error_dist
      } else {
        list(type = "iid", dist = if (identical(ed_type, "ev1")) "ev1" else "normal")
      }
    }
    sim <- simulate_path_nonsep(
      P             = dgp$transitions,
      util_fn       = dgp$util_fn,
      theta         = dgp$theta,
      beta          = dgp$beta,
      V             = dgp$V,
      nsim          = n_agents,
      n_periods     = burn_in + n_periods,
      start_state   = NULL,
      shock_process = shock_proc_use,
      seed          = seed,
      action_levels = action_levels,
      return_shocks = FALSE
    )
    sim <- sim[period > burn_in]
    sim[, period := period - burn_in]
    data.table::setnames(sim, "sim_id", "agent_id")
    out <- data.table::as.data.table(sim)
    if (!is.null(ods)) {
      out <- .apply_obs_design(out, ods, S, K, action_levels)
    } else {
      out[, c("obs_state_id", "obs_action") := .(state_id, action)]
    }
    data.table::setattr(out, "n_agents",   n_agents)
    data.table::setattr(out, "n_periods",  n_periods)
    data.table::setattr(out, "theta",      theta)
    data.table::setattr(out, "error_dist", dgp$error_dist)
    data.table::setattr(out, "obs_design", ods)
    data.table::setattr(out, "class",
      c("ddcm_dgp_sim", "data.table", "data.frame")
    )
    return(out)
  }

  if (!is.null(seed)) set.seed(seed)

  # -- Pre-build dense transition matrices ------------------------------------
  P_dense <- lapply(dgp$transitions, function(mat) {
    m  <- as.matrix(mat)
    rs <- rowSums(m)
    m[rs == 0, ] <- 1.0 / S
    m / rowSums(m)
  })

  # -- Initial-state distribution ---------------------------------------------
  if (is.character(dgp$initial_dist)) {
    init_prob <- if (identical(dgp$initial_dist, "ergodic")) {
      dgp$stationary_dist
    } else {
      rep(1.0 / S, S)
    }
  } else {
    init_prob <- dgp$initial_dist
  }

  total_periods <- burn_in + n_periods
  n_rows        <- n_agents * n_periods
  agent_vec     <- integer(n_rows)
  period_vec    <- integer(n_rows)
  state_vec     <- integer(n_rows)
  action_vec    <- integer(n_rows)

  row_idx <- 1L

  for (i in seq_len(n_agents)) {
    # Draw starting state from initial distribution
    s <- sample.int(S, 1L, prob = init_prob)

    # Agent-level utility heterogeneity (added to log-values before softmax)
    agent_shift <- if (uh_sigma > 0) stats::rnorm(K, sd = uh_sigma) else rep(0.0, K)

    for (t_full in seq_len(total_periods)) {
      # CCP for this agent-state, possibly with heterogeneity noise
      ap <- ccp[s, ]
      if (uh_sigma > 0) {
        # Add Gaussian shifts to log-values before normalising
        log_ap         <- log(pmax(ap, .Machine$double.eps)) + agent_shift
        log_ap         <- log_ap - max(log_ap)
        ap             <- exp(log_ap) / sum(exp(log_ap))
      }
      a  <- sample.int(K, 1L, prob = ap)

      # Record if past burn-in
      if (t_full > burn_in) {
        t_rec              <- t_full - burn_in
        agent_vec[row_idx] <- i
        period_vec[row_idx] <- t_rec
        state_vec[row_idx]  <- s
        action_vec[row_idx] <- a
        row_idx            <- row_idx + 1L
      }

      # Transition to next state
      s <- sample.int(S, 1L, prob = P_dense[[a]][s, ])
    }
  }

  out <- data.table::data.table(
    agent_id = agent_vec,
    period   = period_vec,
    state_id = state_vec,
    action   = action_levels[action_vec]
  )

  # -- Apply observation-layer perturbations ---------------------------------
  if (!is.null(ods)) {
    out <- .apply_obs_design(out, ods, S, K, action_levels)
  } else {
    out[, c("obs_state_id", "obs_action") := .(state_id, action)]
  }

  # -- Attach metadata --------------------------------------------------------
  data.table::setattr(out, "n_agents",   n_agents)
  data.table::setattr(out, "n_periods",  n_periods)
  data.table::setattr(out, "theta",      theta)
  data.table::setattr(out, "error_dist", dgp$error_dist)
  data.table::setattr(out, "obs_design", ods)
  data.table::setattr(out, "class",
    c("ddcm_dgp_sim", "data.table", "data.frame")
  )
  out
}


# -- perturb_dgp ---------------------------------------------------------------

#' Inject controlled assumption violations into a DGP
#'
#' Returns a new `"ddcm_dgp"` object that is identical to `dgp` except that
#' its `obs_design` field is populated (or updated) with the specified
#' perturbations.  When the returned DGP is passed to [simulate_dgp()], the
#' generated data will reflect the violations, enabling misspecification
#' experiments where the researcher estimates an unperturbed structural model
#' on data generated under the perturbed DGP.
#'
#' @param dgp A `"ddcm_dgp"` object.
#' @param measurement_error Numeric in [0, 1).  Probability that a recorded
#'   state is shifted by +/-1.  Default `0` (no perturbation).
#' @param action_misclass \eqn{K \times K} numeric matrix or `NULL`.
#'   Row \eqn{k} gives the conditional distribution of the observed action
#'   given the true action is \eqn{k}.  `NULL` leaves the field unchanged.
#' @param missing_rate Numeric in [0, 1).  Per-observation dropout probability.
#'   Default `0`.
#' @param unmodelled_hetero Non-negative numeric.  Standard deviation of iid
#'   Gaussian utility shifts generating agent-level heterogeneity in the true
#'   DGP.  Default `0`.
#'
#' @return A `"ddcm_dgp"` object identical to `dgp` except for the updated
#'   `obs_design` field.
#'
#' @examples
#' \dontrun{
#' dgp_clean   <- solve_dgp(my_dgp)
#' dgp_noisy   <- perturb_dgp(dgp_clean, measurement_error = 0.1)
#' syn_clean   <- simulate_dgp(dgp_clean,  n_agents = 300, n_periods = 60)
#' syn_noisy   <- simulate_dgp(dgp_noisy,  n_agents = 300, n_periods = 60)
#' }
#'
#' @seealso [new_dgp()], [simulate_dgp()], [monte_carlo_study()]
#' @export
perturb_dgp <- function(dgp,
                        measurement_error   = 0,
                        action_misclass     = NULL,
                        missing_rate        = 0,
                        unmodelled_hetero   = 0) {
  if (!inherits(dgp, "ddcm_dgp")) {
    stop_ddcm("`dgp` must be a `\"ddcm_dgp\"` object from new_dgp().")
  }

  ods <- dgp$obs_design %||% list()

  if (measurement_error > 0)     ods[["measurement_error"]]  <- measurement_error
  if (!is.null(action_misclass)) ods[["action_misclass"]]    <- action_misclass
  if (missing_rate > 0)          ods[["missing_rate"]]       <- missing_rate
  if (unmodelled_hetero > 0)     ods[["unmodelled_hetero"]]  <- unmodelled_hetero

  if (length(ods) > 0L) {
    .check_obs_design(ods, dgp$n_states, dgp$n_actions)
  }

  dgp$obs_design <- if (length(ods) == 0L) NULL else ods
  dgp
}


# -- monte_carlo_study ---------------------------------------------------------

#' Run a repeated generate-and-estimate Monte Carlo study
#'
#' For each replication, generates a fresh synthetic panel from `dgp` using
#' [simulate_dgp()], then runs every estimator in `estimators` on the
#' generated data via [ddcm()].  Collects the parameter estimates, log-
#' likelihoods, and convergence flags for summary comparison.
#'
#' @param dgp A `"ddcm_dgp"` object (must be solved; [solve_dgp()] is called
#'   automatically if needed).
#' @param n_reps Positive integer.  Number of Monte Carlo replications.
#'   Default `100L`.
#' @param estimators A named list.  Each element is itself a named list of
#'   arguments to override in the [ddcm()] call for that estimator.  At
#'   minimum you must specify `algorithm` (and possibly a misspecified `beta`
#'   or `util_fn`).  Arguments not overridden take their value from `dgp` or
#'   the shared defaults.  Example:
#'   ```r
#'   estimators = list(
#'     nfxp        = list(algorithm = "nfxp"),
#'     ccp         = list(algorithm = "ccp"),
#'     wrong_beta  = list(algorithm = "nfxp", beta = 0.95)
#'   )
#'   ```
#' @param n_agents Positive integer.  Agents per synthetic panel.
#'   Default `200L`.
#' @param n_periods Positive integer.  Periods per agent.  Default `60L`.
#' @param burn_in Non-negative integer.  Burn-in periods before recording.
#'   Default `50L`.
#' @param seed Integer base seed.  Replication \eqn{r} uses
#'   `set.seed(seed + r)`.  Default `42L`.
#' @param theta_init Named numeric starting values for `ddcm()`.  Defaults to
#'   `dgp$theta` (the true values -- an informative but non-cheating start
#'   since the data are stochastic).
#' @param verbose Logical.  Print progress across replications.  Default
#'   `TRUE`.
#' @param ... Additional `ddcm()` arguments applied to **all** estimators
#'   (e.g. `bellman_tol`, `control`).  Per-estimator entries in `estimators`
#'   take precedence.
#'
#' @return An object of class `"ddcm_mc_study"` with elements:
#'   \describe{
#'     \item{`results`}{`data.table` with one row per (rep, estimator, parameter):
#'       columns `rep`, `estimator`, `param`, `true_value`, `estimate`,
#'       `bias`, `loglik`, `converged`.}
#'     \item{`dgp`}{The (possibly solved) DGP object.}
#'     \item{`estimators`}{The `estimators` list.}
#'     \item{`n_reps`}{Number of completed replications.}
#'     \item{`n_agents`, `n_periods`}{Simulation design dimensions.}
#'   }
#'
#' @seealso [new_dgp()], [solve_dgp()], [simulate_dgp()], [perturb_dgp()],
#'   [summary.ddcm_mc_study()]
#'
#' @export
monte_carlo_study <- function(dgp,
                              n_reps     = 100L,
                              estimators = list(nfxp = list(algorithm = "nfxp"),
                                                ccp  = list(algorithm = "ccp")),
                              n_agents   = 200L,
                              n_periods  = 60L,
                              burn_in    = 50L,
                              seed       = 42L,
                              theta_init = NULL,
                              verbose    = TRUE,
                              ...) {
  if (!inherits(dgp, "ddcm_dgp")) {
    stop_ddcm("`dgp` must be a `\"ddcm_dgp\"` object from new_dgp().")
  }
  if (!dgp$solved) {
    if (verbose) message("[ddcm] monte_carlo_study: calling solve_dgp() automatically.")
    dgp <- solve_dgp(dgp)
  }

  n_reps    <- check_positive_integer(n_reps,    "n_reps")
  n_agents  <- check_positive_integer(n_agents,  "n_agents")
  n_periods <- check_positive_integer(n_periods, "n_periods")
  burn_in   <- as.integer(burn_in)
  seed      <- as.integer(seed)

  if (!is.list(estimators) || length(estimators) == 0L || is.null(names(estimators))) {
    stop_ddcm("`estimators` must be a non-empty named list.")
  }

  if (is.null(theta_init)) theta_init <- dgp$theta
  theta_names <- names(theta_init)
  if (is.null(theta_names)) theta_names <- paste0("theta[", seq_along(theta_init), "]")
  true_theta  <- stats::setNames(as.numeric(dgp$theta), theta_names)

  # Common ddcm() args (overridable per estimator)
  common_args <- list(
    util_fn    = dgp$util_fn,
    beta       = dgp$beta,
    error_dist = dgp$error_dist,
    error_sep  = dgp$error_sep %||% TRUE,
    n_sim_draws = dgp$n_sim_draws %||% 500L,
    shock_process = dgp$shock_process,
    id_var     = "agent_id",
    ...
  )

  # -- Result accumulators ----------------------------------------------------
  all_results <- vector("list", n_reps * length(estimators))
  res_idx     <- 1L

  for (rep in seq_len(n_reps)) {
    if (verbose && (rep %% max(1L, n_reps %/% 10L) == 0L || rep == 1L)) {
      message(sprintf("[ddcm] monte_carlo_study: rep %d / %d", rep, n_reps))
    }

    # Fresh synthetic dataset for this replication
    syn <- simulate_dgp(dgp,
                        n_agents  = n_agents,
                        n_periods = n_periods,
                        burn_in   = burn_in,
                        seed      = seed + rep)

    # Determine which columns to use (obs_* if present, raw otherwise)
    use_obs_state <- !is.null(syn$obs_state_id) &&
                     !identical(syn$obs_state_id, syn$state_id)
    use_obs_action <- !is.null(syn$obs_action) &&
                      !identical(syn$obs_action, syn$action)

    state_col  <- if (use_obs_state)  "obs_state_id" else "state_id"
    action_col <- if (use_obs_action) "obs_action"   else "action"

    # Build formula: action_col ~ state_col | period
    mc_formula <- stats::as.formula(
      paste0(action_col, " ~ ", state_col, " | period"),
      env = baseenv()
    )

    for (est_name in names(estimators)) {
      est_args <- estimators[[est_name]]

      # Build final argument list: common_args + est_args (est_args wins)
      call_args <- modifyList(common_args, est_args)
      call_args$formula    <- mc_formula
      call_args$data       <- syn
      call_args$theta_init <- theta_init

      # Run estimator
      fit <- tryCatch(
        do.call(ddcm, call_args),
        error = function(e) {
          if (verbose) {
            message(sprintf(
              "[ddcm] monte_carlo_study: rep %d, %s FAILED: %s",
              rep, est_name, conditionMessage(e)
            ))
          }
          NULL
        }
      )

      # Store results
      if (!is.null(fit)) {
        est_theta <- stats::setNames(as.numeric(fit$theta), theta_names)
        for (p_idx in seq_along(theta_names)) {
          pname <- theta_names[p_idx]
          all_results[[res_idx]] <- list(
            rep        = rep,
            estimator  = est_name,
            param      = pname,
            true_value = true_theta[pname],
            estimate   = est_theta[p_idx],
            bias       = est_theta[p_idx] - true_theta[pname],
            loglik     = fit$loglik,
            converged  = fit$converged
          )
          res_idx <- res_idx + 1L
        }
      } else {
        # Failed rep: store NA
        for (p_idx in seq_along(theta_names)) {
          pname <- theta_names[p_idx]
          all_results[[res_idx]] <- list(
            rep        = rep,
            estimator  = est_name,
            param      = pname,
            true_value = true_theta[pname],
            estimate   = NA_real_,
            bias       = NA_real_,
            loglik     = NA_real_,
            converged  = FALSE
          )
          res_idx <- res_idx + 1L
        }
      }
    } # end estimator loop
  }   # end replication loop

  # Drop unused slots
  all_results <- all_results[seq_len(res_idx - 1L)]

  results_dt <- data.table::rbindlist(all_results)

  structure(
    list(
      results    = results_dt,
      dgp        = dgp,
      estimators = estimators,
      n_reps     = n_reps,
      n_agents   = n_agents,
      n_periods  = n_periods,
      theta_init = theta_init,
      seed       = seed
    ),
    class = "ddcm_mc_study"
  )
}


# -- as_dgp --------------------------------------------------------------------

#' Convert an object to a structural DGP specification
#'
#' Generic.  The `"ddcm"` method converts a fitted [ddcm()] model into a
#' solved `"ddcm_dgp"` object, using the estimated parameters as the "true"
#' parameters.  This is useful for generating synthetic data that matches the
#' properties of a real dataset or for running Monte Carlo studies centred on
#' an empirically estimated point.
#'
#' @param x Object to convert.
#' @param ... Additional arguments passed to [new_dgp()].
#' @return A solved `"ddcm_dgp"` object.
#' @seealso [new_dgp()], [solve_dgp()]
#' @export
as_dgp <- function(x, ...) UseMethod("as_dgp")

#' @rdname as_dgp
#'
#' @param x A `"ddcm"` object.
#' @param initial_dist Initial-state distribution.  Default `"ergodic"`.
#' @param obs_design Optional observation-layer spec.  Default `NULL`.
#' @param ... Ignored.
#'
#' @export
as_dgp.ddcm <- function(x, initial_dist = "ergodic", obs_design = NULL, ...) {
  if (!inherits(x, "ddcm")) stop_ddcm("`x` must be a `\"ddcm\"` object.")
  if (!identical(x$horizon, "infinite")) {
    stop_ddcm("as_dgp() currently supports infinite-horizon models only.")
  }

  dgp <- new_dgp(
    util_fn     = x$util_fn,
    theta       = x$theta,
    transitions = x$P,
    beta        = x$beta,
    error_dist  = x$error_dist %||% "ev1",
    error_sep   = x$error_sep %||% TRUE,
    n_sim_draws = x$n_sim_draws %||% 500L,
    shock_process = x$shock_process,
    initial_dist = initial_dist,
    obs_design  = obs_design
  )

  # Copy already-solved Bellman output to avoid re-solving
  stat_dist         <- .compute_stationary(x$ccp, x$P)
  dgp$V             <- x$V
  dgp$ccp           <- x$ccp
  dgp$stationary_dist <- stat_dist
  dgp$iter          <- NA_integer_
  dgp$converged     <- x$converged
  dgp$solved        <- TRUE

  dgp
}
