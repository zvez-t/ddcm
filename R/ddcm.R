# Main user-facing entry point for DDC estimation.
# ddcm() parses a formula, builds the state space and transition matrix,
# dispatches to the appropriate solver, and returns a unified "ddcm" S3 object.


# ── Formula parser ─────────────────────────────────────────────────────────────

#' Parse and validate a DDC formula against the data
#'
#' Extends [check_formula()] by also verifying that every variable named in the
#' formula is present in `data`.
#'
#' @param formula A formula of the form `choice ~ sv1 + sv2 | time_var`.
#' @param data    A data.table (already coerced by [check_data()]).
#' @param require_time Logical. If `TRUE`, error when the formula omits
#'   `| time_var`. Default `FALSE`.
#'
#' @return The same named list returned by [check_formula()]:
#'   `list(choice, state_vars, time_var)`.
#' @keywords internal
parse_ddcm_formula <- function(formula, data, require_time = FALSE) {
  parsed   <- check_formula(formula)

  if (isTRUE(require_time) && is.null(parsed$time_var)) {
    stop_ddcm(
      "A time variable is required for transition estimation. ",
      "Specify it via `| time_var` in the formula (e.g. choice ~ sv | t)."
    )
  }

  all_vars <- c(parsed$choice, parsed$state_vars)
  if (!is.null(parsed$time_var)) all_vars <- c(all_vars, parsed$time_var)

  missing <- setdiff(all_vars, names(data))
  if (length(missing) > 0L) {
    stop_ddcm(
      "Formula variables not found in `data`: ",
      paste(missing, collapse = ", "), "."
    )
  }

  parsed
}


# ── Main estimator ─────────────────────────────────────────────────────────────

#' Estimate a dynamic discrete choice model
#'
#' High-level entry point that parses a formula, optionally discretises
#' continuous state variables, builds the state space, estimates the transition
#' matrix, selects an algorithm (NFXP or CCP), solves the model, and returns a
#' fitted `"ddcm"` object ready for `summary()`, `predict()`, and `simulate()`.
#'
#' @param formula A formula of the form
#'   `choice ~ sv1 + sv2 | time_var`. \cr
#'   The **left-hand side** names the observed discrete choice column.  The
#'   **right-hand side** (before `|`) lists the state variables that define
#'   the Markov state space.  After `|`, a required time variable enables
#'   panel-structured transition estimation.
#' @param data A `data.frame` or `data.table` of panel observations.
#' @param util_fn Per-period flow utility specification.  Three styles are
#'   accepted:
#'   \describe{
#'     \item{Function}{A closure `function(theta, S, K)` that returns an
#'       \eqn{S \times K} numeric matrix.  This is the existing interface and
#'       is always accepted.}
#'     \item{Formula}{A single `formula` object, e.g.
#'       `~ 0 + miles_bin:maintain + replace`, applied to an expanded
#'       state-action table (S × K rows) that includes state features and
#'       one 0/1 indicator column per action.  Column names of the resulting
#'       [stats::model.matrix()] become parameter names; `(Intercept)` is
#'       automatically renamed to `intercept`.  `theta_init` must be named.}
#'     \item{Named list of formulas}{A named list with one formula per action,
#'       e.g. `list(maintain = ~ 0 + miles_bin, replace = ~ 1)`, each applied
#'       to the S-row state-feature table.  Names must match the action levels
#'       in `data`.  `theta_init` must be named.}
#'   }
#'   All three styles are converted internally to the standard function
#'   signature before estimation.  See [make_util_fn()] for full details.
#' @param theta_init Numeric vector of starting parameter values passed to the
#'   outer optimiser.
#' @param beta Discount factor; must satisfy `0 <= beta < 1`.
#' @param id_var Character. Name of the agent/unit identifier column in
#'   `data`.  Used to prevent cross-unit transition bleed when estimating the
#'   transition matrix.  Can be `NULL` for single-unit time-series data.
#' @param algorithm Character. One of `"auto"` (default), `"nfxp"`, `"ccp"`,
#'   `"mpec"` (Mathematical Programming with Equilibrium Constraints, Su &
#'   Judd 2012), `"smm"` (Simulated Method of Moments, McFadden 1989),
#'   `"gmm"` (Generalised Method of Moments via ergodic CCP distribution), or
#'   `"msl"` (Maximum Simulated Likelihood for non-separable / correlated
#'   errors).
#'   When `"auto"`, the state-space cardinality is compared
#'   against `ccp_threshold` to select the faster algorithm automatically;
#'   `"mpec"`, `"smm"`, `"gmm"`, and `"msl"` are never selected automatically —
#'   specify them explicitly.
#' @param horizon Either `"infinite"` (default, stationary infinite horizon)
#'   or a positive integer giving the number of periods for finite-horizon
#'   backward induction.
#' @param breaks Named list of break specifications passed to
#'   [discretize()] for continuous state variables.  Each element can be a
#'   positive integer (number of quantile bins) or a numeric vector of explicit
#'   cut points.  `NULL` (default) skips discretisation entirely.
#' @param min_obs Non-negative integer.  States with fewer than `min_obs`
#'   observations are excluded from the state space.  Default `0L` keeps all
#'   states.
#' @param ccp_threshold Integer (default `500L`).  When `algorithm = "auto"`,
#'   state spaces with more than this many states use the CCP estimator.
#' @param npl_iter Positive integer (default `1L`).  Number of nested
#'   pseudo-likelihood iterations.  Only used when `algorithm = "ccp"`.
#' @param lower,upper Numeric scalar or vector.  Lower/upper parameter bounds
#'   passed to [stats::nlminb()].  Default `±Inf` (unconstrained).
#' @param control Named list of control options passed to [stats::nlminb()].
#' @param bellman_tol Numeric. Convergence tolerance for the Bellman VFI inner
#'   loop (NFXP only).  Default `1e-10`.
#' @param bellman_iter Positive integer. Maximum Bellman VFI iterations (NFXP
#'   only).  Default `10000L`.
#' @param inner_algo Character.  Inner-loop algorithm for the Bellman operator.
#'   One of `"auto"` (heuristic selection by state-space size), `"vfi"`,
#'   `"howard"`, `"aitken"`, `"steffensen"`, `"squarem"`, `"anderson"`,
#'   `"epsilon"`, `"newton_mpi"`, `"sor"`, `"randomized"`, `"multigrid"`,
#'   or `"concave_monotone"`.  Ignored for CCP.  See [bellman_operator()] for
#'   details and algorithm-specific tuning parameters.
#' @param engine Character.  Compute engine: `"auto"` (default), `"cpp"`, or
#'   `"r"`.  `"auto"` uses the Rcpp/Armadillo C++ kernel when the package was
#'   compiled with Rcpp and falls back to pure R silently when it is not
#'   available.  `"r"` always uses the pure-R reference implementation.
#'   Passed to [bellman_operator()], [nfxp_solve()], and [ccp_solve()].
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
#' @param V_init Optional numeric vector of length S.  Initial value function
#'   for MPEC warm start.  Default `NULL` (auto-computed from a Bellman
#'   solution at `theta_init`).  Ignored for NFXP and CCP.
#' @param mpec_tol Numeric.  SLSQP convergence tolerance for MPEC
#'   (`xtol_rel`).  Default `1e-6`.  Ignored for NFXP and CCP.
#' @param mpec_iter Positive integer.  Maximum SLSQP iterations for MPEC.
#'   Default `2000L`.  Ignored for NFXP and CCP.
#' @param constraint_tol Numeric.  Threshold for the final Bellman-constraint
#'   satisfaction check: `max|V - T(V; theta)| < constraint_tol`.  Default
#'   `1e-6`.  Ignored for NFXP and CCP.
#' @param grad_h Numeric.  Forward finite-difference step size used for the
#'   theta-gradient in MPEC.  Default `1e-6`.  Ignored for NFXP and CCP.
#' @param moments_fn Optional function `function(dt, P)` returning a named
#'   numeric vector of empirical moment conditions.  Default `NULL` uses joint
#'   (state, action) frequencies.  Only used when `algorithm` is `"smm"` or
#'   `"gmm"`.
#' @param n_sim_smm Positive integer.  Number of agents simulated per SMM
#'   objective evaluation.  Default `200L`.  Only used when
#'   `algorithm = "smm"`.
#' @param weight_matrix Optional \eqn{(SK \times SK)} positive semi-definite
#'   weight matrix for SMM/GMM.  Default `NULL` uses the identity matrix.  Use
#'   [hac_weight()] or [optimal_weight()] to obtain the efficient weight.
#' @param smm_seed Integer.  Random seed for SMM forward simulation.
#'   Default `42L`.  Only used when `algorithm = "smm"`.
#' @param error_dist Character scalar or object from [make_error_dist()].
#'   Controls the private-information shock distribution throughout Bellman
#'   iteration, Emax computation, and CCP evaluation. Supported values are
#'   `"ev1"` (default, fully backward-compatible), `"normal"`, `"gev"`, and
#'   `"custom"`. The CCP estimator requires `"ev1"`; non-EV1 Bellman paths
#'   automatically use the pure-R implementation.
#' @param error_sep Logical.  `TRUE` (default) assumes additive-separable
#'   utility.  Set `FALSE` for non-separable / correlated-error models.
#' @param n_sim_draws Positive integer.  Number of Monte Carlo draws used by
#'   the non-separable / MSL Bellman path.  Default `500L`.
#' @param shock_process Optional named list describing the latent shock
#'   process.  See [draw_shocks()] for the supported fields.
#' @param obs_model Optional `"ddcm_hmm_obs"` object from [new_hmm_obs()].
#'   When non-null, the outer log-likelihood is computed via the HMM forward
#'   algorithm and the algorithm is restricted to `"nfxp"` or `"auto"`.
#'   Default `NULL` uses the standard CCP log-likelihood (no HMM).
#' @param hmm_init_dist Initial state distribution for the HMM forward
#'   algorithm.  `"uniform"` (default), `"ergodic"` (stationary distribution
#'   of the CCP-mixed Markov chain), or a numeric probability vector of
#'   length S.  Ignored when `obs_model = NULL`.
#' @param transition_model Optional `"ddcm_transition_model"` object from
#'   [new_transition_model()].  When non-null, the transition matrix
#'   \eqn{P(s'\mid s,a;\gamma)} is parameterised and estimated jointly with
#'   the utility parameters \eqn{\theta}.  Requires `gamma_init`.  Only
#'   supported for infinite-horizon NFXP.  Default `NULL` uses the standard
#'   non-parametric `estimate_transitions()` approach.
#' @param approx_vf Optional named list enabling approximate value-function
#'   iteration for large state spaces (Extension 7).  When non-null, the
#'   exact Bellman fixed-point is replaced by a function approximator fitted
#'   at `n_grid` sample points per iteration.  Supported elements:
#'   \describe{
#'     \item{`method`}{One of `"linear"` (multilinear / nearest-neighbour,
#'       always available), `"gam"` (requires `mgcv`), `"gp"` (requires
#'       `DiceKriging`), or `"nn"` (neural network, requires `torch`).}
#'     \item{`n_grid`}{Integer.  Number of sample states at which the exact
#'       Bellman operator is evaluated per iteration.  Default `1000L`.}
#'     \item{`tol`}{Convergence tolerance on the approximate value function.
#'       Default `1e-4`.}
#'     \item{`max_iter`}{Maximum number of outer iterations.  Default
#'       `200L`.}
#'     \item{`formula`}{Optional `mgcv::gam()` formula for `method = "gam"`.
#'       Default auto-generates smooth terms from state features.}
#'     \item{`n_epochs`}{Epochs for `method = "nn"`.  Default `200L`.}
#'     \item{`hidden`}{Integer vector of hidden-layer sizes for
#'       `method = "nn"`.  Default `c(64L, 64L)`.}
#'   }
#'   Only supported for `algorithm = "nfxp"` or `"ccp"`.  Default `NULL`
#'   uses exact Bellman iteration.
#' @param gamma_init Numeric vector.  Starting values for the transition
#'   parameters \eqn{\gamma}.  Required when `transition_model` is non-null.
#' @param lower_gamma,upper_gamma Numeric scalar or vector.  Lower/upper
#'   bounds on the transition parameters \eqn{\gamma} passed to
#'   [stats::nlminb()].  Default `±Inf` (unconstrained).
#'
#' @return A fitted `"ddcm"` object.  Use [summary()][summary.ddcm],
#'   [predict()][predict.ddcm], [simulate()][simulate.ddcm],
#'   [coef()][coef.ddcm], and [logLik()][logLik.ddcm] for post-estimation
#'   analysis.
#'
#' @seealso [nfxp_solve()], [ccp_solve()], [build_state_space()],
#'   [estimate_transitions()]
#'
#' @examples
#' \dontrun{
#' # Rust (1987) bus-engine replacement — 10 mileage states, 2 actions.
#' # Three equivalent ways to specify the same utility function.
#'
#' # --- Style 1: Function (classic interface) ---
#' util_fn <- function(theta, S, K) {
#'   states <- seq_len(S)
#'   cbind(
#'     theta[1] * states,          # maintain: linear mileage cost
#'     theta[1] * 1 + theta[2]     # replace: reset + replacement cost
#'   )
#' }
#' fit_fn <- ddcm(
#'   formula    = choice ~ miles | t,
#'   data       = bus_raw,
#'   util_fn    = util_fn,
#'   theta_init = c(cost = -0.5, RC = -5.0),
#'   beta       = 0.9,
#'   id_var     = "id",
#'   breaks     = list(miles = 10L)
#' )
#'
#' # --- Style 2: Per-action formula list ---
#' # State feature "miles_bin" (created by breaks = list(miles = 10L)) enters
#' # each action's formula.  The constant "intercept" (renamed from
#' # "(Intercept)") captures the net replacement utility theta[1]*1 + theta[2].
#' fit_list <- ddcm(
#'   formula    = choice ~ miles | t,
#'   data       = bus_raw,
#'   util_fn    = list(
#'     maintain = ~ 0 + miles_bin,   # theta["miles_bin"] * state_index
#'     replace  = ~ 1                 # theta["intercept"] (constant)
#'   ),
#'   theta_init = c(miles_bin = -0.5, intercept = -5.5),
#'   beta       = 0.9,
#'   id_var     = "id",
#'   breaks     = list(miles = 10L)
#' )
#'
#' # --- Style 3: Single formula on the state-action table ---
#' # Action indicators "maintain" and "replace" are auto-appended to the
#' # state-action table by make_util_fn().
#' fit_formula <- ddcm(
#'   formula    = choice ~ miles | t,
#'   data       = bus_raw,
#'   util_fn    = ~ 0 + miles_bin:maintain + replace,
#'   theta_init = c("miles_bin:maintain" = -0.5, replace = -5.5),
#'   beta       = 0.9,
#'   id_var     = "id",
#'   breaks     = list(miles = 10L)
#' )
#'
#' # All three produce the same log-likelihood and CCP predictions:
#' stopifnot(isTRUE(all.equal(logLik(fit_fn),      logLik(fit_list),    tol = 1e-5)))
#' stopifnot(isTRUE(all.equal(logLik(fit_fn),      logLik(fit_formula), tol = 1e-5)))
#' stopifnot(isTRUE(all.equal(predict(fit_fn), predict(fit_list),    tol = 1e-5)))
#' }
#'
#' @export
ddcm <- function(formula,
                data,
                util_fn,
                theta_init,
                beta,
                id_var        = NULL,
                algorithm     = "auto",
                horizon       = "infinite",
                breaks        = NULL,
                min_obs       = 0L,
                ccp_threshold = 500L,
                npl_iter      = 1L,
                lower         = -Inf,
                upper         =  Inf,
                control       = list(),
                bellman_tol   = 1e-10,
                bellman_iter  = 10000L,
                inner_algo    = c("auto", "vfi", "howard",
                                  "aitken", "steffensen", "squarem",
                                  "anderson", "epsilon", "newton_mpi",
                                  "sor", "randomized", "multigrid",
                                  "concave_monotone"),
                engine        = c("auto", "cpp", "r"),
                m             = 5L,
                k_eval        = 20L,
                omega         = 1.5,
                frac          = 0.3,
                seed          = 42L,
                n_coarse      = NULL,
                coarse_tol    = NULL,
                V_init        = NULL,
                mpec_tol      = 1e-6,
                mpec_iter     = 2000L,
                constraint_tol = 1e-6,
                grad_h        = 1e-6,
                moments_fn    = NULL,
                n_sim_smm     = 200L,
                weight_matrix = NULL,
                smm_seed      = 42L,
                error_dist    = "ev1",
                error_sep     = TRUE,
                n_sim_draws   = 500L,
                shock_process = NULL,
                obs_model     = NULL,
                hmm_init_dist = "uniform",
                transition_model = NULL,
                gamma_init    = NULL,
                lower_gamma   = -Inf,
                upper_gamma   =  Inf,
                approx_vf     = NULL) {

  cl <- match.call()

  # ── Input validation ────────────────────────────────────────────────────────
  dt          <- check_data(data, required = character(0L))
  parsed      <- parse_ddcm_formula(formula, dt, require_time = TRUE)
  beta        <- check_discount(beta)
  horizon_val <- check_horizon(horizon)
  check_algorithm(algorithm)
  error_dist  <- check_error_dist(error_dist)
  n_sim_draws <- check_positive_integer(n_sim_draws, "n_sim_draws")
  ccp_threshold <- check_positive_integer(ccp_threshold, "ccp_threshold")
  npl_iter      <- check_positive_integer(npl_iter, "npl_iter")
  min_obs       <- check_positive_integer(min_obs + 1L, "min_obs") - 1L  # allow 0
  inner_algo    <- match.arg(inner_algo)
  engine        <- match.arg(engine)
  engine_used   <- .resolve_engine(engine)

  # Coalesce 12 individual Bellman params into a single opts object
  opts <- bellman_opts(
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
    coarse_tol = coarse_tol
  )

  if (!is.null(id_var)) {
    check_data(dt, required = id_var)
  }
  if (!is.null(approx_vf)) {
    approx_vf <- check_approx_vf(approx_vf)
    if (!algorithm %in% c("auto", "nfxp", "ccp")) {
      stop_ddcm(
        '`approx_vf` is only supported for algorithm = "nfxp" or "ccp".'
      )
    }
  }

  if (!isTRUE(error_sep) && identical(algorithm, "ccp")) {
    stop_ddcm(
      '`algorithm = "ccp"` is not available when `error_sep = FALSE`. ',
      'Use `algorithm = "msl"` or `"nfxp"` instead.'
    )
  }
  if (identical(algorithm, "msl") && isTRUE(error_sep)) {
    error_sep <- FALSE
  }
  if (!isTRUE(error_sep) && !identical(horizon_val, "infinite")) {
    stop_ddcm(
      "Non-separable / MSL estimation is currently implemented for infinite-horizon models only."
    )
  }

  # Validate HMM observation model
  if (!is.null(obs_model)) {
    check_hmm_obs(obs_model)
    if (!identical(horizon_val, "infinite")) {
      stop_ddcm(
        "HMM filtering (`obs_model`) is currently supported for ",
        "infinite-horizon models only."
      )
    }
    if (!algorithm %in% c("auto", "nfxp")) {
      stop_ddcm(
        '`obs_model` requires algorithm = "nfxp" or "auto".'
      )
    }
  }

  # Validate joint transition model
  if (!is.null(transition_model)) {
    check_transition_model(transition_model)
    if (is.null(gamma_init)) {
      stop_ddcm(
        "`gamma_init` is required when `transition_model` is specified. ",
        "Pass a numeric vector of starting values for the transition parameters."
      )
    }
    if (!is.numeric(gamma_init) || length(gamma_init) < 1L) {
      stop_ddcm("`gamma_init` must be a non-empty numeric vector.")
    }
    if (!identical(horizon_val, "infinite")) {
      stop_ddcm(
        "Joint transition estimation is only supported for infinite-horizon models."
      )
    }
    if (!algorithm %in% c("auto", "nfxp")) {
      stop_ddcm(
        "Joint transition estimation requires `algorithm = \"nfxp\"` or `\"auto\"`."
      )
    }
    if (!is.null(obs_model)) {
      stop_ddcm(
        "`transition_model` and `obs_model` (HMM) cannot be used simultaneously."
      )
    }
  }

  # Validate util_fn spec type (function / formula / named list of formulas)
  check_util_spec(util_fn)

  choice_var <- parsed$choice
  state_vars <- parsed$state_vars
  time_var   <- parsed$time_var

  # ── Optional discretisation ──────────────────────────────────────────────────
  if (!is.null(breaks)) {
    if (!is.list(breaks) || is.null(names(breaks))) {
      stop_ddcm("`breaks` must be a named list (e.g. list(mileage = 10)).")
    }
    disc_vars      <- names(breaks)
    unknown_vars   <- setdiff(disc_vars, names(dt))
    if (length(unknown_vars) > 0L) {
      stop_ddcm(
        "Variables in `breaks` not found in `data`: ",
        paste(unknown_vars, collapse = ", "), "."
      )
    }
    # Resolve any integer break specs to actual numeric cut-points using the
    # training data.  This ensures predict() on new data applies identical
    # bin boundaries (integer specs recompute from whatever data is passed).
    breaks_resolved <- breaks
    for (.col in disc_vars) {
      .brk <- breaks[[.col]]
      if (is.numeric(.brk) && length(.brk) == 1L &&
          !is.na(.brk) && .brk == round(.brk) && .brk >= 2L) {
        .n  <- as.integer(.brk)
        breaks_resolved[[.col]] <- unique(
          stats::quantile(dt[[.col]], probs = seq(0, 1, length.out = .n + 1L),
                          na.rm = TRUE)
        )
      }
    }
    breaks <- breaks_resolved   # store resolved cuts, not the original integer

    dt <- discretize(dt, cols = disc_vars, breaks = breaks)

    # Replace continuous state_vars with their _bin equivalents
    disc_in_state <- intersect(disc_vars, state_vars)
    state_vars    <- c(
      setdiff(state_vars, disc_in_state),
      paste0(disc_in_state, "_bin")
    )
    parsed$state_vars <- state_vars
  }

  # ── Build state space ────────────────────────────────────────────────────────
  ss       <- build_state_space(dt, state_vars = state_vars, min_obs = min_obs)
  dt       <- ss$data
  n_states <- ss$n_states

  # ── Estimate transitions ─────────────────────────────────────────────────────
  P <- estimate_transitions(
    dt         = dt,
    state_var  = "state_id",
    action_var = choice_var,
    id_var     = id_var,
    time_var   = time_var,
    n_states   = n_states
  )

  n_actions     <- attr(P, "n_actions")
  action_levels <- attr(P, "action_levels")

  # ── Convert formula / list utility spec to a standard function ───────────────
  util_fn <- make_util_fn(util_fn, ss, names(theta_init), action_levels)

  # ── Algorithm dispatch ───────────────────────────────────────────────────────
  algorithm_used <- ddcm_dispatch(n_states, n_actions, algorithm, ccp_threshold)
  if (!isTRUE(error_sep) && identical(algorithm_used, "nfxp")) {
    algorithm_used <- "msl"
  }

  if (algorithm_used == "mpec" && !identical(horizon_val, "infinite")) {
    stop_ddcm(
      'algorithm = "mpec" is only supported for infinite-horizon models. ',
      'Set horizon = "infinite" or use algorithm = "nfxp".'
    )
  }

  if (algorithm_used %in% c("smm", "gmm") && !identical(horizon_val, "infinite")) {
    stop_ddcm(
      'algorithm = "', algorithm_used, '" is only supported for infinite-horizon models. ',
      'Set horizon = "infinite" or use algorithm = "nfxp".'
    )
  }

  if (algorithm == "auto") {
    message(sprintf(
      "[ddcm] %d states \u00d7 %d actions \u2014 selected %s estimator.",
      n_states, n_actions, toupper(algorithm_used)
    ))
  }

  # ── Solve ────────────────────────────────────────────────────────────────────
  if (identical(horizon_val, "infinite")) {
    # Build state_features from state-space table for the approximator
    state_feat_cols <- setdiff(names(ss$states), c("state_id", "n_obs"))
    state_features  <- if (length(state_feat_cols) > 0L) {
      as.data.frame(ss$states[, state_feat_cols, with = FALSE])
    } else {
      data.frame(state_id = seq_len(ss$n_states))
    }

    fit <- do.call(ddcm_solve_infinite, list(
      dt             = dt,
      P              = P,
      util_fn        = util_fn,
      theta_init     = theta_init,
      beta           = beta,
      algorithm      = algorithm_used,
      state_var      = "state_id",
      action_var     = choice_var,
      npl_iter       = npl_iter,
      lower          = lower,
      upper          = upper,
      control        = control,
      opts           = opts,
      V_init         = V_init,
      mpec_tol       = mpec_tol,
      mpec_iter      = mpec_iter,
      constraint_tol = constraint_tol,
      grad_h         = grad_h,
      moments_fn     = moments_fn,
      n_sim_smm      = n_sim_smm,
      weight_matrix  = weight_matrix,
      smm_seed       = smm_seed,
      error_sep      = error_sep,
      n_sim_draws    = n_sim_draws,
      shock_process  = shock_process,
      obs_model      = obs_model,
      hmm_init_dist  = hmm_init_dist,
      id_var         = id_var,
      time_var       = time_var,
      transition_model = transition_model,
      gamma_init     = gamma_init,
      lower_gamma    = lower_gamma,
      upper_gamma    = upper_gamma,
      approx_vf      = approx_vf,
      state_features = state_features
    ))
  } else {
    # Finite horizon: backward induction inner loop
    fit <- do.call(ddcm_solve_finite, list(
      dt         = dt,
      P          = P,
      util_fn    = util_fn,
      theta_init = theta_init,
      beta       = beta,
      T          = horizon_val,
      state_var  = "state_id",
      action_var = choice_var,
      time_var   = time_var,
      lower      = lower,
      upper      = upper,
      control    = control,
      engine     = engine,
      error_dist = error_dist
    ))
    algorithm_used <- "nfxp_finite"
  }

  # ── Compute time indices for finite-horizon vcov ──────────────────────────────
  time_ids <- if (!is.null(time_var) && !identical(horizon_val, "infinite")) {
    t_raw <- as.integer(dt[[time_var]])
    t_min <- min(t_raw, na.rm = TRUE)
    pmin(t_raw - t_min + 1L, horizon_val)
  } else {
    NULL
  }

  # For joint estimation, use the fitted parametric P rather than the
  # non-parametric initial P.
  P_for_obj <- if (!is.null(fit$P)) fit$P else P

  # ── Assemble "ddcm" object ────────────────────────────────────────────────────
  new_ddcm(
    call           = cl,
    formula        = formula,
    formula_parsed = parsed,
    beta           = beta,
    algorithm      = algorithm_used,
    horizon        = horizon_val,
    theta          = fit$theta,
    loglik         = fit$loglik,
    converged      = fit$converged,
    V              = fit$V,
    ccp            = fit$ccp,
    P              = P_for_obj,
    state_space    = ss,
    breaks         = breaks,
    n_obs          = nrow(dt),
    state_ids      = as.integer(dt[["state_id"]]),
    action_ids     = match(
      as.character(dt[[choice_var]]),
      as.character(action_levels)
    ),
    util_fn        = util_fn,
    inner          = fit,
    engine         = engine,
    engine_used    = engine_used,
    inner_algo     = inner_algo,
    opts           = opts,
    time_ids       = time_ids,
    time_origin    = if (!is.null(time_ids)) min(as.integer(dt[[time_var]]), na.rm = TRUE) else NULL,
    error_dist     = error_dist,
    error_sep      = error_sep,
    n_sim_draws    = n_sim_draws,
    shock_process  = shock_process,
    obs_model      = obs_model,
    hmm_init_dist  = hmm_init_dist,
    belief_states  = fit$belief_states,   # NULL for non-HMM fits
    gamma          = fit$gamma,           # NULL for non-joint fits
    transition_model = transition_model   # NULL for non-joint fits
  )
}


# ── S3 constructor ─────────────────────────────────────────────────────────────

#' Construct a \code{"ddcm"} S3 object
#'
#' Low-level constructor.  Prefer [ddcm()] for interactive use.
#'
#' @param call,formula,formula_parsed,beta,algorithm,horizon
#'   Metadata fields — see [ddcm()] for descriptions.
#' @param theta,loglik,converged Estimation results.
#' @param V Value function (`numeric` vector for infinite horizon, `S x T`
#'   matrix for finite horizon).
#' @param ccp Conditional choice probabilities (`S x K` matrix for infinite
#'   horizon, list of T `S x K` matrices for finite horizon).
#' @param P A `ddcm_transitions` object.
#' @param state_space List returned by [build_state_space()].
#' @param breaks The `breaks` argument that was passed to [ddcm()].
#' @param n_obs Integer. Number of observations in the estimation data.
#' @param state_ids,action_ids Integer vectors of in-sample state and action
#'   indices.
#' @param time_ids Integer vector of in-sample finite-horizon period indices,
#'   or `NULL` for infinite-horizon models.
#' @param time_origin Integer scalar giving the minimum observed calendar time
#'   used to map future data onto finite-horizon period indices.
#' @param util_fn The utility function closure.
#' @param inner The raw solver output (`ddcm_nfxp`, `ddcm_ccp`, or a plain
#'   list for finite-horizon).
#' @param error_sep,n_sim_draws,shock_process Extension-5 settings controlling
#'   non-separable errors and the latent shock process.
#'
#' @return An object of class `"ddcm"`.
#' @keywords internal
new_ddcm <- function(call, formula, formula_parsed, beta, algorithm, horizon,
                     theta, loglik, converged, V, ccp, P, state_space,
                     breaks, n_obs, state_ids, action_ids, util_fn, inner,
                     time_ids    = NULL,
                     time_origin = NULL,
                     engine      = "auto",
                     engine_used = NULL,
                     inner_algo  = "vfi",
                     opts         = bellman_opts(),
                     error_dist   = "ev1",
                     error_sep    = TRUE,
                     n_sim_draws  = 500L,
                     shock_process = NULL,
                     obs_model     = NULL,
                     hmm_init_dist = "uniform",
                     belief_states = NULL,
                     gamma         = NULL,
                     transition_model = NULL) {
  structure(
    list(
      call           = call,
      formula        = formula,
      formula_parsed = formula_parsed,
      beta           = beta,
      algorithm      = algorithm,
      horizon        = horizon,
      theta          = theta,
      loglik         = loglik,
      converged      = converged,
      V              = V,
      ccp            = ccp,
      P              = P,
      state_space    = state_space,
      breaks         = breaks,
      n_obs          = n_obs,
      state_ids      = state_ids,
      action_ids     = action_ids,
      util_fn        = util_fn,
      inner          = inner,
      engine         = engine,
      engine_used    = engine_used,
      inner_algo     = inner_algo,
      opts           = opts,
      time_ids       = time_ids,
      time_origin    = time_origin,
      error_dist     = error_dist,
      error_sep      = error_sep,
      n_sim_draws    = n_sim_draws,
      shock_process  = shock_process,
      obs_model      = obs_model,
      hmm_init_dist  = hmm_init_dist,
      belief_states  = belief_states,
      gamma          = gamma,
      transition_model = transition_model
    ),
    class = "ddcm"
  )
}
