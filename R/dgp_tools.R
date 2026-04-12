# DGP tools: perturb_dgp(), monte_carlo_study(), as_dgp()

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
