# Simulation-Based Inference / Neural Posterior Estimation
#
# Trains an amortised posterior approximation q_phi(theta | T(x)) offline by:
#   1. Sampling (theta, x) pairs from the prior and the structural forward model.
#   2. Computing fixed-length summary statistics T(x) via compute_summary_stats().
#   3. Training a neural network (Gaussian posterior or affine coupling flow)
#      to maximise sum_r log q_phi(theta^(r) | T(x^(r))).
#   4. At inference time, evaluating q_phi at T(x_obs) instantaneously.
#
# Entry points (all require Suggests: torch):
#   sbi_simulate()   — generate (theta, T(x)) training pairs from a DGP
#   ddcm_sbi()       — run the full train pipeline; returns "ddcm_sbi" object
#   sbi_predict()    — draw posterior samples from a trained "ddcm_sbi" object
#
# Network architectures (controlled via the flow_spec argument):
#   type = "gaussian"  (default) — Conditional diagonal-Gaussian posterior
#         predicted by a MLP encoder.  Fast; suitable for unimodal posteriors.
#   type = "coupling"  — Affine coupling (RealNVP-style) normalising flow with
#         alternating-mask coupling layers conditioned on context T(x).
#         More expressive; handles multimodal and skewed posteriors.
#
# Optional dependency: torch (Suggests).
# Every entry point guards with .sbi_require_torch().
# Tests and examples must verify that Lantern is usable, not only that the
# torch namespace is installed.


# ── sbi_simulate ──────────────────────────────────────────────────────────────

#' Simulate (theta, summary-statistic) training pairs for SBI
#'
#' Draws `n_simulations` parameter vectors from the prior, re-solves the
#' Bellman equation for each, simulates a synthetic panel, and computes
#' summary statistics.  The resulting dataset is the training corpus for
#' [ddcm_sbi()].
#'
#' @param dgp A `"ddcm_dgp"` object created by [new_dgp()].  May be solved or
#'   unsolved; [solve_dgp()] is called automatically for each sampled theta.
#' @param prior A list of [make_prior()] objects, one per parameter.  Must
#'   cover every name in `names(dgp$theta)`.
#' @param n_simulations Positive integer.  Number of (theta, data) pairs to draw.
#'   Default `500L`.
#' @param n_agents Positive integer.  Agents per simulated panel.
#'   Default `200L`.
#' @param n_periods Positive integer.  Periods per agent per simulation.
#'   Default `60L`.
#' @param burn_in Non-negative integer.  Burn-in periods per agent.
#'   Default `50L`.
#' @param summary_stats_fn Optional function with signature
#'   `function(dt, n_states, action_var, state_var, action_levels)` returning
#'   a numeric vector.  Defaults to [compute_summary_stats()].
#' @param action_var Character scalar.  Action column name.  Default `"action"`.
#' @param state_var  Character scalar.  State column  name.  Default `"state_id"`.
#' @param seed Optional integer seed for reproducibility.
#' @param verbose Logical.  Print progress.  Default `FALSE`.
#'
#' @return An object of class `"ddcm_sbi_simdata"` with fields:
#' \describe{
#'   \item{`thetas`}{Numeric matrix \eqn{n_\text{sim} \times p} of sampled parameters.}
#'   \item{`stats`}{Numeric matrix \eqn{n_\text{sim} \times d} of summary statistics.}
#'   \item{`param_names`}{Names of the `p` parameters.}
#'   \item{`n_states`}{Number of states.}
#'   \item{`n_actions`}{Number of actions.}
#'   \item{`action_levels`}{Action level labels.}
#'   \item{`action_var`,`state_var`}{Column names used.}
#' }
#'
#' @seealso [ddcm_sbi()], [compute_summary_stats()]
#' @export
sbi_simulate <- function(dgp,
                         prior,
                         n_simulations    = 500L,
                         n_agents         = 200L,
                         n_periods        = 60L,
                         burn_in          = 50L,
                         summary_stats_fn = NULL,
                         action_var       = "action",
                         state_var        = "state_id",
                         seed             = NULL,
                         verbose          = FALSE) {
  if (!inherits(dgp, "ddcm_dgp")) {
    stop_ddcm("`dgp` must be a `\"ddcm_dgp\"` object from new_dgp().")
  }
  if (!is.list(prior) || length(prior) == 0L) {
    stop_ddcm("`prior` must be a non-empty list of make_prior() objects.")
  }
  if (!all(vapply(prior, inherits, logical(1L), "ddcm_prior"))) {
    stop_ddcm("Every element of `prior` must be a `ddcm_prior` from make_prior().")
  }

  n_simulations <- check_positive_integer(n_simulations, "n_simulations")
  n_agents      <- check_positive_integer(n_agents,      "n_agents")
  n_periods     <- check_positive_integer(n_periods,     "n_periods")
  burn_in       <- as.integer(burn_in)
  if (burn_in < 0L) stop_ddcm("`burn_in` must be a non-negative integer.")

  param_names   <- vapply(prior, function(pr) pr$param, character(1L))
  n_states      <- dgp$n_states
  n_actions     <- dgp$n_actions
  action_levels <- as.character(dgp$action_levels)

  if (is.null(summary_stats_fn)) {
    summary_stats_fn <- function(dt)
      compute_summary_stats(dt,
                            n_states      = n_states,
                            action_var    = action_var,
                            state_var     = state_var,
                            action_levels = action_levels)
  }

  .ddcm_restore_seed <- .ddcm_seed_guard(seed)
  on.exit(.ddcm_restore_seed(), add = TRUE)

  # Sample all theta draws up-front on the main thread (reproducible RNG)
  theta_mat <- .sbi_sample_prior(prior, n_simulations)

  # Pre-allocate result matrices
  d_stats  <- length(summary_stats_fn(
    .sbi_tiny_panel(n_states, action_levels)
  ))
  all_thetas <- matrix(NA_real_, nrow = n_simulations, ncol = length(param_names))
  all_stats  <- matrix(NA_real_, nrow = n_simulations, ncol = d_stats)
  colnames(all_thetas) <- param_names

  n_workers <- getOption("ddcm.workers", 1L)
  use_par   <- n_workers > 1L && n_simulations > 1L &&
               requireNamespace("future.apply", quietly = TRUE)

  .one_sim <- function(r) {
    if (verbose && r %% max(1L, n_simulations %/% 10L) == 0L) {
      message(sprintf("[sbi_simulate] %d / %d", r, n_simulations))
    }
    theta_r <- theta_mat[r, ]
    result  <- tryCatch({
      dgp_r         <- dgp
      dgp_r$theta   <- theta_r
      dgp_r$solved  <- FALSE
      dgp_r <- suppressMessages(
        solve_dgp(dgp_r, tol = 1e-7, max_iter = 3000L)
      )
      sim_r <- simulate_dgp(
        dgp_r,
        n_agents  = n_agents,
        n_periods = n_periods,
        burn_in   = burn_in,
        seed      = if (!is.null(seed)) seed + r else NULL,
        verbose   = FALSE
      )
      sim_r_std <- .sbi_rename_sim(sim_r, action_var, state_var)
      list(theta = theta_r, stats = summary_stats_fn(sim_r_std))
    }, error = function(e) {
      if (verbose) message(sprintf("[sbi_simulate] simulation %d failed: %s",
                                   r, conditionMessage(e)))
      NULL
    })
    result
  }

  if (use_par) {
    sim_results <- future.apply::future_lapply(
      seq_len(n_simulations), .one_sim,
      future.seed = TRUE
    )
  } else {
    sim_results <- lapply(seq_len(n_simulations), .one_sim)
  }

  n_failed <- 0L
  for (r in seq_len(n_simulations)) {
    res <- sim_results[[r]]
    if (!is.null(res)) {
      all_thetas[r, ] <- res$theta
      all_stats[r, ]  <- res$stats
    } else {
      n_failed <- n_failed + 1L
    }
  }

  ok <- !is.na(all_thetas[, 1L])
  if (n_failed > 0L) {
    warning(sprintf(
      "[sbi_simulate] %d / %d simulations failed and were dropped.",
      n_failed, n_simulations
    ))
  }
  min_ok <- max(2L, ceiling(n_simulations / 2L))
  if (sum(ok) < min_ok) {
    stop_ddcm(
      sum(ok), " out of ", n_simulations,
      " simulations succeeded (minimum: ", min_ok, ").",
      " Check your DGP and prior specification."
    )
  }

  colnames(all_stats) <- names(summary_stats_fn(
    .sbi_tiny_panel(n_states, action_levels)
  ))

  structure(
    list(
      thetas        = all_thetas[ok, , drop = FALSE],
      stats         = all_stats[ok, , drop = FALSE],
      param_names   = param_names,
      n_states      = n_states,
      n_actions     = n_actions,
      action_levels = action_levels,
      action_var    = action_var,
      state_var     = state_var
    ),
    class = "ddcm_sbi_simdata"
  )
}


# Helper: rename simulate_dgp() output columns to match user column convention.
.sbi_rename_sim <- function(sim, action_var, state_var) {
  nm <- names(sim)
  # simulate_dgp uses "action" and "state_id"; map to requested names
  if (!"action"   %in% nm && action_var %in% nm) return(sim)
  if (!"state_id" %in% nm && state_var  %in% nm) return(sim)

  out <- as.data.frame(sim)

  if ("action"   %in% names(out) && action_var != "action") {
    out[[action_var]] <- out[["action"]]
  }
  if ("state_id" %in% names(out) && state_var != "state_id") {
    out[[state_var]] <- out[["state_id"]]
  }
  out
}


# Helper: create a minimal 1-row panel to probe summary_stats_fn dimensions.
.sbi_tiny_panel <- function(n_states, action_levels) {
  data.frame(
    state_id = seq_len(n_states),
    action   = rep(action_levels[[1L]], n_states),
    stringsAsFactors = FALSE
  )
}


# ── ddcm_sbi ─────────────────────────────────────────────────────────────────

#' Train a neural posterior estimator for a DDC model
#'
#' Trains an amortised approximate posterior \eqn{q_\phi(\theta \mid T(\mathbf{x}))}
#' via Simulation-Based Inference (SBI / SNPE).  The network is trained offline
#' on `n_simulations` (theta, data) pairs sampled from the prior and the
#' structural forward model.  At inference time, posterior draws for any
#' observed dataset can be obtained in milliseconds via [sbi_predict()].
#'
#' @param dgp A **solved** `"ddcm_dgp"` object (from [solve_dgp()]).  Used as
#'   the template for the forward simulation.
#' @param prior A list of [make_prior()] objects, one per structural parameter.
#'   Must cover every name in `names(dgp$theta)`.
#' @param n_simulations Positive integer.  Simulated (theta, data) pairs.
#'   Default `500L`.  More simulations produce better-calibrated posteriors at
#'   higher computational cost.
#' @param n_agents Positive integer.  Agents per forward simulation.
#'   Default `200L`.
#' @param n_periods Positive integer.  Periods per agent per simulation.
#'   Default `60L`.
#' @param burn_in Non-negative integer.  Burn-in periods.  Default `50L`.
#' @param summary_stats_fn Optional custom summary-statistics function; see
#'   [compute_summary_stats()].  Defaults to [compute_summary_stats()].
#' @param flow_spec Named list controlling the neural network architecture and
#'   training.  Recognised fields:
#'   \describe{
#'     \item{`type`}{`"gaussian"` (default) or `"coupling"`.}
#'     \item{`h_dim`}{Hidden-layer width.  Default `64L`.}
#'     \item{`n_hidden`}{Number of hidden layers.  Default `2L`.}
#'     \item{`n_flows`}{Coupling layers (`"coupling"` only).  Default `4L`.}
#'     \item{`n_epochs`}{Training epochs.  Default `100L`.}
#'     \item{`lr`}{Adam learning rate.  Default `1e-3`.}
#'     \item{`batch_size`}{Mini-batch size.  Default `64L`.}
#'   }
#' @param action_var Character scalar.  Action column name.  Default `"action"`.
#' @param state_var  Character scalar.  State column  name.  Default `"state_id"`.
#' @param seed Optional integer seed.
#' @param verbose Logical.  Print progress.  Default `FALSE`.
#'
#' @return An object of class `"ddcm_sbi"`.  Use [sbi_predict()] to draw
#'   posterior samples for an observed dataset; use [coef.ddcm_sbi()] for the
#'   posterior mean; [summary.ddcm_sbi()] for a credible-interval table.
#'
#' @section Dependencies:
#'   Requires the `torch` package (listed under `Suggests`) and a usable
#'   Lantern runtime. Install the package with `install.packages("torch")`,
#'   then run `torch::install_torch()` to install the additional runtime
#'   dependencies.
#'
#' @examples
#' \donttest{
#' if (requireNamespace("torch", quietly = TRUE) &&
#'     isTRUE(tryCatch({ torch::torch_tensor(1); TRUE }, error = function(e) FALSE))) {
#'   library(ddcm)
#'
#'   # 1. Define a bus-replacement DGP
#'   S <- 8L
#'   P_m <- Matrix::sparseMatrix(
#'     i    = c(seq_len(S - 1L), seq_len(S - 1L), S),
#'     j    = c(seq_len(S - 1L), 2L:S,            S),
#'     x    = c(rep(0.3, S - 1L), rep(0.7, S - 1L), 1.0),
#'     dims = c(S, S)
#'   )
#'   P_r <- Matrix::sparseMatrix(i = seq_len(S), j = rep(1L, S), x = rep(1.0, S), dims = c(S, S))
#'   bus_util <- function(theta, S, K) {
#'     cbind(theta["cost"] * seq_len(S), rep(theta["RC"], S))
#'   }
#'   dgp <- new_dgp(bus_util,
#'                  theta       = c(cost = -0.08, RC = -9.0),
#'                  transitions = list(maintain = P_m, replace = P_r),
#'                  beta        = 0.9)
#'   dgp <- solve_dgp(dgp)
#'
#'   # 2. Specify a prior and train the posterior
#'   prior <- list(
#'     make_prior("cost", "normal",  mean = 0, sd = 0.5),
#'     make_prior("RC",   "normal",  mean = -9, sd = 3)
#'   )
#'   fit <- ddcm_sbi(dgp, prior, n_simulations = 200L,
#'                   n_agents = 50L, n_periods = 30L,
#'                   flow_spec = list(n_epochs = 50L), seed = 42L)
#'
#'   # 3. Simulate an observed dataset and draw posterior samples
#'   obs <- simulate_dgp(dgp, n_agents = 100, n_periods = 40, seed = 99L)
#'   draws <- sbi_predict(fit, obs, n_samples = 500L)
#'   colMeans(draws)   # posterior means ≈ c(cost = -0.08, RC = -9.0)
#' }
#' }
#'
#' @seealso [sbi_predict()], [sbi_simulate()], [compute_summary_stats()],
#'   [ddcm_bayes()] for exact MCMC inference
#' @export
ddcm_sbi <- function(dgp,
                     prior,
                     n_simulations    = 500L,
                     n_agents         = 200L,
                     n_periods        = 60L,
                     burn_in          = 50L,
                     summary_stats_fn = NULL,
                     flow_spec        = list(),
                     action_var       = "action",
                     state_var        = "state_id",
                     seed             = NULL,
                     verbose          = FALSE) {
  .sbi_require_torch()

  if (!inherits(dgp, "ddcm_dgp")) {
    stop_ddcm("`dgp` must be a `\"ddcm_dgp\"` object from new_dgp().")
  }
  if (!is.list(prior) || length(prior) == 0L) {
    stop_ddcm("`prior` must be a non-empty list of make_prior() objects.")
  }

  p_theta     <- length(prior)
  param_names <- vapply(prior, function(pr) pr$param, character(1L))
  flow_spec   <- .sbi_check_flow_spec(flow_spec, p_theta)

  # ── Step 1: simulate training corpus ────────────────────────────────────────
  if (verbose) message("[ddcm_sbi] Step 1 / 3: simulating training corpus ...")

  simdata <- sbi_simulate(
    dgp              = dgp,
    prior            = prior,
    n_simulations    = n_simulations,
    n_agents         = n_agents,
    n_periods        = n_periods,
    burn_in          = burn_in,
    summary_stats_fn = summary_stats_fn,
    action_var       = action_var,
    state_var        = state_var,
    seed             = seed,
    verbose          = verbose
  )

  thetas <- simdata$thetas
  stats  <- simdata$stats
  d_stats <- ncol(stats)

  # ── Step 2: standardise ──────────────────────────────────────────────────────
  theta_scale <- .sbi_scale_params(thetas)
  stats_scale <- .sbi_scale_params(stats)

  thetas_std <- .sbi_scale_apply(thetas, theta_scale)
  stats_std  <- .sbi_scale_apply(stats,  stats_scale)

  # ── Step 3: build and train flow ─────────────────────────────────────────────
  if (verbose) message("[ddcm_sbi] Step 2 / 3: building network ...")
  flow_obj <- .sbi_build_flow(p_theta, d_stats, flow_spec)

  if (verbose) message("[ddcm_sbi] Step 3 / 3: training (",
                       flow_spec[["n_epochs"]], " epochs) ...")
  flow_obj <- .sbi_train_flow(flow_obj, thetas_std, stats_std, flow_spec, verbose)

  # Attach standardisation parameters (needed at prediction time)
  flow_obj[["theta_scale"]] <- theta_scale
  flow_obj[["stats_scale"]] <- stats_scale
  flow_obj[["stat_names"]]  <- colnames(stats)
  flow_obj[["state_r"]]     <- .sbi_state_dict_to_r(flow_obj)

  structure(
    list(
      flow             = flow_obj,
      prior            = prior,
      n_simulations    = nrow(thetas),
      n_agents         = n_agents,
      n_params         = p_theta,
      param_names      = param_names,
      n_states         = simdata$n_states,
      n_actions        = simdata$n_actions,
      action_levels    = simdata$action_levels,
      action_var       = action_var,
      state_var        = state_var,
      summary_stats_fn = summary_stats_fn,
      flow_spec        = flow_spec,
      train_loss       = flow_obj[["train_loss"]]
    ),
    class = "ddcm_sbi"
  )
}


# ── sbi_predict ───────────────────────────────────────────────────────────────

#' Draw posterior samples from a trained SBI model
#'
#' Computes summary statistics from the observed dataset `dt`, standardises
#' them using the training-time statistics, and draws `n_samples` samples from
#' the amortised posterior \eqn{q_\phi(\theta \mid T(\mathbf{x}_\text{obs}))}.
#'
#' @param fit  A `"ddcm_sbi"` object returned by [ddcm_sbi()].
#' @param dt   The observed dataset.  Must have state and action columns
#'   matching those used during training.
#' @param n_samples Positive integer.  Number of posterior draws.
#'   Default `1000L`.
#' @param action_var Character scalar.  Action column name; defaults to
#'   `fit$action_var`.
#' @param state_var Character scalar.  State column name; defaults to
#'   `fit$state_var`.
#' @param seed Optional integer seed.
#'
#' @return A numeric matrix of class `"ddcm_sbi_samples"` with dimensions
#'   `n_samples × p`.  Column names are the structural parameter names.
#'   Use `colMeans()` for the posterior mean, `apply(..., 2, quantile)` for
#'   credible intervals.
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("torch", quietly = TRUE) &&
#'     isTRUE(tryCatch({ torch::torch_tensor(1); TRUE }, error = function(e) FALSE))) {
#'   # (after training fit via ddcm_sbi())
#'   draws <- sbi_predict(fit, obs_data, n_samples = 1000L)
#'   round(colMeans(draws), 3)
#' }
#' }
#'
#' @seealso [ddcm_sbi()], [sbi_simulate()]
#' @export
sbi_predict <- function(fit,
                        dt,
                        n_samples  = 1000L,
                        action_var = NULL,
                        state_var  = NULL,
                        seed       = NULL) {
  .sbi_require_torch()

  if (!inherits(fit, "ddcm_sbi")) {
    stop_ddcm("`fit` must be a `\"ddcm_sbi\"` object from ddcm_sbi().")
  }
  if (!is.data.frame(dt)) {
    stop_ddcm("`dt` must be a data.frame or data.table.")
  }
  n_samples <- check_positive_integer(n_samples, "n_samples")

  action_var <- action_var %||% fit$action_var
  state_var  <- state_var  %||% fit$state_var

  .ddcm_restore_seed <- .ddcm_seed_guard(seed)
  on.exit(.ddcm_restore_seed(), add = TRUE)

  # ── Compute observed summary statistics ──────────────────────────────────────
  ss_fn <- fit$summary_stats_fn %||% function(d)
    compute_summary_stats(d,
                          n_states      = fit$n_states,
                          action_var    = action_var,
                          state_var     = state_var,
                          action_levels = fit$action_levels)

  obs_stats <- ss_fn(dt)

  # Align stat names with training data
  train_nms <- fit$flow[["stat_names"]]
  if (!is.null(train_nms)) {
    missing_nms <- setdiff(train_nms, names(obs_stats))
    if (length(missing_nms) > 0L) {
      stop_ddcm(
        "Summary statistics are missing features expected from training: ",
        paste(missing_nms, collapse = ", "), "."
      )
    }
    obs_stats <- obs_stats[train_nms]
  }

  # Standardise using training-time statistics
  obs_std <- (obs_stats - fit$flow[["stats_scale"]][["mean"]]) /
    fit$flow[["stats_scale"]][["sd"]]

  # ── Sample from the posterior ─────────────────────────────────────────────
  flow      <- .sbi_flow_prepare(fit)
  torch     <- asNamespace("torch")
  wrapper   <- flow[["wrapper"]]
  sample_fn <- flow[["sample_fn"]]
  wrapper$eval()

  stats_t <- torch$torch_tensor(
    matrix(as.numeric(obs_std), nrow = 1L),
    dtype = torch$torch_float()
  )

  draws_std <- torch$with_no_grad(
    sample_fn(n_samples, stats_t)
  )
  draws_std_r <- as.matrix(draws_std$detach()$to(dtype = torch$torch_float()))

  # Unstandardise back to original parameter space
  draws <- .sbi_scale_invert(draws_std_r, flow[["theta_scale"]])

  colnames(draws) <- fit$param_names

  structure(draws, class = c("ddcm_sbi_samples", "matrix"))
}
