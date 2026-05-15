# Finite-Mixture DGP: new_mixture_dgp(), .simulate_mixture_dgp()

# -- Mixture DGP ---------------------------------------------------------------

#' Declare a finite-mixture structural DGP
#'
#' Creates a `"ddcm_mixture_dgp"` object - a convex combination of
#' `"ddcm_dgp"` components.  When passed to [simulate_dgp()], each agent is
#' independently drawn to a type from the mixing distribution, then simulated
#' under that type's structural DGP.
#'
#' @param dgp_list  A named list of `"ddcm_dgp"` objects (each created with
#'   [new_dgp()]).  All DGPs must have the same state-space and action-space
#'   dimensions.
#' @param weights   Numeric vector of length `length(dgp_list)`.  Mixing
#'   probabilities; need not sum to 1 (they are normalised internally).  Each
#'   element must be strictly positive.
#'
#' @return An object of class `c("ddcm_mixture_dgp", "ddcm_dgp")` that can be
#'   passed to [simulate_dgp()] and [solve_dgp()].
#'
#' @seealso [new_dgp()], [simulate_dgp()], [ddcm_mixture()]
#'
#' @examples
#' \dontrun{
#' dgp1 <- new_dgp(util_fn = util_fn,
#'                 theta = c(cost = -0.08, RC = -7.0),
#'                 transitions = P_list, beta = 0.9)
#' dgp2 <- new_dgp(util_fn = util_fn,
#'                 theta = c(cost = -0.20, RC = -12.0),
#'                 transitions = P_list, beta = 0.9)
#' mix_dgp <- new_mixture_dgp(
#'   dgp_list = list(type1 = dgp1, type2 = dgp2),
#'   weights  = c(0.70, 0.30)
#' )
#' syn <- simulate_dgp(mix_dgp, n_agents = 300, n_periods = 60)
#' }
#'
#' @export
new_mixture_dgp <- function(dgp_list, weights) {
  if (!is.list(dgp_list) || length(dgp_list) < 2L) {
    stop_ddcm("`dgp_list` must be a list of at least 2 `\"ddcm_dgp\"` objects.")
  }
  if (is.null(names(dgp_list))) names(dgp_list) <- paste0("type", seq_along(dgp_list))
  for (i in seq_along(dgp_list)) {
    if (!inherits(dgp_list[[i]], "ddcm_dgp")) {
      stop_ddcm(
        "Element ", i, " of `dgp_list` is not a `\"ddcm_dgp\"` object."
      )
    }
  }

  if (!is.numeric(weights) || length(weights) != length(dgp_list)) {
    stop_ddcm(
      "`weights` must be a numeric vector of length ", length(dgp_list), "."
    )
  }
  if (any(weights <= 0) || anyNA(weights)) {
    stop_ddcm("`weights` must be strictly positive and non-NA.")
  }
  weights <- weights / sum(weights)
  names(weights) <- names(dgp_list)

  # Check dimensional consistency
  n_states_all <- vapply(dgp_list, function(d) d$n_states, integer(1L))
  n_actions_all <- vapply(dgp_list, function(d) d$n_actions, integer(1L))
  if (length(unique(n_states_all)) != 1L || length(unique(n_actions_all)) != 1L) {
    stop_ddcm(
      "All DGPs in `dgp_list` must have the same number of states and actions."
    )
  }

  S <- n_states_all[[1L]]
  K <- n_actions_all[[1L]]

  # Use the first DGP's structural metadata for the outer object
  base_dgp <- dgp_list[[1L]]

  structure(
    list(
      dgp_list      = dgp_list,
      weights       = weights,
      n_types       = length(dgp_list),
      n_states      = S,
      n_actions     = K,
      action_levels = base_dgp$action_levels,
      solved        = FALSE,
      # Delegate field accesses to the first type's DGP for back-compat
      util_fn       = base_dgp$util_fn,
      theta         = base_dgp$theta,
      transitions   = base_dgp$transitions,
      beta          = base_dgp$beta,
      error_dist    = base_dgp$error_dist,
      initial_dist  = base_dgp$initial_dist,
      obs_design    = base_dgp$obs_design,
      error_sep     = base_dgp$error_sep,
      n_sim_draws   = base_dgp$n_sim_draws,
      shock_process = base_dgp$shock_process,
      V             = NULL,
      ccp           = NULL,
      stationary_dist = NULL
    ),
    class = c("ddcm_mixture_dgp", "ddcm_dgp")
  )
}


# -- Internal: simulate a mixture DGP -----------------------------------------

# Dispatched from simulate_dgp() when the DGP is a "ddcm_mixture_dgp".
#
# Simulation strategy:
#   1. Ensure all component DGPs are solved (call solve_dgp on unsolved ones).
#   2. Draw each agent's latent type from the mixing distribution.
#   3. Simulate each agent under its type's DGP using simulate_dgp.
#   4. Stack the results, add a "type" column, and return a combined
#      data.table with class c("ddcm_dgp_sim", ...) plus the mixture
#      metadata attribute "type_weights".
.simulate_mixture_dgp <- function(dgp, n_agents, n_periods, burn_in,
                                  obs_design, seed, verbose) {
  n_agents  <- check_positive_integer(n_agents,  "n_agents")
  n_periods <- check_positive_integer(n_periods, "n_periods")
  burn_in   <- as.integer(burn_in)
  if (burn_in < 0L) stop_ddcm("`burn_in` must be a non-negative integer.")

  .ddcm_restore_seed <- .ddcm_seed_guard(seed)
  on.exit(.ddcm_restore_seed(), add = TRUE)

  n_types <- dgp$n_types
  weights <- dgp$weights

  # Solve any unsolved component DGPs
  dgp_list <- lapply(dgp$dgp_list, function(d) {
    if (!d$solved) {
      if (verbose) message("[ddcm] simulate_mixture_dgp: calling solve_dgp() for a component DGP.")
      solve_dgp(d)
    } else {
      d
    }
  })

  # Draw type assignments for all agents
  type_assignments <- sample.int(n_types, size = n_agents,
                                 replace = TRUE, prob = weights)
  type_counts <- tabulate(type_assignments, nbins = n_types)
  type_names  <- names(dgp$weights)

  # Simulate per type
  pieces <- vector("list", n_types)
  agent_offset <- 0L

  for (k in seq_len(n_types)) {
    nk <- type_counts[k]
    if (nk == 0L) next

    seed_k <- if (!is.null(seed)) seed + k * 10000L else NULL

    sim_k <- simulate_dgp(
      dgp_list[[k]],
      n_agents   = nk,
      n_periods  = n_periods,
      burn_in    = burn_in,
      obs_design = obs_design,
      seed       = seed_k,
      verbose    = verbose
    )

    # Re-index agent IDs to be globally unique
    real_agent_ids <- which(type_assignments == k)
    old_ids <- sort(unique(sim_k$agent_id))
    id_map  <- stats::setNames(real_agent_ids, as.character(old_ids))
    sim_k[, agent_id := id_map[as.character(agent_id)]]
    sim_k[, type := type_names[k]]

    pieces[[k]] <- sim_k
  }

  out <- data.table::rbindlist(pieces[!vapply(pieces, is.null, logical(1L))])
  data.table::setorderv(out, c("agent_id", "period"))

  # Metadata
  data.table::setattr(out, "n_agents",     n_agents)
  data.table::setattr(out, "n_periods",    n_periods)
  data.table::setattr(out, "type_weights", weights)
  data.table::setattr(out, "n_types",      n_types)
  data.table::setattr(out, "class",
                      c("ddcm_dgp_sim", "data.table", "data.frame"))
  out
}
