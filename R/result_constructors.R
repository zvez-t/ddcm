# Shared constructors and validators for solver result objects.

.new_solver_result <- function(fields, class, required) {
  if (!is.list(fields)) {
    stop_ddcm("Internal error: solver result fields must be supplied as a list.")
  }
  .validate_solver_result(fields, required = required)
  structure(fields, class = class)
}

.validate_ddcm_mixture_fit <- function(x) {
  .validate_solver_result(
    x,
    required = c(
      "call", "formula", "n_types", "type_labels", "weights",
      "theta_list", "loglik", "posterior", "bic", "aic", "n_par",
      "n_obs", "n_indiv", "converged", "method", "P", "beta",
      "util_fn", "action_levels", "S", "K", "opts"
    )
  )
  invisible(x)
}

.validate_ddcm_game_fit <- function(x) {
  .validate_solver_result(
    x,
    required = c(
      "theta", "ccps", "loglik", "converged", "game", "algorithm",
      "joint_state_space", "agent_state_spaces", "agent_transitions",
      "n_agents", "agent_names"
    )
  )
  invisible(x)
}

.new_ddcm_nfxp <- function(...) {
  .new_solver_result(
    list(...),
    class = "ddcm_nfxp",
    required = c("theta", "loglik", "V", "ccp", "bellman",
                 "optimizer", "converged")
  )
}

.new_ddcm_ccp <- function(...) {
  .new_solver_result(
    list(...),
    class = "ddcm_ccp",
    required = c("theta", "loglik", "V", "ccp", "npl_iter",
                 "optimizer", "converged")
  )
}

.new_ddcm_mpec <- function(...) {
  .new_solver_result(
    list(...),
    class = "ddcm_mpec",
    required = c("theta", "loglik", "V", "ccp", "constraint_norm",
                 "optimizer", "converged")
  )
}

.new_ddcm_smm <- function(...) {
  .new_solver_result(
    list(...),
    class = "ddcm_smm",
    required = c("theta", "loglik", "V", "ccp", "converged",
                 "obj_value", "moments_hat", "moments_model",
                 "weight_matrix", "optimizer")
  )
}

.new_ddcm_gmm <- function(...) {
  .new_solver_result(
    list(...),
    class = "ddcm_gmm",
    required = c("theta", "loglik", "V", "ccp", "converged",
                 "obj_value", "moments_hat", "moments_model",
                 "weight_matrix", "stationary_dist", "optimizer")
  )
}

.new_ddcm_mixture <- function(...) {
  out <- structure(list(...), class = "ddcm_mixture")
  .validate_ddcm_mixture_fit(out)
  out
}

.new_ddcm_game <- function(result, game, algorithm, joint_state_space,
                           agent_state_spaces, agent_transitions,
                           n_agents, agent_names) {
  out <- structure(
    c(
      result,
      list(
        game = game,
        algorithm = algorithm,
        joint_state_space = joint_state_space,
        agent_state_spaces = agent_state_spaces,
        agent_transitions = agent_transitions,
        n_agents = n_agents,
        agent_names = agent_names
      )
    ),
    class = "ddcm_game"
  )
  .validate_ddcm_game_fit(out)
  out
}