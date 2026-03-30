# Finite-Mixture Estimation -- Extension 6b.
#
# Provides a full finite-mixture DDC estimator with both MLE-NFXP and
# EM-NFXP outer loops, per-individual log-likelihood infrastructure,
# mixture DGP simulation via new_mixture_dgp(), and BIC-based type-count
# selection via select_n_types().
#
# Main user-facing functions:
#   ddcm_mixture()         -- top-level MLE or EM finite-mixture estimator
#   new_mixture_dgp()      -- declare a mixture of structural DGPs
#   select_n_types()       -- BIC-guided type-count selection
#   indiv_loglik()         -- vectorised per-individual log-likelihood
#
# Internal helpers (not exported):
#   .unpack_mixture_par()  -- flat optimisation vector -> per-type param lists
#   .pack_mixture_par()    -- per-type param lists + weights -> flat vector
#   .mix_bounds()          -- construct joint lower/upper bound vectors
#   .extract_obs_indices() -- pre-extract obs_s / obs_a / trans triples
#   .build_type_bellman()  -- Bellman solve for a single type
#   .mixture_free_params() -- count of free parameters


# -- Individual log-likelihood -------------------------------------------------

#' Vectorised per-individual log-likelihood contribution
#'
#' Computes each individual's **total** log-likelihood under a given type's
#' CCP matrix and (optionally) transition matrix.  Individuals are identified
#' by `id_var` via `rowsum()` aggregation.  This is the building block for
#' both the E-step and the observable-data log-likelihood in finite-mixture
#' estimation.
#'
#' @param ccp         S - K matrix of conditional choice probabilities.
#' @param P_dense     A list of K dense S - S numeric matrices (row-stochastic),
#'   or `NULL`.  When non-`NULL`, the transition log-likelihood component is
#'   also included.
#' @param obs_s       Integer vector of observed state indices (1..S).
#' @param obs_a       Integer vector of observed action indices (1..K).
#' @param group       Integer vector mapping each row to an individual (must
#'   be 1-based and contiguous, as produced by `.extract_obs_indices()`).
#'   Length must equal `length(obs_s)`.
#' @param n_indiv     Total number of individuals.
#' @param trans_from  Integer vector of from-state indices (for transition LL),
#'   or `NULL`.
#' @param trans_act   Integer vector of action indices for transitions, or `NULL`.
#' @param trans_to    Integer vector of to-state indices, or `NULL`.
#' @param trans_group Integer vector mapping each transition triple to an
#'   individual, or `NULL`.
#'
#' @return Numeric vector of length `n_indiv`.  Element `i` is
#'   \eqn{\ell_{ik} = \sum_t [\log P(a_t|s_t) + \log P(s_{t+1}|s_t,a_t)]}.
#' @export
indiv_loglik <- function(ccp, P_dense, obs_s, obs_a, group, n_indiv,
                         trans_from = NULL, trans_act = NULL, trans_to = NULL,
                         trans_group = NULL) {
  if (!is.matrix(ccp) || !is.numeric(ccp)) {
    stop_ddcm("`ccp` must be a numeric S x K matrix.")
  }
  if (!is.integer(obs_s) || !is.integer(obs_a)) {
    stop_ddcm("`obs_s` and `obs_a` must be integer vectors.")
  }
  n_obs <- length(obs_s)
  if (length(obs_a) != n_obs || length(group) != n_obs) {
    stop_ddcm("`obs_s`, `obs_a`, and `group` must have equal length.")
  }
  if (!is.integer(group) || any(group < 1L) || any(group > n_indiv)) {
    stop_ddcm("`group` must be a positive integer vector with max <= n_indiv.")
  }

  # Choice component
  log_choice <- log(pmax(ccp[cbind(obs_s, obs_a)], .Machine$double.eps))
  choice_ll_indiv <- as.numeric(rowsum(log_choice, group, reorder = FALSE))

  # Transition component (optional)
  if (!is.null(trans_from) && !is.null(P_dense) && length(trans_from) > 0L) {
    if (is.null(trans_group)) {
      stop_ddcm("`trans_group` must be provided when `trans_from` is non-NULL.")
    }
    K      <- length(P_dense)
    log_tr <- numeric(length(trans_from))
    for (k in seq_len(K)) {
      idx <- which(trans_act == k)
      if (length(idx) == 0L) next
      Pk        <- P_dense[[k]]
      log_tr[idx] <- log(pmax(Pk[cbind(trans_from[idx], trans_to[idx])],
                               .Machine$double.eps))
    }
    trans_ll_indiv <- as.numeric(rowsum(log_tr, trans_group, reorder = FALSE))
    choice_ll_indiv + trans_ll_indiv
  } else {
    choice_ll_indiv
  }
}


# -- Parameter packing helpers -------------------------------------------------

# Unpack a flat optimisation vector into:
#   - theta_list: K-element list of type-specific theta vectors
#   - gamma_list: K-element list of type-specific gamma vectors (may be shared)
#   - pi_logit:   (K-1)-vector of logit-parameterised mixing weights
# spec: output of .mixture_spec_dims()
.unpack_mixture_par <- function(par, spec) {
  K <- spec$n_types
  out_theta <- vector("list", K)
  out_gamma <- vector("list", K)

  for (k in seq_len(K)) {
    out_theta[[k]] <- par[spec$theta_idx[[k]]]
    names(out_theta[[k]]) <- spec$theta_nms
    out_gamma[[k]] <- if (!is.null(spec$gamma_idx[[k]])) {
      gv <- par[spec$gamma_idx[[k]]]
      names(gv) <- spec$gamma_nms
      gv
    } else NULL
  }
  pi_logit <- par[spec$pi_idx]

  list(theta_list = out_theta, gamma_list = out_gamma, pi_logit = pi_logit)
}

# Compute mixing weights from the (K-1) logit parameterisation.
# Ensures all weights are strictly positive and sum to 1.
# Guard against floating-point underflow: exp(x) flushes to 0 for x < -745,
# which can happen when nlminb drives pi_logit to extreme values.
.pi_from_logit <- function(pi_logit) {
  K       <- length(pi_logit) + 1L
  raw     <- c(pi_logit, 0.0)   # last type is the reference (0)
  raw     <- raw - max(raw)      # numerical stability
  weights <- exp(raw)
  w       <- weights / sum(weights)
  # Apply a floor equal to the smallest positive normal double to prevent
  # any type from receiving exactly-zero weight due to underflow.
  if (anyNA(w) || any(w <= 0)) {
    w <- pmax(w, .Machine$double.xmin)
    w <- w / sum(w)
  }
  w
}

# Pack per-type theta lists + gamma lists + pi_logit back into a flat vector.
# This is used for extracting good starting values and for diagnostics.
.pack_mixture_par <- function(theta_list, gamma_list, pi_logit, spec) {
  K   <- length(theta_list)
  par <- numeric(spec$n_par)
  for (k in seq_len(K)) {
    par[spec$theta_idx[[k]]] <- theta_list[[k]]
    if (!is.null(spec$gamma_idx[[k]])) {
      par[spec$gamma_idx[[k]]] <- gamma_list[[k]]
    }
  }
  par[spec$pi_idx] <- pi_logit
  par
}

# Compute the parameter-index spec from the shared/free mapping.
#
# theta_init_list : list of K numeric vectors (same length)
# gamma_init_list : list of K numeric vectors (or NULLs when no gamma)
# shared          : list with elements "theta" and/or "gamma" giving names
#                   of parameters that are SHARED across types.
#                   Parameters not in the shared list are FREE per type.
#
# Returns a list with:
#   n_par      total number of free parameters in the flat vector
#   n_types    K
#   theta_idx  list of K index vectors into par (possibly identical for shared)
#   gamma_idx  list of K index vectors (possibly NULL or shared)
#   pi_idx     index vector for the (K-1) pi_logit parameters
#   par_names  character vector of length n_par
.mixture_spec_dims <- function(theta_init_list, gamma_init_list, shared, n_types) {
  K         <- n_types
  p_theta   <- length(theta_init_list[[1L]])
  has_gamma <- !is.null(gamma_init_list) && !all(vapply(gamma_init_list, is.null, logical(1L)))
  p_gamma   <- if (has_gamma) length(gamma_init_list[[1L]]) else 0L

  theta_nms <- names(theta_init_list[[1L]])
  if (is.null(theta_nms)) theta_nms <- paste0("theta_", seq_len(p_theta))

  gamma_nms <- if (has_gamma) names(gamma_init_list[[1L]]) else character(0L)
  if (has_gamma && is.null(gamma_nms)) gamma_nms <- paste0("gamma_", seq_len(p_gamma))

  shared_theta <- intersect(shared$theta %||% character(0L), theta_nms)
  free_theta   <- setdiff(theta_nms, shared_theta)

  shared_gamma <- intersect(shared$gamma %||% character(0L), gamma_nms)
  free_gamma   <- setdiff(gamma_nms, shared_gamma)

  # Build index map: for each type k, theta_idx[[k]] gives which columns of par
  # to use for theta_k.
  par_names  <- character(0L)
  theta_idx  <- vector("list", K)
  gamma_idx  <- vector("list", K)

  # First slot(s): shared theta parameters (one copy)
  shared_theta_base <- seq_along(shared_theta)  # 1..n_shared_theta
  par_names <- c(par_names, if (length(shared_theta) > 0L) paste0(shared_theta, "_shared") else character(0L))

  # Next: free theta parameters per type
  free_theta_start <- length(par_names) + 1L
  free_theta_base  <- seq_len(p_theta - length(shared_theta))
  for (k in seq_len(K)) {
    offset <- free_theta_start + (k - 1L) * length(free_theta)
    idxs   <- offset + seq_along(free_theta) - 1L
    par_names <- if (k == 1L) {
      c(par_names, paste0(free_theta, "_t", k))
    } else {
      c(par_names, paste0(free_theta, "_t", k))
    }
  }

  # For each type, build the full theta index by interleaving shared + free slots
  shared_pos <- match(shared_theta, theta_nms)   # positions in theta_nms
  free_pos   <- match(free_theta,   theta_nms)   # positions in theta_nms

  for (k in seq_len(K)) {
    idx_full <- integer(p_theta)
    if (length(shared_theta) > 0L) idx_full[shared_pos] <- shared_theta_base
    if (length(free_theta)   > 0L) {
      base_off <- length(shared_theta) + (k - 1L) * length(free_theta)
      idx_full[free_pos] <- base_off + seq_along(free_theta)
    }
    theta_idx[[k]] <- idx_full
  }

  n_theta_pars <- length(shared_theta) + K * length(free_theta)

  # Gamma parameters (analogous)
  n_gamma_pars <- 0L
  if (has_gamma && p_gamma > 0L) {
    shared_gamma_base <- n_theta_pars + seq_along(shared_gamma)
    par_names <- c(par_names,
                   if (length(shared_gamma) > 0L) paste0(shared_gamma, "_g_shared")
                   else character(0L))

    free_gamma_start <- n_theta_pars + length(shared_gamma) + 1L
    for (k in seq_len(K)) {
      par_names <- c(par_names, paste0(free_gamma, "_g_t", k))
    }

    shared_gpos <- match(shared_gamma, gamma_nms)
    free_gpos   <- match(free_gamma,   gamma_nms)

    for (k in seq_len(K)) {
      idx_full <- integer(p_gamma)
      if (length(shared_gamma) > 0L) idx_full[shared_gpos] <- shared_gamma_base
      if (length(free_gamma)   > 0L) {
        base_off <- n_theta_pars + length(shared_gamma) + (k - 1L) * length(free_gamma)
        idx_full[free_gpos] <- base_off + seq_along(free_gamma)
      }
      gamma_idx[[k]] <- idx_full
    }
    n_gamma_pars <- length(shared_gamma) + K * length(free_gamma)
  } else {
    for (k in seq_len(K)) gamma_idx[k] <- list(NULL)
  }

  n_theta_gamma <- n_theta_pars + n_gamma_pars

  # Pi logit: (K-1) free parameters at the end
  pi_idx    <- n_theta_gamma + seq_len(K - 1L)
  par_names <- c(par_names, paste0("pi_logit_", seq_len(K - 1L)))

  n_par <- n_theta_gamma + K - 1L

  list(
    n_par      = n_par,
    n_types    = K,
    theta_idx  = theta_idx,
    gamma_idx  = gamma_idx,
    pi_idx     = pi_idx,
    par_names  = par_names,
    p_theta    = p_theta,
    p_gamma    = p_gamma,
    has_gamma  = has_gamma,
    theta_nms  = theta_nms,
    gamma_nms  = gamma_nms
  )
}


# -- Observation index extraction ----------------------------------------------

# Extract obs_s, obs_a, group, trans triples, and trans_group from a data.table.
# Returns a list used by indiv_loglik() and the mixture objective.
#
# id_var: panel unit identifier column name (must be present; assign a single
#         constant "agent_id" column if the data has no id).
# state_var, action_var, time_var: column names.
# action_levels: character vector of K action labels.
#
# Returns:
#   obs_s        integer vector  (N rows)
#   obs_a        integer vector  (N rows)
#   group        integer vector  (N rows): individual index 1..n_indiv
#   indiv_ids    character/integer vector of the original unit IDs
#   n_indiv      integer
#   trans_from   integer vector  (N' transitions)
#   trans_act    integer vector  (N' transitions)
#   trans_to     integer vector  (N' transitions)
#   trans_group  integer vector  (N' transitions): individual index 1..n_indiv
.extract_obs_indices <- function(dt, state_var, action_var, action_levels,
                                 id_var, time_var) {
  # Resolve id_var: create a temporary one if NULL (single unit)
  if (is.null(id_var)) {
    dt <- data.table::copy(dt)
    dt[, .tmp_id__ := 1L]
    id_var <- ".tmp_id__"
    cleanup <- TRUE
  } else {
    dt <- data.table::copy(dt)
    cleanup <- FALSE
  }

  # Sort
  sort_cols <- c(id_var, time_var)
  data.table::setorderv(dt, sort_cols)

  # Map unit IDs to contiguous 1..n_indiv integers
  indiv_ids <- unique(dt[[id_var]])
  n_indiv   <- length(indiv_ids)
  dt[, .group__ := match(get(id_var), indiv_ids)]

  obs_s <- as.integer(dt[[state_var]])
  obs_a <- match(dt[[action_var]], action_levels)
  group <- dt$.group__

  if (anyNA(obs_a)) {
    stop_ddcm(
      "Some observed actions are not in the action levels. ",
      "Ensure data and transitions were built from the same action set."
    )
  }

  # Transition triples
  by_cols <- id_var
  dt[, .to_state__ := data.table::shift(get(state_var), n = 1L, type = "lead"),
     by = by_cols]
  if (!is.null(time_var)) {
    dt[, .tdiff__ :=
         data.table::shift(get(time_var), n = 1L, type = "lead") - get(time_var),
       by = by_cols]
    dt_tr <- dt[.tdiff__ == 1L & !is.na(.to_state__)]
  } else {
    dt_tr <- dt[!is.na(.to_state__)]
  }

  if (nrow(dt_tr) > 0L) {
    trans_from  <- as.integer(dt_tr[[state_var]])
    trans_act   <- match(dt_tr[[action_var]], action_levels)
    trans_to    <- as.integer(dt_tr$.to_state__)
    trans_group <- dt_tr$.group__
  } else {
    trans_from  <- integer(0L)
    trans_act   <- integer(0L)
    trans_to    <- integer(0L)
    trans_group <- integer(0L)
  }

  list(
    obs_s       = obs_s,
    obs_a       = obs_a,
    group       = group,
    indiv_ids   = indiv_ids,
    n_indiv     = n_indiv,
    trans_from  = trans_from,
    trans_act   = trans_act,
    trans_to    = trans_to,
    trans_group = trans_group
  )
}


# -- Bellman solve for a single type ------------------------------------------

# Helper: run bellman_operator for one type's parameters.
# Returns bel (the bellman output) or NULL on failure.
.build_type_bellman <- function(theta_k, gamma_k, util_fn, P, S, K,
                                action_levels, beta, bellman_tol,
                                bellman_iter, inner_algo, engine,
                                error_dist, transition_model,
                                m, k_eval, omega, frac, seed,
                                n_coarse, coarse_tol) {
  # Rebuild transitions if a transition_model is provided
  P_k <- if (!is.null(transition_model) && !is.null(gamma_k)) {
    tryCatch(
      build_P_from_gamma(transition_model, gamma_k, S, K, action_levels),
      error = function(e) NULL
    )
  } else {
    P
  }
  if (is.null(P_k)) return(NULL)

  util <- tryCatch(
    .base_util_from_fn(util_fn, theta_k, S, K),
    error = function(e) NULL
  )
  if (is.null(util)) return(NULL)

  tryCatch(
    bellman_operator(util, P_k, beta,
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
                     coarse_tol = coarse_tol),
    error = function(e) NULL
  )
}


# -- Mixture observed-data log-likelihood -------------------------------------

# Internal: Compute the observed-data log-likelihood matrix (n_indiv x K)
# and the scalar total log-likelihood.
#
# Returns list(loglik_mat, total_ll) where loglik_mat[i, k] = ell_{ik}.
.compute_loglik_mat <- function(theta_list, gamma_list, weights, util_fn, P,
                                S, K, beta, action_levels, transition_model,
                                obs_info, bellman_tol, bellman_iter,
                                inner_algo, engine, error_dist,
                                m, k_eval, omega, frac, seed,
                                n_coarse, coarse_tol) {
  n_types    <- length(theta_list)
  n_indiv    <- obs_info$n_indiv
  loglik_mat <- matrix(NA_real_, n_indiv, n_types)
  has_trans  <- length(obs_info$trans_from) > 0L

  for (k in seq_len(n_types)) {
    bel_k <- .build_type_bellman(
      theta_k          = theta_list[[k]],
      gamma_k          = gamma_list[[k]],
      util_fn          = util_fn,
      P                = P,
      S                = S,
      K                = K,
      action_levels    = action_levels,
      beta             = beta,
      bellman_tol      = bellman_tol,
      bellman_iter     = bellman_iter,
      inner_algo       = inner_algo,
      engine           = engine,
      error_dist       = error_dist,
      transition_model = transition_model,
      m = m, k_eval = k_eval, omega = omega,
      frac = frac, seed = seed,
      n_coarse = n_coarse, coarse_tol = coarse_tol
    )
    if (is.null(bel_k)) {
      loglik_mat[, k] <- -1e15
      next
    }

    # P_dense for transition component (only if gamma_k given)
    P_k_dense <- if (!is.null(transition_model) && !is.null(gamma_list[[k]])) {
      P_k_obj <- tryCatch(
        build_P_from_gamma(transition_model, gamma_list[[k]], S, K, action_levels),
        error = function(e) NULL
      )
      if (is.null(P_k_obj)) NULL else lapply(P_k_obj, as.matrix)
    } else if (has_trans) {
      lapply(P, as.matrix)
    } else {
      NULL
    }

    loglik_mat[, k] <- indiv_loglik(
      ccp         = bel_k$ccp,
      P_dense     = P_k_dense,
      obs_s       = obs_info$obs_s,
      obs_a       = obs_info$obs_a,
      group       = obs_info$group,
      n_indiv     = n_indiv,
      trans_from  = if (has_trans) obs_info$trans_from  else NULL,
      trans_act   = if (has_trans) obs_info$trans_act   else NULL,
      trans_to    = if (has_trans) obs_info$trans_to    else NULL,
      trans_group = if (has_trans) obs_info$trans_group else NULL
    )
    # Guard: replace any non-finite values with a large penalty
    bad <- !is.finite(loglik_mat[, k])
    if (any(bad)) loglik_mat[bad, k] <- -1e15
  }

  # Observed-data LL: sum_i log(sum_k pi_k * exp(ell_ik))
  log_pi     <- log(pmax(weights, .Machine$double.eps))
  log_joint  <- sweep(loglik_mat, 2L, log_pi, "+")
  row_max    <- apply(log_joint, 1L, max)
  total_ll   <- sum(row_max + log(rowSums(exp(log_joint - row_max))))

  list(loglik_mat = loglik_mat, total_ll = total_ll)
}


# -- MLE objective -------------------------------------------------------------

# Build the MLE negative log-likelihood closure.
.make_mle_nll <- function(spec, util_fn, P, S, K, beta, action_levels,
                          transition_model, obs_info, bellman_tol,
                          bellman_iter, inner_algo, engine, error_dist,
                          m, k_eval, omega, frac, seed, n_coarse, coarse_tol) {
  function(par) {
    unpacked <- .unpack_mixture_par(par, spec)
    weights  <- .pi_from_logit(unpacked$pi_logit)
    res <- tryCatch(
      .compute_loglik_mat(
        theta_list       = unpacked$theta_list,
        gamma_list       = unpacked$gamma_list,
        weights          = weights,
        util_fn          = util_fn,
        P                = P,
        S                = S,
        K                = K,
        beta             = beta,
        action_levels    = action_levels,
        transition_model = transition_model,
        obs_info         = obs_info,
        bellman_tol      = bellman_tol,
        bellman_iter     = bellman_iter,
        inner_algo       = inner_algo,
        engine           = engine,
        error_dist       = error_dist,
        m = m, k_eval = k_eval, omega = omega,
        frac = frac, seed = seed,
        n_coarse = n_coarse, coarse_tol = coarse_tol
      ),
      error = function(e) NULL
    )
    if (is.null(res) || is.na(res$total_ll)) return(1e15)
    -res$total_ll
  }
}


# -- EM-NFXP loop --------------------------------------------------------------

#' Run the EM-NFXP loop for finite-mixture estimation
#'
#' @description
#' Iterates between:
#' \describe{
#'   \item{E-step}{Compute posterior type weights
#'     \eqn{\tau_{ik} = \pi_k \exp(\ell_{ik}) / \sum_{k'} \pi_{k'}
#'     \exp(\ell_{ik'})} via [em_iterate()].}
#'   \item{M-step}{For each type \eqn{k}, maximise
#'     \eqn{Q_k = \sum_i \tau_{ik} \ell_{ik}(\theta_k, \gamma_k)}
#'     using `stats::nlminb()` with a single Bellman inner loop per
#'     function evaluation.  Then update
#'     \eqn{\hat\pi_k = \bar\tau_{\cdot k}}.}
#' }
#'
#' @param theta_init_list List of K numeric vectors of starting utility values.
#' @param gamma_init_list List of K numeric vectors of starting transition
#'   values, or `NULL`.
#' @param weights_init  Numeric vector of K initial mixing probabilities.
#' @param util_fn       Utility closure.
#' @param P             A `ddcm_transitions` object.
#' @param S,K           State and action counts.
#' @param beta          Discount factor.
#' @param action_levels Character vector of action levels.
#' @param transition_model Optional `"ddcm_transition_model"` spec.
#' @param obs_info      Output of [`.extract_obs_indices()`].
#' @param lower_list,upper_list Lists of K bound vectors for theta.
#' @param lower_gamma_list,upper_gamma_list Lists of K bound vectors for gamma.
#' @param em_control    Named list with elements `max_iter` (default 40),
#'   `tol` (default 1e-5), and `mstep_control` (passed to `nlminb`).
#' @param bellman_tol,bellman_iter,inner_algo,engine,error_dist,m,k_eval,
#'   omega,frac,seed,n_coarse,coarse_tol  Bellman tuning.
#'
#' @return A list with:
#'   \describe{
#'     \item{`theta_list`}{List of K estimated theta vectors.}
#'     \item{`gamma_list`}{List of K estimated gamma vectors (or NULLs).}
#'     \item{`weights`}{K mixing probabilities.}
#'     \item{`loglik_mat`}{n_indiv - K matrix of per-individual type LLs.}
#'     \item{`posterior`}{n_indiv - K posterior type-probability matrix.}
#'     \item{`loglik`}{Scalar observed-data log-likelihood.}
#'     \item{`ll_path`}{Vector of observed-data LL across EM iterations.}
#'     \item{`iter`}{Number of completed EM iterations.}
#'     \item{`converged`}{Logical convergence flag.}
#'   }
#' @keywords internal
em_mixture_loop <- function(theta_init_list, gamma_init_list, weights_init,
                            util_fn, P, S, K, beta, action_levels,
                            transition_model, obs_info,
                            spec = NULL, shared = list(),
                            lower_list = NULL, upper_list = NULL,
                            lower_gamma_list = NULL, upper_gamma_list = NULL,
                            em_control    = list(),
                            bellman_tol   = 1e-10,
                            bellman_iter  = 10000L,
                            inner_algo    = "auto",
                            engine        = "auto",
                            error_dist    = "ev1",
                            m             = 5L,
                            k_eval        = 20L,
                            omega         = 1.5,
                            frac          = 0.3,
                            seed          = 42L,
                            n_coarse      = NULL,
                            coarse_tol    = NULL) {
  max_iter   <- em_control$max_iter    %||% 40L
  tol        <- em_control$tol         %||% 1e-5
  ms_ctrl    <- em_control$mstep_control %||% list()

  n_types  <- length(theta_init_list)
  n_indiv  <- obs_info$n_indiv
  has_gamma <- !is.null(gamma_init_list) &&
    !all(vapply(gamma_init_list, is.null, logical(1L)))

  theta_list  <- theta_init_list
  gamma_list  <- if (has_gamma) gamma_init_list else vector("list", n_types)
  weights     <- weights_init / sum(weights_init)
  ll_path     <- numeric(max_iter)
  converged   <- FALSE

  for (iter in seq_len(max_iter)) {
    # -- E step: evaluate ell_ik for current params --------------------------
    res <- .compute_loglik_mat(
      theta_list       = theta_list,
      gamma_list       = gamma_list,
      weights          = weights,
      util_fn          = util_fn,
      P                = P,
      S                = S,
      K                = K,
      beta             = beta,
      action_levels    = action_levels,
      transition_model = transition_model,
      obs_info         = obs_info,
      bellman_tol      = bellman_tol,
      bellman_iter     = bellman_iter,
      inner_algo       = inner_algo,
      engine           = engine,
      error_dist       = error_dist,
      m = m, k_eval = k_eval, omega = omega,
      frac = frac, seed = seed,
      n_coarse = n_coarse, coarse_tol = coarse_tol
    )

    em_res <- em_iterate(
      loglik_mat   = res$loglik_mat,
      weights_init = weights,
      max_iter     = 1L,
      tol          = 1e-12
    )
    tau     <- em_res$posterior    # n_indiv x K
    weights <- em_res$weights

    ll_path[iter] <- res$total_ll

    # -- M step ----------------------------------------------------------------
    # Detect shared parameters
    shared_theta_nms <- if (!is.null(spec)) intersect(
      shared$theta %||% character(0L), spec$theta_nms) else character(0L)
    shared_gamma_nms <- if (!is.null(spec) && has_gamma) intersect(
      shared$gamma %||% character(0L), spec$gamma_nms) else character(0L)
    has_shared_params <- length(shared_theta_nms) > 0L ||
                         length(shared_gamma_nms) > 0L

    if (has_shared_params) {
      # -- Joint M-step: optimise packed structural vector -------------------
      # Shared parameters appear once in the packed vector, so the constraint
      # is enforced automatically by the parameterisation.
      n_struct  <- spec$n_par - (n_types - 1L)
      pi_dummy  <- rep(0, n_types - 1L)
      par_struct <- .pack_mixture_par(theta_list, gamma_list,
                                      pi_dummy, spec)[seq_len(n_struct)]

      # Bounds for structural parameters (tightest across types)
      lo_full <- rep(-Inf, spec$n_par)
      hi_full <- rep( Inf, spec$n_par)
      for (kk in seq_len(n_types)) {
        lo_full[spec$theta_idx[[kk]]] <- pmax(
          lo_full[spec$theta_idx[[kk]]],
          lower_list[[kk]] %||% rep(-Inf, spec$p_theta))
        hi_full[spec$theta_idx[[kk]]] <- pmin(
          hi_full[spec$theta_idx[[kk]]],
          upper_list[[kk]] %||% rep( Inf, spec$p_theta))
        if (!is.null(spec$gamma_idx[[kk]])) {
          lo_full[spec$gamma_idx[[kk]]] <- pmax(
            lo_full[spec$gamma_idx[[kk]]],
            lower_gamma_list[[kk]] %||% rep(-Inf, spec$p_gamma))
          hi_full[spec$gamma_idx[[kk]]] <- pmin(
            hi_full[spec$gamma_idx[[kk]]],
            upper_gamma_list[[kk]] %||% rep( Inf, spec$p_gamma))
        }
      }
      lo_struct <- lo_full[seq_len(n_struct)]
      hi_struct <- hi_full[seq_len(n_struct)]

      # Q-function: negative expected complete-data log-likelihood
      Q_joint <- function(ps) {
        pf <- c(ps, pi_dummy)
        up <- .unpack_mixture_par(pf, spec)
        res_q <- tryCatch(
          .compute_loglik_mat(
            theta_list = up$theta_list, gamma_list = up$gamma_list,
            weights = weights, util_fn = util_fn,
            P = P, S = S, K = K, beta = beta,
            action_levels = action_levels,
            transition_model = transition_model, obs_info = obs_info,
            bellman_tol = bellman_tol, bellman_iter = bellman_iter,
            inner_algo = inner_algo, engine = engine,
            error_dist = error_dist,
            m = m, k_eval = k_eval, omega = omega,
            frac = frac, seed = seed,
            n_coarse = n_coarse, coarse_tol = coarse_tol),
          error = function(e) NULL)
        if (is.null(res_q)) return(1e15)
        -sum(tau * res_q$loglik_mat)
      }

      sc_struct  <- pmax(abs(par_struct), 1e-4)
      ctrl_joint <- ms_ctrl
      ctrl_joint$scale <- NULL
      opt_joint <- tryCatch(
        stats::nlminb(par_struct, Q_joint,
                      scale = sc_struct, lower = lo_struct, upper = hi_struct,
                      control = ctrl_joint),
        error = function(e) NULL)

      if (!is.null(opt_joint)) {
        pf <- c(opt_joint$par, pi_dummy)
        up <- .unpack_mixture_par(pf, spec)
        theta_list <- up$theta_list
        if (has_gamma) gamma_list <- up$gamma_list
      }

    } else {
      # -- Per-type M-step (no shared parameters) ---------------------------
    for (k in seq_len(n_types)) {
      tau_k <- tau[, k]   # length n_indiv

      # Weighted choice log-likelihood (expand from per-individual to per-obs)
      # tau_k[group[i]] is the weight for observation i under type k
      tau_obs  <- tau_k[obs_info$group]
      has_tr   <- length(obs_info$trans_from) > 0L
      tau_tr   <- if (has_tr) tau_k[obs_info$trans_group] else NULL

      # Build weighted NLL closure for type k
      nll_k <- function(par_k) {
        p_theta <- length(theta_init_list[[k]])
        theta_k <- par_k[seq_len(p_theta)]
        gamma_k <- if (has_gamma && length(par_k) > p_theta)
          par_k[p_theta + seq_len(length(gamma_init_list[[k]]))] else NULL

        P_k <- if (!is.null(transition_model) && !is.null(gamma_k)) {
          tryCatch(
            build_P_from_gamma(transition_model, gamma_k, S, K, action_levels),
            error = function(e) NULL
          )
        } else P
        if (is.null(P_k)) return(1e15)

        util_k <- tryCatch(
          .base_util_from_fn(util_fn, theta_k, S, K),
          error = function(e) NULL
        )
        if (is.null(util_k)) return(1e15)

        bel_k <- tryCatch(
          bellman_operator(util_k, P_k, beta,
                           tol = bellman_tol, max_iter = bellman_iter,
                           inner_algo = inner_algo, engine = engine,
                           error_dist = error_dist, m = m, k_eval = k_eval,
                           omega = omega, frac = frac, seed = seed,
                           n_coarse = n_coarse, coarse_tol = coarse_tol),
          error = function(e) NULL
        )
        if (is.null(bel_k)) return(1e15)

        log_choice <- log(pmax(
          bel_k$ccp[cbind(obs_info$obs_s, obs_info$obs_a)],
          .Machine$double.eps
        ))
        q_choice <- -sum(tau_obs * log_choice)

        q_trans <- 0.0
        if (has_tr && !is.null(P_k)) {
          P_k_d <- lapply(P_k, as.matrix)
          K2    <- length(P_k_d)
          for (kk in seq_len(K2)) {
            idx <- which(obs_info$trans_act == kk)
            if (length(idx) == 0L) next
            Pkk   <- P_k_d[[kk]]
            probs <- Pkk[cbind(obs_info$trans_from[idx], obs_info$trans_to[idx])]
            q_trans <- q_trans - sum(
              tau_tr[idx] * log(pmax(probs, .Machine$double.eps))
            )
          }
        }

        q_choice + q_trans
      }

      par0_k <- theta_list[[k]]
      lo_k   <- lower_list[[k]] %||% rep(-Inf, length(par0_k))
      hi_k   <- upper_list[[k]] %||% rep(Inf,  length(par0_k))

      if (has_gamma && !is.null(gamma_list[[k]])) {
        par0_k <- c(par0_k, gamma_list[[k]])
        lo_k   <- c(lo_k,   lower_gamma_list[[k]] %||% rep(-Inf, length(gamma_list[[k]])))
        hi_k   <- c(hi_k,   upper_gamma_list[[k]] %||% rep(Inf,  length(gamma_list[[k]])))
      }

      sc_k  <- pmax(abs(par0_k), 1e-4)
      ctrl_k <- ms_ctrl
      ctrl_k$scale <- NULL

      opt_k <- tryCatch(
        stats::nlminb(par0_k, nll_k,
                      scale = sc_k, lower = lo_k, upper = hi_k,
                      control = ctrl_k),
        error = function(e) NULL
      )

      if (!is.null(opt_k)) {
        p_th  <- length(theta_init_list[[k]])
        theta_list[[k]] <- opt_k$par[seq_len(p_th)]
        if (has_gamma && length(opt_k$par) > p_th) {
          gamma_list[[k]] <- opt_k$par[p_th + seq_len(length(gamma_init_list[[k]]))]
        }
      }
    }  # end per-type M-step
    }  # end has_shared_params else

    # -- Convergence check ---------------------------------------------------
    if (iter > 1L && abs(ll_path[iter] - ll_path[iter - 1L]) < tol) {
      converged <- TRUE
      ll_path   <- ll_path[seq_len(iter)]
      break
    }
  }

  if (!converged) ll_path <- ll_path[seq_len(min(iter, max_iter))]

  # Final E-step for the posterior
  res_final <- .compute_loglik_mat(
    theta_list       = theta_list,
    gamma_list       = gamma_list,
    weights          = weights,
    util_fn          = util_fn,
    P                = P,
    S                = S,
    K                = K,
    beta             = beta,
    action_levels    = action_levels,
    transition_model = transition_model,
    obs_info         = obs_info,
    bellman_tol      = bellman_tol,
    bellman_iter     = bellman_iter,
    inner_algo       = inner_algo,
    engine           = engine,
    error_dist       = error_dist,
    m = m, k_eval = k_eval, omega = omega,
    frac = frac, seed = seed,
    n_coarse = n_coarse, coarse_tol = coarse_tol
  )
  em_final <- em_iterate(res_final$loglik_mat, weights_init = weights,
                         max_iter = 1L, tol = 1e-12)

  list(
    theta_list  = theta_list,
    gamma_list  = if (has_gamma) gamma_list else NULL,
    weights     = weights,
    loglik_mat  = res_final$loglik_mat,
    posterior   = em_final$posterior,
    loglik      = res_final$total_ll,
    ll_path     = ll_path,
    iter        = length(ll_path),
    converged   = converged
  )
}


# -- Count free parameters -----------------------------------------------------

.mixture_free_params <- function(spec) {
  # Shared theta + free theta per type + shared gamma + free gamma per type
  # + (K-1) pi_logit
  spec$n_par
}


# -- Top-level estimator -------------------------------------------------------

#' Estimate a finite-mixture DDC model
#'
#' @description
#' Fits a discrete finite-mixture of structural DDC models.  Each of the
#' \eqn{K} unobserved types has its own per-period utility parameters
#' \eqn{\theta_k} and (optionally) transition parameters \eqn{\gamma_k}.
#' Some parameters may be declared as **shared** across types via the
#' `shared` argument.
#'
#' Two estimation approaches are available via `method`:
#' \describe{
#'   \item{`"mle"`}{Full maximum-likelihood via `nlminb` over the flat
#'     parameter vector \eqn{(\theta_1,\ldots,\theta_K, \pi_1,\ldots,\pi_{K-1})}.
#'     Recovers the global optimum when starting values are well chosen.}
#'   \item{`"em"`}{EM-NFXP: alternates between E-step (posterior type weights
#'     via [em_iterate()]) and M-step (per-type `nlminb` with weighted
#'     Bellman solves).  Guaranteed log-likelihood ascent; cheaper per
#'     iteration than MLE.}
#' }
#'
#' @section Utility convention:
#' `util_fn` must have signature `function(theta, S, K)` returning an
#' S - K matrix.  This is the same convention as [ddcm()].  All types share
#' the *same* utility function; the types differ only in their parameter
#' values (and optionally their transition parameters).
#'
#' @param data     A `data.frame` or `data.table` of panel observations with
#'   columns for the state variable, observed action, and (if available) a
#'   time variable and unit identifier.
#' @param formula  A formula of the form `choice ~ state_var | time_var`.
#'   Parsed with the same convention as [ddcm()].
#' @param util_fn  Utility function closure `function(theta, S, K) -> matrix(S, K)`.
#' @param theta_init  List of K numeric vectors of starting utility parameter
#'   values.  All vectors must have the same length and (if named) the same
#'   names.
#' @param beta     Discount factor in [0, 1).
#' @param n_types  Positive integer. Number of latent types K.
#' @param id_var   Character. Name of the panel unit identifier column.
#'   Required when `data` contains multiple agents.
#' @param P        Optional `ddcm_transitions` object.  When `NULL` (default),
#'   non-parametric transitions are estimated from `data` using
#'   [estimate_transitions()].
#' @param gamma_init  Optional list of K numeric vectors of starting transition
#'   parameter values.  Required when `transition_model` is non-`NULL`.
#' @param transition_model  Optional `"ddcm_transition_model"` from
#'   [new_transition_model()].  When supplied, type-specific transition
#'   parameters are jointly estimated.
#' @param shared   Named list with optional elements `"theta"` (character
#'   vector of utility parameter names that are shared across all types) and
#'   `"gamma"` (analogous for transition parameters).  Parameters not listed
#'   here are estimated separately per type.
#' @param method   Character.  `"mle"` (default) or `"em"`.
#' @param lower    Numeric vector (or `-Inf`).  Lower bounds on each type's
#'   theta parameters (applied identically to all types).
#' @param upper    Numeric vector (or `Inf`).  Upper bounds on theta.
#' @param lower_gamma,upper_gamma  Bounds on gamma parameters.
#' @param control  Named list of control parameters passed to `nlminb` (MLE)
#'   or used as `mstep_control` in the M-step (EM).
#' @param em_control  Named list with EM-specific settings:
#'   \describe{
#'     \item{`max_iter`}{Maximum EM iterations.  Default `40L`.}
#'     \item{`tol`}{Log-likelihood change tolerance.  Default `1e-5`.}
#'     \item{`mstep_control`}{`nlminb` control for M-step.}
#'   }
#' @param bellman_tol   Bellman convergence tolerance.  Default `1e-10`.
#' @param bellman_iter  Maximum Bellman iterations.  Default `10000L`.
#' @param inner_algo    Inner-loop algorithm for [bellman_operator()].
#' @param engine        Compute engine (`"auto"`, `"cpp"`, or `"r"`).
#' @param m,k_eval,omega,frac,seed,n_coarse,coarse_tol
#'   Tuning arguments for [bellman_operator()].
#' @param error_dist    Error distribution.  Default `"ev1"`.
#' @param ccp_threshold Integer.  Passed to [estimate_transitions()] when `P`
#'   is `NULL`.
#'
#' @return An S3 object of class `"ddcm_mixture"` with elements:
#'   \describe{
#'     \item{`n_types`}{Number of types K.}
#'     \item{`weights`}{K mixing probabilities \eqn{\hat\pi}.}
#'     \item{`theta_list`}{List of K estimated utility parameter vectors.}
#'     \item{`gamma_list`}{List of K estimated transition parameter vectors,
#'       or `NULL`.}
#'     \item{`loglik`}{Scalar observed-data log-likelihood.}
#'     \item{`loglik_mat`}{n_indiv - K matrix of per-individual type LLs.}
#'     \item{`posterior`}{n_indiv - K matrix of posterior type probabilities.}
#'     \item{`indiv_ids`}{The unique agent identifiers.}
#'     \item{`bic`}{Bayesian Information Criterion.}
#'     \item{`aic`}{Akaike Information Criterion.}
#'     \item{`n_par`}{Total number of free parameters.}
#'     \item{`n_obs`}{Number of observations.}
#'     \item{`n_indiv`}{Number of individuals.}
#'     \item{`converged`}{Logical.}
#'     \item{`method`}{`"mle"` or `"em"`.}
#'     \item{`ll_path`}{Log-likelihood path (EM only; NULL for MLE).}
#'     \item{`spec`}{Parameter-index specification (internal).}
#'     \item{`call`}{The matched call.}
#'   }
#'
#' @seealso [em_iterate()], [indiv_loglik()], [new_mixture_dgp()],
#'   [select_n_types()]
#'
#' @examples
#' \dontrun{
#' # Two-type bus-replacement model
#' fit <- ddcm_mixture(
#'   data       = dt,
#'   formula    = choice ~ state_id | t,
#'   util_fn    = util_fn,
#'   theta_init = list(
#'     type1 = c(cost = -0.05, RC = -7.0),
#'     type2 = c(cost = -0.15, RC = -11.0)
#'   ),
#'   beta    = 0.9,
#'   n_types = 2L,
#'   id_var  = "id"
#' )
#' summary(fit)
#' predict(fit)   # posterior type probabilities
#' }
#'
#' @export
ddcm_mixture <- function(data,
                         formula,
                         util_fn,
                         theta_init,
                         beta,
                         n_types          = 2L,
                         id_var           = NULL,
                         P                = NULL,
                         gamma_init       = NULL,
                         transition_model = NULL,
                         shared           = list(),
                         method           = c("mle", "em"),
                         lower            = -Inf,
                         upper            =  Inf,
                         lower_gamma      = -Inf,
                         upper_gamma      =  Inf,
                         control          = list(),
                         em_control       = list(),
                         bellman_tol      = 1e-10,
                         bellman_iter     = 10000L,
                         inner_algo       = c("auto", "vfi", "howard",
                                              "aitken", "steffensen",
                                              "squarem", "anderson",
                                              "epsilon", "newton_mpi",
                                              "sor", "randomized",
                                              "multigrid",
                                              "concave_monotone"),
                         engine           = c("auto", "cpp", "r"),
                         m                = 5L,
                         k_eval           = 20L,
                         omega            = 1.5,
                         frac             = 0.3,
                         seed             = 42L,
                         n_coarse         = NULL,
                         coarse_tol       = NULL,
                         error_dist       = "ev1",
                         ccp_threshold    = 500L) {
  cl     <- match.call()
  method <- match.arg(method)
  inner_algo <- match.arg(inner_algo)
  engine     <- match.arg(engine)

  n_types <- check_positive_integer(n_types, "n_types")
  beta    <- check_discount(beta)
  dt      <- check_data(data, required = character(0L))

  if (!is.function(util_fn)) {
    stop_ddcm("`util_fn` must be a function(theta, S, K) -> matrix(S, K).")
  }

  # Validate theta_init: must be a named list of K equal-length vectors
  if (!is.list(theta_init) || length(theta_init) != n_types) {
    stop_ddcm(
      "`theta_init` must be a list of length n_types = ", n_types,
      ". Each element is a numeric vector of starting utility values."
    )
  }
  p_theta <- unique(vapply(theta_init, length, integer(1L)))
  if (length(p_theta) != 1L) {
    stop_ddcm("All elements of `theta_init` must have the same length.")
  }
  p_theta <- p_theta[[1L]]
  for (k in seq_len(n_types)) {
    if (!is.numeric(theta_init[[k]])) {
      stop_ddcm("Each element of `theta_init` must be a numeric vector.")
    }
  }
  if (is.null(names(theta_init))) names(theta_init) <- paste0("type", seq_len(n_types))

  # Validate gamma
  has_gamma <- !is.null(transition_model)
  if (has_gamma) {
    check_transition_model(transition_model)
    if (is.null(gamma_init)) {
      stop_ddcm(
        "`gamma_init` is required when `transition_model` is specified. ",
        "Pass a list of K numeric vectors (one per type) or a single numeric ",
        "vector (shared starting values)."
      )
    }
    if (is.numeric(gamma_init) && !is.list(gamma_init)) {
      # Single vector: replicate for all types
      gamma_init <- rep(list(gamma_init), n_types)
    }
    if (!is.list(gamma_init) || length(gamma_init) != n_types) {
      stop_ddcm(
        "`gamma_init` must be a list of length n_types = ", n_types, " or a ",
        "single numeric vector."
      )
    }
    p_gamma <- unique(vapply(gamma_init, length, integer(1L)))
    if (length(p_gamma) != 1L) {
      stop_ddcm("All elements of `gamma_init` must have the same length.")
    }
  } else {
    gamma_init <- vector("list", n_types)
  }

  # Parse formula
  parsed   <- parse_ddcm_formula(formula, dt)
  choice_var <- parsed$choice
  state_vars <- parsed$state_vars
  time_var   <- parsed$time_var

  # Build state space
  # When P is pre-supplied, the state_id column must already match P's row

  # indexing (1-based, up to attr(P, "n_states")).  Remapping through
  # build_state_space() would renumber the observed states to 1:n_observed,
  # which silently breaks the correspondence with util_fn and the
  # transition matrices.
  if (is.null(P)) {
    ss   <- build_state_space(dt, state_vars)
    dt   <- ss$data
    S    <- ss$n_states
  } else {
    # P supplied: trust the data's state_id and derive S from P
    if (!inherits(P, "ddcm_transitions")) {
      stop_ddcm("`P` must be a `ddcm_transitions` object.")
    }
    S             <- attr(P, "n_states")
    K             <- attr(P, "n_actions")
    action_levels <- attr(P, "action_levels")
  }

  # Action levels (may already be set from P branch)
  if (is.null(P)) {
    action_levels <- sort(unique(as.character(dt[[choice_var]])))
    K <- length(action_levels)
  }

  # Build transitions if not supplied
  if (is.null(P)) {
    P <- estimate_transitions(dt,
                              state_var  = "state_id",
                              action_var = choice_var,
                              time_var   = time_var,
                              id_var     = id_var)
  }

  # Validate gamma dimension
  if (has_gamma) {
    exp_gamma <- gamma_dim(transition_model, S, K)
    p_g_act   <- length(gamma_init[[1L]])
    if (!is.na(exp_gamma) && p_g_act != exp_gamma) {
      stop_ddcm(
        "`gamma_init` vectors have length ", p_g_act, " but the transition ",
        "model requires ", exp_gamma, " parameters for S = ", S, ", K = ", K, "."
      )
    }
    # Precompute MNL feature tensor once
    transition_model <- precompute_mnl_features(transition_model, S, K)
    # Assign default gamma names
    g_nms <- gamma_names_default(transition_model, S, K, action_levels)
    for (k in seq_len(n_types)) {
      if (is.null(names(gamma_init[[k]])) && !is.null(g_nms)) {
        names(gamma_init[[k]]) <- g_nms
      }
    }
  }

  # Validate shared
  if (!is.list(shared)) stop_ddcm("`shared` must be a named list.")

  # Extract observation indices once
  obs_info <- .extract_obs_indices(
    dt            = dt,
    state_var     = "state_id",
    action_var    = choice_var,
    action_levels = action_levels,
    id_var        = id_var,
    time_var      = time_var
  )
  n_indiv <- obs_info$n_indiv

  # Build per-type bound lists
  lower_list       <- lapply(seq_len(n_types), function(k) {
    if (length(lower) == 1L) rep(lower, p_theta) else lower
  })
  upper_list       <- lapply(seq_len(n_types), function(k) {
    if (length(upper) == 1L) rep(upper, p_theta) else upper
  })
  p_gamma_actual   <- if (has_gamma) length(gamma_init[[1L]]) else 0L
  lower_gamma_list <- lapply(seq_len(n_types), function(k) {
    if (length(lower_gamma) == 1L) rep(lower_gamma, p_gamma_actual) else lower_gamma
  })
  upper_gamma_list <- lapply(seq_len(n_types), function(k) {
    if (length(upper_gamma) == 1L) rep(upper_gamma, p_gamma_actual) else upper_gamma
  })

  # Initial mixing weights: uniform
  weights_init <- rep(1.0 / n_types, n_types)

  # Build spec for both MLE and EM (needed for pack/unpack + shared params)
  spec <- .mixture_spec_dims(theta_init, gamma_init, shared, n_types)

  # -- Dispatch to MLE or EM -------------------------------------------------

  if (method == "em") {
    em_res <- em_mixture_loop(
      theta_init_list  = theta_init,
      gamma_init_list  = if (has_gamma) gamma_init else NULL,
      weights_init     = weights_init,
      util_fn          = util_fn,
      P                = P,
      S                = S,
      K                = K,
      beta             = beta,
      action_levels    = action_levels,
      transition_model = if (has_gamma) transition_model else NULL,
      obs_info         = obs_info,
      spec             = spec,
      shared           = shared,
      lower_list       = lower_list,
      upper_list       = upper_list,
      lower_gamma_list = lower_gamma_list,
      upper_gamma_list = upper_gamma_list,
      em_control       = em_control,
      bellman_tol      = bellman_tol,
      bellman_iter     = bellman_iter,
      inner_algo       = inner_algo,
      engine           = engine,
      error_dist       = error_dist,
      m = m, k_eval = k_eval, omega = omega,
      frac = frac, seed = seed,
      n_coarse = n_coarse, coarse_tol = coarse_tol
    )

    theta_hat   <- em_res$theta_list
    gamma_hat   <- em_res$gamma_list
    weights_hat <- em_res$weights
    loglik_mat  <- em_res$loglik_mat
    posterior   <- em_res$posterior
    loglik_hat  <- em_res$loglik
    converged   <- em_res$converged
    ll_path     <- em_res$ll_path

  } else {
    # MLE: flat parameter vector over all types
    # Build flat starting vector
    pi_logit_init <- log(weights_init[-n_types]) - log(weights_init[n_types])
    par_init <- .pack_mixture_par(theta_init, gamma_init, pi_logit_init, spec)

    # Resolve bounds on flat par
    lower_flat <- numeric(spec$n_par)
    upper_flat <- numeric(spec$n_par)
    lower_flat[] <- -Inf
    upper_flat[] <-  Inf

    for (k in seq_len(n_types)) {
      lower_flat[spec$theta_idx[[k]]] <- pmax(
        lower_flat[spec$theta_idx[[k]]],
        lower_list[[k]]
      )
      upper_flat[spec$theta_idx[[k]]] <- pmin(
        upper_flat[spec$theta_idx[[k]]],
        upper_list[[k]]
      )
      if (!is.null(spec$gamma_idx[[k]])) {
        lower_flat[spec$gamma_idx[[k]]] <- pmax(
          lower_flat[spec$gamma_idx[[k]]],
          lower_gamma_list[[k]]
        )
        upper_flat[spec$gamma_idx[[k]]] <- pmin(
          upper_flat[spec$gamma_idx[[k]]],
          upper_gamma_list[[k]]
        )
      }
    }

    nll_fn <- .make_mle_nll(
      spec             = spec,
      util_fn          = util_fn,
      P                = P,
      S                = S,
      K                = K,
      beta             = beta,
      action_levels    = action_levels,
      transition_model = if (has_gamma) transition_model else NULL,
      obs_info         = obs_info,
      bellman_tol      = bellman_tol,
      bellman_iter     = bellman_iter,
      inner_algo       = inner_algo,
      engine           = engine,
      error_dist       = error_dist,
      m = m, k_eval = k_eval, omega = omega,
      frac = frac, seed = seed,
      n_coarse = n_coarse, coarse_tol = coarse_tol
    )

    sc       <- pmax(abs(par_init), 1e-4)
    ctrl     <- control
    ctrl$scale <- NULL

    opt <- stats::nlminb(
      start     = par_init,
      objective = nll_fn,
      scale     = sc,
      lower     = lower_flat,
      upper     = upper_flat,
      control   = ctrl
    )

    par_hat      <- opt$par
    unpacked     <- .unpack_mixture_par(par_hat, spec)
    theta_hat    <- unpacked$theta_list
    gamma_hat_raw <- unpacked$gamma_list
    weights_hat  <- .pi_from_logit(unpacked$pi_logit)
    # Secondary guard: ensure stored weights are always strictly positive
    # (catches NAs from failed evaluations at extreme pi_logit values).
    if (anyNA(weights_hat) || any(weights_hat <= 0)) {
      weights_hat <- pmax(weights_hat, .Machine$double.xmin)
      weights_hat <- weights_hat / sum(weights_hat)
    }
    converged    <- (opt$convergence == 0L)
    ll_path      <- NULL

    # Final E-step to get loglik_mat and posterior
    gamma_hat <- if (has_gamma) gamma_hat_raw else vector("list", n_types)
    final_res <- .compute_loglik_mat(
      theta_list       = theta_hat,
      gamma_list       = gamma_hat,
      weights          = weights_hat,
      util_fn          = util_fn,
      P                = P,
      S                = S,
      K                = K,
      beta             = beta,
      action_levels    = action_levels,
      transition_model = if (has_gamma) transition_model else NULL,
      obs_info         = obs_info,
      bellman_tol      = bellman_tol,
      bellman_iter     = bellman_iter,
      inner_algo       = inner_algo,
      engine           = engine,
      error_dist       = error_dist,
      m = m, k_eval = k_eval, omega = omega,
      frac = frac, seed = seed,
      n_coarse = n_coarse, coarse_tol = coarse_tol
    )
    loglik_mat <- final_res$loglik_mat
    loglik_hat <- final_res$total_ll

    em_final   <- if (n_types == 1L) {
      list(posterior = matrix(1.0, nrow = n_indiv, ncol = 1L))
    } else {
      em_iterate(loglik_mat, weights_init = weights_hat,
                 max_iter = 1L, tol = 1e-12)
    }
    posterior  <- em_final$posterior
  }

  # Apply theta / gamma names
  for (k in seq_len(n_types)) {
    if (!is.null(names(theta_init[[k]]))) names(theta_hat[[k]]) <- names(theta_init[[k]])
    if (has_gamma && !is.null(names(gamma_init[[k]]))) {
      names(gamma_hat[[k]]) <- names(gamma_init[[k]])
    }
  }

  # Type names
  type_nms <- names(theta_init)
  names(theta_hat)   <- type_nms
  if (has_gamma) names(gamma_hat) <- type_nms
  names(weights_hat) <- type_nms
  rownames(posterior) <- as.character(obs_info$indiv_ids)
  colnames(posterior) <- type_nms

  # Compute n_par for information criteria
  n_par_free <- if (!is.null(spec)) spec$n_par else {
    # EM: count free params manually
    p_th_free  <- p_theta * n_types
    p_gm_free  <- if (has_gamma) p_gamma_actual * n_types else 0L
    p_th_free + p_gm_free + (n_types - 1L)
  }

  n_obs_val <- nrow(dt)
  aic <- -2 * loglik_hat + 2 * n_par_free
  bic <- -2 * loglik_hat + n_par_free * log(max(n_indiv, 1L))

  structure(
    list(
      call             = cl,
      formula          = formula,
      n_types          = n_types,
      type_labels      = type_nms,
      weights          = weights_hat,
      theta_list       = theta_hat,
      gamma_list       = if (has_gamma) gamma_hat else NULL,
      transition_model = if (has_gamma) transition_model else NULL,
      loglik           = loglik_hat,
      loglik_mat       = loglik_mat,
      posterior        = posterior,
      indiv_ids        = obs_info$indiv_ids,
      bic              = bic,
      aic              = aic,
      n_par            = n_par_free,
      n_obs            = n_obs_val,
      n_indiv          = n_indiv,
      converged        = converged,
      method           = method,
      ll_path          = ll_path,
      spec             = spec,
      P                = P,
      beta             = beta,
      util_fn          = util_fn,
      shared           = shared,
      action_levels    = action_levels,
      S                = S,
      K                = K,
      obs_info_cache   = obs_info
    ),
    class = "ddcm_mixture"
  )
}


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


# -- Type-count selection ------------------------------------------------------

#' Select the number of types in a finite-mixture model via BIC
#'
#' Fits [ddcm_mixture()] for \eqn{K = 1, 2, \ldots,} `max_types` types and
#' selects the number with the lowest BIC.  The fitted models for all K are
#' returned for inspection.
#'
#' @param data            Panel data.  Passed to [ddcm_mixture()].
#' @param formula         Model formula.  Passed to [ddcm_mixture()].
#' @param util_fn         Utility function.  Passed to [ddcm_mixture()].
#' @param theta_init_1type Numeric vector of starting utility values for a
#'   **single type**.  Replicated (with small Gaussian noise) for each
#'   additional type.
#' @param beta            Discount factor.  Passed to [ddcm_mixture()].
#' @param id_var          Panel unit identifier column.  Default `NULL`.
#' @param P               Optional `ddcm_transitions` object.  Default `NULL`.
#' @param gamma_init_1type Optional numeric vector of starting transition
#'   values for a single type, or `NULL`.
#' @param transition_model Optional `"ddcm_transition_model"`.  Default `NULL`.
#' @param shared          Named list of shared parameter names.  Default
#'   `list()`.
#' @param lower           Lower bounds on theta.  Default `-Inf`.
#' @param upper           Upper bounds on theta.  Default `Inf`.
#' @param lower_gamma     Lower bounds on gamma.  Default `-Inf`.
#' @param upper_gamma     Upper bounds on gamma.  Default `Inf`.
#' @param control         `nlminb` control list.  Default `list()`.
#' @param em_control      EM control list.  Default `list()`.
#' @param bellman_tol     Bellman convergence tolerance.  Default `1e-10`.
#' @param bellman_iter    Maximum Bellman iterations.  Default `10000L`.
#' @param inner_algo      Inner-loop algorithm.  Default `"auto"`.
#' @param engine          Compute engine.  Default `"auto"`.
#' @param error_dist      Error distribution.  Default `"ev1"`.
#' @param max_types  Maximum number of types to consider.  Default `4L`.
#' @param method     `"mle"` or `"em"`.  Passed to [ddcm_mixture()].
#' @param perturb_sd Standard deviation of Gaussian noise added to
#'   `theta_init_1type` when replicating starting values across types.
#'   Default `0.1`.
#' @param seed       Random seed for the perturbation.  Default `42L`.
#' @param verbose    Logical.  Print progress.  Default `TRUE`.
#' @param ...        Additional arguments passed to [ddcm_mixture()].
#'
#' @return An object of class `"ddcm_type_selection"` with elements:
#'   \describe{
#'     \item{`fits`}{Named list of `"ddcm_mixture"` objects for K = 1 to
#'       `max_types`.}
#'     \item{`bic_table`}{`data.frame` with columns `n_types`, `loglik`,
#'       `n_par`, `bic`, `aic`.}
#'     \item{`best_n_types`}{The K minimising BIC.}
#'     \item{`best_fit`}{The best-BIC `"ddcm_mixture"` object.}
#'   }
#'
#' @seealso [ddcm_mixture()]
#' @export
select_n_types <- function(data,
                           formula,
                           util_fn,
                           theta_init_1type,
                           beta,
                           id_var           = NULL,
                           P                = NULL,
                           gamma_init_1type = NULL,
                           transition_model = NULL,
                           shared           = list(),
                           lower            = -Inf,
                           upper            =  Inf,
                           lower_gamma      = -Inf,
                           upper_gamma      =  Inf,
                           control          = list(),
                           em_control       = list(),
                           bellman_tol      = 1e-10,
                           bellman_iter     = 10000L,
                           inner_algo       = "auto",
                           engine           = "auto",
                           error_dist       = "ev1",
                           max_types        = 4L,
                           method           = c("mle", "em"),
                           perturb_sd       = 0.1,
                           seed             = 42L,
                           verbose          = TRUE,
                           ...) {
  method    <- match.arg(method)
  max_types <- check_positive_integer(max_types, "max_types")

  if (!is.numeric(theta_init_1type)) {
    stop_ddcm("`theta_init_1type` must be a numeric vector (one type).")
  }

  set.seed(seed)
  fits      <- vector("list", max_types)
  names(fits) <- paste0("K", seq_len(max_types))

  for (k in seq_len(max_types)) {
    if (verbose) message(sprintf("[ddcm] select_n_types: fitting K = %d", k))

    theta_init_k <- lapply(seq_len(k), function(kk) {
      noise <- if (kk == 1L) rep(0.0, length(theta_init_1type)) else
        stats::rnorm(length(theta_init_1type), sd = perturb_sd)
      th <- theta_init_1type + noise
      names(th) <- names(theta_init_1type)
      th
    })
    gamma_init_k <- if (!is.null(gamma_init_1type)) {
      lapply(seq_len(k), function(kk) {
        noise <- if (kk == 1L) rep(0.0, length(gamma_init_1type)) else
          stats::rnorm(length(gamma_init_1type), sd = perturb_sd)
        g <- gamma_init_1type + noise
        names(g) <- names(gamma_init_1type)
        g
      })
    } else {
      NULL
    }
    names(theta_init_k) <- paste0("type", seq_len(k))
    if (!is.null(gamma_init_k)) names(gamma_init_k) <- paste0("type", seq_len(k))

    fits[[k]] <- tryCatch(
      ddcm_mixture(
        data             = data,
        formula          = formula,
        util_fn          = util_fn,
        theta_init       = theta_init_k,
        beta             = beta,
        n_types          = k,
        id_var           = id_var,
        P                = P,
        gamma_init       = gamma_init_k,
        transition_model = transition_model,
        shared           = shared,
        method           = method,
        lower            = lower,
        upper            = upper,
        lower_gamma      = lower_gamma,
        upper_gamma      = upper_gamma,
        control          = control,
        em_control       = em_control,
        bellman_tol      = bellman_tol,
        bellman_iter     = bellman_iter,
        inner_algo       = inner_algo,
        engine           = engine,
        error_dist       = error_dist,
        ...
      ),
      error = function(e) {
        if (verbose) message(sprintf("[ddcm] select_n_types: K=%d failed: %s",
                                     k, conditionMessage(e)))
        NULL
      }
    )
  }

  bic_vals <- vapply(fits, function(f) if (is.null(f)) NA_real_ else f$bic, numeric(1L))
  aic_vals <- vapply(fits, function(f) if (is.null(f)) NA_real_ else f$aic, numeric(1L))
  ll_vals  <- vapply(fits, function(f) if (is.null(f)) NA_real_ else f$loglik, numeric(1L))
  np_vals  <- vapply(fits, function(f) if (is.null(f)) NA_integer_ else f$n_par, integer(1L))

  bic_tbl <- data.frame(
    n_types = seq_len(max_types),
    loglik  = ll_vals,
    n_par   = np_vals,
    bic     = bic_vals,
    aic     = aic_vals,
    row.names = NULL,
    stringsAsFactors = FALSE
  )

  finite_bic <- bic_vals[is.finite(bic_vals)]
  best_k <- if (length(finite_bic) == 0L) {
    NA_integer_
  } else {
    unname(which.min(bic_vals))
  }
  best_fit <- if (is.na(best_k)) NULL else fits[[best_k]]

  structure(
    list(
      fits         = fits,
      bic_table    = bic_tbl,
      best_n_types = best_k,
      best_fit     = best_fit
    ),
    class = "ddcm_type_selection"
  )
}

#' @export
print.ddcm_type_selection <- function(x, ...) {
  cat("<ddcm_type_selection>\n")
  if (!is.na(x$best_n_types)) {
    cat(sprintf("  Best K : %d types (lowest BIC)\n", x$best_n_types))
  } else {
    cat("  Best K : NA (all fits failed)\n")
  }
  cat("\nBIC table:\n")
  print(x$bic_table, row.names = FALSE)
  invisible(x)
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

  if (!is.null(seed)) set.seed(seed)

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
