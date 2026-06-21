# Finite-Mixture Estimation.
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
#   .extract_obs_indices() -- pre-extract obs_s / obs_a / trans triples
#   .build_type_bellman()  -- Bellman solve for a single type
#   .mixture_free_params() -- count of free parameters


# -- Individual log-likelihood -------------------------------------------------

# rowsum() compresses when group IDs have gaps; pad to length n_indiv so
# choice and transition components align by individual index.
.rowsum_by_indiv <- function(x, group, n_indiv) {
  present <- sort(unique(group))
  out     <- rep(0, n_indiv)
  out[present] <- as.numeric(rowsum(x, group, reorder = FALSE))
  out
}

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
  log_choice      <- .safe_log(ccp[cbind(obs_s, obs_a)])
  choice_ll_indiv <- .rowsum_by_indiv(log_choice, group, n_indiv)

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
    trans_ll_indiv <- .rowsum_by_indiv(log_tr, trans_group, n_indiv)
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
    par_names <- c(par_names, paste0(free_theta, "_t", k))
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
  } else {
    dt <- data.table::copy(dt)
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
                                action_levels, beta, opts,
                                transition_model) {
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
    bellman_operator(util, P_k, beta, opts = opts),
    error = function(e) NULL
  )
}

# -- Count free parameters -----------------------------------------------------

.mixture_free_params <- function(spec) {
  # Shared theta + free theta per type + shared gamma + free gamma per type
  # + (K-1) pi_logit
  spec$n_par
}

