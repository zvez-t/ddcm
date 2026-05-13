# Finite-Mixture top-level estimator: ddcm_mixture()
# See also: mixture_helpers.R, mixture_em.R, mixture_dgp.R, mixture_select.R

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
#'     \item{`tol_ll`}{Log-likelihood change tolerance.  Default `1e-5`.
#'       Backward-compatible alias: `tol`.}
#'     \item{`tol_param`}{Maximum absolute theta change tolerance (M-step).
#'       Default `1e-4`.}
#'     \item{`tol_weight`}{Maximum absolute weight change tolerance (E-step).
#'       Default `1e-4`.}
#'     \item{`tol_aitken`}{Aitken \eqn{\ell_\infty} stopping threshold.
#'       `NULL` disables (default).}
#'     \item{`verbose`}{Logical; print per-iteration diagnostics via
#'       [message()].  Default `FALSE`.}
#'     \item{`min_weight_warn`}{Warn threshold for near-zero type weights.
#'       Default `0.01`.}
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
#'     \item{`em_diagnostics`}{Named list of EM diagnostic paths
#'       (`theta_path`, `weight_path`, `aitken_path`,
#'       `convergence_criteria`).  `NULL` for MLE fits.}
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
      opts             = opts
    )

    theta_hat      <- em_res$theta_list
    gamma_hat      <- em_res$gamma_list
    weights_hat    <- em_res$weights
    loglik_mat     <- em_res$loglik_mat
    posterior      <- em_res$posterior
    loglik_hat     <- em_res$loglik
    converged      <- em_res$converged
    ll_path        <- em_res$ll_path
    em_diagnostics <- list(
      ll_path              = em_res$ll_path,
      theta_path           = em_res$theta_path,
      weight_path          = em_res$weight_path,
      aitken_path          = em_res$aitken_path,
      convergence_criteria = em_res$convergence_criteria
    )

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
      opts             = opts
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
    converged      <- (opt$convergence == 0L)
    ll_path        <- NULL
    em_diagnostics <- NULL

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
      opts             = opts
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
      em_diagnostics   = em_diagnostics,
      spec             = spec,
      P                = P,
      beta             = beta,
      util_fn          = util_fn,
      shared           = shared,
      action_levels    = action_levels,
      S                = S,
      K                = K,
      obs_info_cache   = obs_info,
      opts             = opts
    ),
    class = "ddcm_mixture"
  )
}


