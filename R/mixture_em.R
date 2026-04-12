# Finite-Mixture EM: .compute_loglik_mat(), .make_mle_nll(), em_mixture_loop()

# -- Mixture observed-data log-likelihood -------------------------------------

# Internal: Compute the observed-data log-likelihood matrix (n_indiv x K)
# and the scalar total log-likelihood.
#
# Returns list(loglik_mat, total_ll) where loglik_mat[i, k] = ell_{ik}.
.compute_loglik_mat <- function(theta_list, gamma_list, weights, util_fn, P,
                                S, K, beta, action_levels, transition_model,
                                obs_info, opts) {
  n_types    <- length(theta_list)
  n_indiv    <- obs_info$n_indiv
  loglik_mat <- matrix(NA_real_, n_indiv, n_types)
  has_trans  <- length(obs_info$trans_from) > 0L

  for (k in seq_len(n_types)) {
    sol_k <- .solve_model(
      theta          = theta_list[[k]],
      util_fn        = util_fn,
      P              = P,
      beta           = beta,
      S              = S,
      K              = K,
      opts           = opts,
      gamma          = gamma_list[[k]],
      transition_model = transition_model,
      action_levels  = action_levels
    )
    if (is.null(sol_k)) {
      loglik_mat[, k] <- -1e15
      next
    }

    # P_dense for transition component (only when gamma_k was used)
    P_k_dense <- if (!is.null(transition_model) && !is.null(gamma_list[[k]])) {
      .as_dense_P(sol_k$P_used)
    } else if (has_trans) {
      .as_dense_P(P)
    } else {
      NULL
    }

    loglik_mat[, k] <- indiv_loglik(
      ccp         = sol_k$ccp,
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
                          transition_model, obs_info, opts) {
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
        opts             = opts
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
#' @param opts A [bellman_opts()] object bundling all Bellman tuning parameters.
#'   See [bellman_opts()] for full documentation and defaults.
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
                            opts          = bellman_opts()) {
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
      opts             = opts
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
            opts = opts),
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

        sol_k <- .solve_model(theta_k, util_fn, P, beta, S, K, opts,
                              gamma = gamma_k,
                              transition_model = transition_model,
                              action_levels = action_levels)
        if (is.null(sol_k)) return(1e15)

        log_choice <- .obs_loglik(sol_k$ccp, obs_info$obs_s, obs_info$obs_a)
        q_choice   <- -sum(tau_obs * log_choice)

        q_trans <- 0.0
        if (has_tr) {
          P_k_d <- .as_dense_P(sol_k$P_used)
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
    opts             = opts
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


