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
  has_trans  <- length(obs_info$trans_from) > 0L

  n_workers <- getOption("ddcm.workers", 1L)
  use_par   <- n_workers > 1L && n_types > 1L && S >= 50L &&
               requireNamespace("future.apply", quietly = TRUE)

  .solve_one_type <- function(k) {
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
    if (is.null(sol_k)) return(rep(-1e15, n_indiv))

    P_k_dense <- if (!is.null(transition_model) && !is.null(gamma_list[[k]])) {
      .as_dense_P(sol_k$P_used)
    } else if (has_trans) {
      .as_dense_P(P)
    } else {
      NULL
    }

    col_k <- indiv_loglik(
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
    bad <- !is.finite(col_k)
    if (any(bad)) col_k[bad] <- -1e15
    col_k
  }

  if (use_par) {
    cols <- future.apply::future_lapply(
      seq_len(n_types), .solve_one_type,
      future.seed = TRUE
    )
  } else {
    cols <- lapply(seq_len(n_types), .solve_one_type)
  }
  loglik_mat <- do.call(cbind, cols)

  # Observed-data LL: sum_i log(sum_k pi_k * exp(ell_ik))
  log_pi     <- .safe_log(weights)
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

# Internal: format and emit one verbose EM iteration log line via message().
.em_log_line <- function(iter, ll, delta_ll, delta_theta, delta_weight,
                         weights, converged = FALSE) {
  fmt_d <- function(x) {
    if (is.na(x) || !is.finite(x)) formatC("NA", width = 10L, flag = "-")
    else                            formatC(sprintf("%.5f", x), width = 10L, flag = "-")
  }
  w_str <- paste0("(", paste(sprintf("%.2f", weights), collapse = ", "), ")")
  mark  <- if (converged) "  \u2713 converged" else ""
  message(sprintf(
    "[EM iter %2d] LL = %12.4f  \u0394LL = %s  \u0394\u03b8 = %s  \u0394\u03c0 = %s  weights = %s%s",
    iter, ll, fmt_d(delta_ll), fmt_d(delta_theta), fmt_d(delta_weight),
    w_str, mark
  ))
}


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
#' @param em_control    Named list with EM-specific settings:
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
#'     \item{`min_weight_warn`}{Warn when any type weight drops below this
#'       threshold.  Default `0.01`.}
#'     \item{`drop_empty_types`}{Not yet implemented; reserved for future
#'       use.  Default `FALSE`.}
#'     \item{`mstep_control`}{`nlminb` control list for the M-step.}
#'   }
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
#'     \item{`theta_path`}{List of K matrices (n_iter \eqn{\times} p_theta)
#'       tracking per-type parameter evolution across EM iterations.}
#'     \item{`weight_path`}{n_iter \eqn{\times} K matrix of mixing weights.}
#'     \item{`aitken_path`}{Numeric vector of Aitken \eqn{\ell_\infty}
#'       estimates; `NA` for iterations with insufficient history or
#'       numerically degenerate denominators.}
#'     \item{`convergence_criteria`}{Named list recording which criteria
#'       triggered convergence: `ll_converged`, `param_converged`,
#'       `weight_converged`, `aitken_converged`, `iter`.}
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
  max_iter         <- em_control$max_iter         %||% 40L
  tol_ll           <- em_control$tol_ll           %||% em_control$tol %||% 1e-5
  tol_param        <- em_control$tol_param        %||% 1e-4
  tol_weight       <- em_control$tol_weight       %||% 1e-4
  tol_aitken       <- em_control$tol_aitken        # NULL disables Aitken stopping
  em_verbose       <- isTRUE(em_control$verbose)
  min_weight_warn  <- em_control$min_weight_warn  %||% 0.01
  drop_empty_types <- isTRUE(em_control$drop_empty_types)
  ms_ctrl          <- em_control$mstep_control    %||% list()

  n_types  <- length(theta_init_list)
  n_indiv  <- obs_info$n_indiv
  has_gamma <- !is.null(gamma_init_list) &&
    !all(vapply(gamma_init_list, is.null, logical(1L)))

  theta_list  <- theta_init_list
  gamma_list  <- if (has_gamma) gamma_init_list else vector("list", n_types)
  weights     <- weights_init / sum(weights_init)
  ll_path     <- numeric(max_iter)
  converged   <- FALSE

  # Diagnostic path storage
  theta_path  <- lapply(seq_len(n_types), function(k) {
    matrix(NA_real_, max_iter, length(theta_init_list[[k]]))
  })
  weight_path          <- matrix(NA_real_, max_iter, n_types)
  aitken_path          <- rep(NA_real_, max_iter)
  convergence_criteria <- NULL

  for (iter in seq_len(max_iter)) {
    # Save state at start of this iteration for convergence comparison
    theta_at_iter_start   <- theta_list
    weights_at_iter_start <- weights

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

    # -- Weight-collapse detection (after E-step) ----------------------------
    collapsed <- which(weights < min_weight_warn)
    if (length(collapsed) > 0L) {
      for (k in collapsed) {
        warning(sprintf(
          "[EM iter %d] Type %d has near-zero weight (pi_%d = %.4f). Consider reducing n_types.",
          iter, k, k, weights[k]
        ), call. = FALSE)
      }
      if (drop_empty_types) {
        warning(
          "drop_empty_types = TRUE is not yet implemented; continuing with all types.",
          call. = FALSE
        )
      }
    }

    # Weight change (E-step effect on mixing weights)
    delta_weight <- if (iter > 1L) max(abs(weights - weights_at_iter_start)) else NA_real_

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
      n_workers_ms <- getOption("ddcm.workers", 1L)
      use_par_ms   <- n_workers_ms > 1L && n_types > 1L && S >= 50L &&
                      requireNamespace("future.apply", quietly = TRUE)

      .mstep_one_type <- function(k) {
        tau_k <- tau[, k]   # length n_indiv
        tau_obs  <- tau_k[obs_info$group]
        has_tr   <- length(obs_info$trans_from) > 0L
        tau_tr   <- if (has_tr) tau_k[obs_info$trans_group] else NULL

        nll_k <- function(par_k) {
          p_theta <- length(theta_init_list[[k]])
          theta_k <- par_k[seq_len(p_theta)]
          gamma_k <- if (has_gamma && length(par_k) > p_theta)
            par_k[p_theta + seq_along(gamma_init_list[[k]])] else NULL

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
                tau_tr[idx] * .safe_log(probs)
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
        list(opt = opt_k, k = k)
      }

      if (use_par_ms) {
        mstep_results <- future.apply::future_lapply(
          seq_len(n_types), .mstep_one_type,
          future.seed = TRUE
        )
      } else {
        mstep_results <- lapply(seq_len(n_types), .mstep_one_type)
      }

      for (res_k in mstep_results) {
        k     <- res_k$k
        opt_k <- res_k$opt
        if (!is.null(opt_k)) {
          p_th  <- length(theta_init_list[[k]])
          theta_list[[k]] <- opt_k$par[seq_len(p_th)]
          if (has_gamma && length(opt_k$par) > p_th) {
            gamma_list[[k]] <- opt_k$par[p_th + seq_along(gamma_init_list[[k]])]
          }
        }
      }

    }  # end has_shared_params else

    # Theta change (M-step: compare current theta to start of this iteration)
    delta_theta <- if (iter > 1L) {
      max(abs(unlist(theta_list) - unlist(theta_at_iter_start)))
    } else NA_real_

    # -- Track diagnostic paths ----------------------------------------------
    weight_path[iter, ] <- weights
    for (k in seq_len(n_types)) {
      theta_path[[k]][iter, ] <- theta_list[[k]]
    }

    # -- Aitken acceleration diagnostic (requires iter >= 3) ----------------
    if (iter >= 3L) {
      denom <- ll_path[iter - 1L] - ll_path[iter - 2L]
      if (is.finite(denom) && abs(denom) > .Machine$double.eps) {
        a_t <- (ll_path[iter] - ll_path[iter - 1L]) / denom
        if (is.finite(a_t) && a_t < 1.0) {
          aitken_path[iter] <- ll_path[iter - 1L] +
            (ll_path[iter] - ll_path[iter - 1L]) / (1.0 - a_t)
        }
      }
    }

    # -- Multi-criterion convergence check -----------------------------------
    if (iter > 1L) {
      ll_converged     <- abs(ll_path[iter] - ll_path[iter - 1L]) < tol_ll
      param_converged  <- max(abs(unlist(theta_list) -
                                  unlist(theta_at_iter_start))) < tol_param
      weight_converged <- max(abs(weights - weights_at_iter_start)) < tol_weight
      aitken_converged <- !is.null(tol_aitken) && iter >= 3L &&
        is.finite(aitken_path[iter]) &&
        abs(aitken_path[iter] - ll_path[iter]) < tol_aitken
      converged <- (ll_converged && (param_converged || weight_converged)) ||
                   aitken_converged
    } else {
      ll_converged <- param_converged <- weight_converged <-
        aitken_converged <- FALSE
    }

    # -- Verbose logging -----------------------------------------------------
    if (em_verbose) {
      .em_log_line(
        iter, ll_path[iter],
        if (iter > 1L) abs(ll_path[iter] - ll_path[iter - 1L]) else NA_real_,
        delta_theta, delta_weight, weights, converged
      )
    }

    if (converged) {
      convergence_criteria <- list(
        ll_converged     = ll_converged,
        param_converged  = param_converged,
        weight_converged = weight_converged,
        aitken_converged = aitken_converged,
        iter             = iter
      )
      break
    }
  }

  # Trim all diagnostic paths to the number of completed iterations
  n_iter_done <- iter
  ll_path     <- ll_path[seq_len(n_iter_done)]
  theta_path  <- lapply(theta_path,
                        function(m) m[seq_len(n_iter_done), , drop = FALSE])
  weight_path <- weight_path[seq_len(n_iter_done), , drop = FALSE]
  aitken_path <- aitken_path[seq_len(n_iter_done)]

  if (is.null(convergence_criteria)) {
    convergence_criteria <- list(
      ll_converged     = FALSE,
      param_converged  = FALSE,
      weight_converged = FALSE,
      aitken_converged = FALSE,
      iter             = n_iter_done
    )
  }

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
    theta_list           = theta_list,
    gamma_list           = if (has_gamma) gamma_list else NULL,
    weights              = weights,
    loglik_mat           = res_final$loglik_mat,
    posterior            = em_final$posterior,
    loglik               = res_final$total_ll,
    ll_path              = ll_path,
    iter                 = length(ll_path),
    converged            = converged,
    theta_path           = theta_path,
    weight_path          = weight_path,
    aitken_path          = aitken_path,
    convergence_criteria = convergence_criteria
  )
}


