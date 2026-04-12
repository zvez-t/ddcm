# S3 methods for "ddcm_mixture" objects.
#
# Provides: print, summary, coef, logLik, vcov, predict, nobs,
#           residuals, and as_dgp for ddcm_mixture objects.


# -- print

#' Print a finite-mixture DDC model
#'
#' @param x   A `"ddcm_mixture"` object.
#' @param ...  Ignored.
#' @export
print.ddcm_mixture <- function(x, ...) {
  cat(
    sprintf(
      "<ddcm_mixture: K = %d types, method = \"%s\">\n",
      x$n_types, x$method
    )
  )
  cat(
    sprintf(
      "  Log-lik : %10.4f  |  n_par : %d  |  BIC : %10.4f\n",
      x$loglik, x$n_par, x$bic
    )
  )
  cat(sprintf("  n_obs   : %d  |  n_indiv : %d\n", x$n_obs, x$n_indiv))
  cat(sprintf("  Converged : %s\n", x$converged))
  cat("\nMixing weights:\n")
  print(round(x$weights, 4L))

  cat("\nType-specific utility parameters (theta):\n")
  for (k in seq_len(x$n_types)) {
    nm <- x$type_labels[k]
    cat(sprintf("  [%s] ", nm))
    cat(paste(sprintf("%s=%6.4f", names(x$theta_list[[k]]),
                      x$theta_list[[k]]), collapse = "  "))
    cat("\n")
  }

  if (!is.null(x$gamma_list)) {
    cat("\nType-specific transition parameters (gamma):\n")
    for (k in seq_len(x$n_types)) {
      nm <- x$type_labels[k]
      cat(sprintf("  [%s] ", nm))
      cat(paste(sprintf("%s=%6.4f", names(x$gamma_list[[k]]),
                        x$gamma_list[[k]]), collapse = "  "))
      cat("\n")
    }
  }
  invisible(x)
}


# -- summary

#' Summarise a finite-mixture DDC model
#'
#' Computes standard errors and z-values for all free parameters via the
#' observed information matrix (numerical Hessian of the mixture log-
#' likelihood, evaluated at the MLE).  For EM estimates the Hessian is
#' computed at the EM solution.
#'
#' @param object A `"ddcm_mixture"` object.
#' @param ...   Ignored.
#' @return An object of class `"summary.ddcm_mixture"` (invisibly).
#' @export
summary.ddcm_mixture <- function(object, ...) {
  vc <- suppressWarnings(
    tryCatch(
      vcov(object),
      error = function(e) NULL
    )
  )

  # Build the coefficient table from the flat (packed) parameter vector
  # that matches the vcov layout.  When shared parameters exist, the packed
  # vector is shorter than the per-type expanded coef() output.
  K    <- object$n_types
  spec <- object$spec
  if (is.null(spec)) {
    spec <- tryCatch(
      .mixture_spec_dims(object$theta_list, object$gamma_list,
                         object$shared %||% list(), object$n_types),
      error = function(e) NULL
    )
  }

  if (!is.null(spec)) {
    # Guard against zero/near-zero weights before log() to avoid -Inf.
    w_s      <- pmax(object$weights, .Machine$double.eps)
    w_s      <- w_s / sum(w_s)
    pi_logit <- log(w_s[-K]) - log(w_s[K])
    par_hat  <- .pack_mixture_par(
      object$theta_list,
      object$gamma_list %||% vector("list", K),
      pi_logit, spec
    )
    # Structural params = everything except the (K-1) pi_logit at the end
    n_struct <- spec$n_par - (K - 1L)
    cf_struct <- par_hat[seq_len(n_struct)]
    names(cf_struct) <- spec$par_names[seq_len(n_struct)]
  } else {
    # Fallback when spec cannot be built (should not happen)
    cf_struct <- coef(object, which = "theta")
    if (!is.null(object$gamma_list) && length(object$gamma_list) > 0L) {
      cf_struct <- c(cf_struct, coef(object, which = "gamma"))
    }
    n_struct <- length(cf_struct)
  }

  n_struct <- length(cf_struct)

  if (is.null(vc) || all(is.na(vc))) {
    se <- rep(NA_real_, n_struct)
    zv <- rep(NA_real_, n_struct)
    pv <- rep(NA_real_, n_struct)
  } else {
    # vcov spans all n_par free params (theta/gamma + pi_logit)
    # Extract only the theta/gamma rows/cols (first n_struct)
    vc_struct <- vc[seq_len(n_struct), seq_len(n_struct), drop = FALSE]
    se <- sqrt(pmax(diag(vc_struct), 0.0))
    zv <- cf_struct / se
    pv <- 2 * stats::pnorm(-abs(zv))
  }

  tbl <- data.frame(
    Estimate   = cf_struct,
    Std.Error  = se,
    z.value    = zv,
    `Pr(>|z|)` = pv,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  out <- list(
    call                 = object$call,
    coef_table           = tbl,
    loglik               = object$loglik,
    n_par                = object$n_par,
    bic                  = object$bic,
    aic                  = object$aic,
    n_obs                = object$n_obs,
    n_indiv              = object$n_indiv,
    n_types              = object$n_types,
    method               = object$method,
    converged            = object$converged,
    weights              = object$weights,
    ll_path              = object$ll_path,
    convergence_criteria = if (!is.null(object$em_diagnostics))
                             object$em_diagnostics$convergence_criteria else NULL,
    aitken_path          = if (!is.null(object$em_diagnostics))
                             object$em_diagnostics$aitken_path else NULL
  )
  class(out) <- "summary.ddcm_mixture"
  out
}

#' @export
print.summary.ddcm_mixture <- function(x, digits = 4L, ...) {
  cat("\nFinite-Mixture DDC Model\n")
  cat("------------------------\n")
  if (!is.null(x$call)) {
    cat("Call: ")
    print(x$call)
    cat("\n")
  }
  cat(sprintf("K = %d types  |  method = \"%s\"  |  converged = %s\n",
              x$n_types, x$method, x$converged))
  cat(sprintf("Log-lik = %.4f  |  BIC = %.4f  |  AIC = %.4f\n",
              x$loglik, x$bic, x$aic))
  cat(sprintf("n_obs = %d  |  n_indiv = %d  |  n_par = %d\n",
              x$n_obs, x$n_indiv, x$n_par))
  cat("\nMixing weights:\n")
  print(round(x$weights, digits))
  cat("\nCoefficients:\n")
  print(round(x$coef_table, digits))

  if (!is.null(x$ll_path) && length(x$ll_path) > 0L) {
    cat(sprintf("\nEM path (%d iterations): LL %.4f \u2192 %.4f\n",
                length(x$ll_path),
                x$ll_path[1L],
                x$ll_path[length(x$ll_path)]))
  }
  if (!is.null(x$convergence_criteria)) {
    cc <- x$convergence_criteria
    cat(sprintf(
      "  Convergence: LL=%s  param=%s  weight=%s  aitken=%s\n",
      cc$ll_converged, cc$param_converged,
      cc$weight_converged, cc$aitken_converged
    ))
  }
  if (!is.null(x$aitken_path)) {
    valid_aitken <- x$aitken_path[is.finite(x$aitken_path)]
    if (length(valid_aitken) > 0L) {
      cat(sprintf("  Aitken \u2113\u221e (final): %.4f\n",
                  valid_aitken[length(valid_aitken)]))
    }
  }
  invisible(x)
}


# -- coef

#' Extract coefficients from a finite-mixture DDC model
#'
#' @param object A `"ddcm_mixture"` object.
#' @param which  Character.  `"all"` (default), `"theta"`, `"gamma"`, or
#'   `"weights"`.
#' @param type   Optional integer or character identifying a single type.
#'   E.g. `type = 1` or `type = "type1"`.  When `NULL` (default), parameters
#'   for all types are concatenated with type-labelled names.
#' @param ...    Ignored.
#' @return Named numeric vector.
#' @export
coef.ddcm_mixture <- function(object,
                               which = c("all", "theta", "gamma", "weights"),
                               type  = NULL,
                               ...) {
  which <- match.arg(which)
  K     <- object$n_types

  # Resolve type selector
  if (!is.null(type)) {
    if (is.numeric(type)) {
      k <- as.integer(type)
    } else {
      k <- match(as.character(type), object$type_labels)
    }
    if (is.na(k) || k < 1L || k > K) {
      stop_ddcm("`type` must be an integer 1..K or one of: ",
                paste(object$type_labels, collapse = ", "))
    }
    if (which == "theta")   return(object$theta_list[[k]])
    if (which == "gamma") {
      if (is.null(object$gamma_list)) return(setNames(numeric(0L), character(0L)))
      return(object$gamma_list[[k]])
    }
    # "all" or "weights" for a specific type
    if (which == "weights") return(object$weights[k])
    th <- object$theta_list[[k]]
    if (is.null(object$gamma_list)) return(th)
    return(c(th, object$gamma_list[[k]]))
  }

  # All types
  if (which == "weights") {
    w <- object$weights
    names(w) <- object$type_labels
    return(w)
  }

  if (which == "theta") {
    out <- unlist(lapply(seq_len(K), function(k) {
      th <- object$theta_list[[k]]
      names(th) <- paste0(object$type_labels[k], ".", names(th))
      th
    }))
    return(out)
  }

  if (which == "gamma") {
    if (is.null(object$gamma_list)) return(setNames(numeric(0L), character(0L)))
    out <- unlist(lapply(seq_len(K), function(k) {
      gm <- object$gamma_list[[k]]
      names(gm) <- paste0(object$type_labels[k], ".", names(gm))
      gm
    }))
    return(out)
  }

  # "all": theta + gamma for all types, then weights
  theta_part <- unlist(lapply(seq_len(K), function(k) {
    th <- object$theta_list[[k]]
    names(th) <- paste0(object$type_labels[k], ".", names(th))
    th
  }))
  gamma_part <- if (!is.null(object$gamma_list)) {
    unlist(lapply(seq_len(K), function(k) {
      gm <- object$gamma_list[[k]]
      names(gm) <- paste0(object$type_labels[k], ".", names(gm))
      gm
    }))
  } else {
    setNames(numeric(0L), character(0L))
  }
  weight_part <- object$weights
  names(weight_part) <- paste0("pi.", object$type_labels)

  c(theta_part, gamma_part, weight_part)
}


# -- logLik

#' Extract the log-likelihood from a finite-mixture DDC model
#'
#' @param object A `"ddcm_mixture"` object.
#' @param ...    Ignored.
#' @return A `"logLik"` object with `df` and `nobs` attributes.
#' @export
logLik.ddcm_mixture <- function(object, ...) {
  val           <- object$loglik
  attr(val, "df")   <- object$n_par
  attr(val, "nobs") <- object$n_obs
  class(val)        <- "logLik"
  val
}


# -- vcov

#' Variance-covariance matrix for a finite-mixture DDC model
#'
#' Computes the inverse of the observed information matrix by evaluating a
#' numerical Hessian of the mixture negative log-likelihood at the estimated
#' parameters.  For EM estimates the Hessian is evaluated at the EM solution
#' (which is **not** guaranteed to be a stationary point of the full-data
#' likelihood; use `method = "mle"` for asymptotically valid SEs).
#'
#' @param object A `"ddcm_mixture"` object.
#' @param ...    Ignored.
#' @return Numeric matrix of dimension `n_par - n_par`.  Contains `NA` when
#'   the Hessian is singular or when the object was estimated with EM
#'   (where analytical SEs are not available without the Louis formula).
#' @export
vcov.ddcm_mixture <- function(object, ...) {
  K         <- object$n_types
  n_par     <- object$n_par
  na_mat    <- function() {
    m <- matrix(NA_real_, n_par, n_par)
    cn <- .mixture_coef_names(object)
    dimnames(m) <- list(cn, cn)
    m
  }

  if (identical(object$method, "em")) {
    message(
      "[ddcm] vcov() for EM-fitted mixtures uses a numerical Hessian at the ",
      "EM solution; standard errors are approximate."
    )
  }

  spec <- object$spec
  if (is.null(spec)) {
    # Rebuild spec from the theta/gamma lists and shared info
    spec <- tryCatch(
      .mixture_spec_dims(object$theta_list, object$gamma_list,
                         object$shared %||% list(), K),
      error = function(e) NULL
    )
    if (is.null(spec)) return(na_mat())
  }

  obs_info <- tryCatch({
    dt       <- NULL   # no data stored; reconstruct from stored indices
    NULL
  }, error = function(e) NULL)

  # We need the obs_info to build the NLL; ddcm_mixture does not store
  # the raw data.  We reconstruct it from the stored obs indices.
  # Retrieve stored obs info from the fitted object (requires recomputing).
  # As a fallback we warn and return NA.
  if (is.null(object$obs_info_cache)) {
    warning(
      "[ddcm] vcov.ddcm_mixture(): observation index cache not found. ",
      "Standard errors unavailable. ",
      "This will be resolved in a future release."
    )
    return(na_mat())
  }

  obs_info <- object$obs_info_cache

  nll_fn <- .make_mle_nll(
    spec             = spec,
    util_fn          = object$util_fn,
    P                = object$P,
    S                = object$S,
    K                = object$K,
    beta             = object$beta,
    action_levels    = object$action_levels,
    transition_model = object$transition_model,
    obs_info         = obs_info,
    opts             = object$opts %||% bellman_opts()
  )

  # Build flat par at estimate.
  # Guard against zero/near-zero weights (degenerate MLE solution) before
  # computing pi_logit = log(pi_k / pi_K), otherwise log(0) = -Inf.
  w_vc     <- pmax(object$weights, .Machine$double.eps)
  w_vc     <- w_vc / sum(w_vc)
  pi_logit <- log(w_vc[-K]) - log(w_vc[K])
  par_hat  <- .pack_mixture_par(object$theta_list, object$gamma_list %||%
                                  vector("list", K),
                                pi_logit, spec)

  H <- tryCatch(
    stats::optimHess(par_hat, nll_fn),
    error = function(e) {
      warning("[ddcm] Hessian computation failed: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(H)) return(na_mat())

  cn <- .mixture_coef_names(object)
  vc <- .invert_hessian_robust(H, par_names = cn)
  if (is.null(vc)) return(na_mat())

  dimnames(vc) <- list(cn, cn)
  vc
}

# Build coefficient names in the same order as the flat parameter vector
# used by the MLE/EM optimiser.  When `shared` parameters are present the
# flat vector is shorter than K * p_theta + K * p_gamma + (K-1), so we
# must use the authoritative `spec$par_names`.
.mixture_coef_names <- function(object) {
  spec <- object$spec
  if (is.null(spec)) {
    spec <- .mixture_spec_dims(
      object$theta_list,
      object$gamma_list,
      object$shared %||% list(),
      object$n_types
    )
  }
  spec$par_names
}


# -- predict

#' Predict from a finite-mixture DDC model
#'
#' @param object  A `"ddcm_mixture"` object.
#' @param newdata Optional.  Not currently used; predictions are in-sample.
#' @param type    Character.  `"posterior"` (default) returns the \eqn{N_i
#'   \times K} matrix of posterior type probabilities (the E-step output).
#'   `"prob"` returns average predicted choice probabilities for each
#'   individual (posterior-weighted sum of type-specific CCPs).
#' @param ...     Ignored.
#' @return
#'   * `type = "posterior"`: N_i - K numeric matrix with row names equal to
#'     the agent identifiers and column names equal to `object$type_labels`.
#'   * `type = "prob"`: N_i - K_actions matrix of posterior-weighted CCPs.
#' @export
predict.ddcm_mixture <- function(object,
                                  newdata = NULL,
                                  type    = c("posterior", "prob"),
                                  ...) {
  type <- match.arg(type)

  if (type == "posterior") {
    return(object$posterior)
  }

  # "prob": average CCP weighted by posterior
  # Requires re-running Bellman for each type (or use cached V/ccp if present)
  K_types   <- object$n_types
  K_actions <- object$K
  S         <- object$S
  n_indiv   <- object$n_indiv
  posterior <- object$posterior  # n_indiv x K_types

  # Build per-type CCPs
  ccp_list <- vector("list", K_types)
  for (k in seq_len(K_types)) {
    P_k <- if (!is.null(object$transition_model) && !is.null(object$gamma_list)) {
      tryCatch(
        build_P_from_gamma(object$transition_model, object$gamma_list[[k]],
                           S, K_actions, object$action_levels),
        error = function(e) object$P
      )
    } else {
      object$P
    }
    util_k <- tryCatch(
      .base_util_from_fn(object$util_fn, object$theta_list[[k]], S, K_actions),
      error = function(e) NULL
    )
    if (is.null(util_k)) {
      ccp_list[[k]] <- matrix(1.0 / K_actions, S, K_actions)
    } else {
      bel_k <- tryCatch(
        bellman_operator(util_k, P_k, object$beta),
        error = function(e) NULL
      )
      ccp_list[[k]] <- if (is.null(bel_k)) matrix(1.0 / K_actions, S, K_actions) else bel_k$ccp
    }
  }

  # For each individual, posterior-weight the CCPs
  # We need obs_s (first-period state) -- use the row in the posterior matrix
  # (ordered by individual).  CCPs are indexed by state.
  # Since we don't have obs_s stored per individual, return the ergodic mix.
  # Average CCP across states, weighted by posterior: dim n_indiv x K_actions
  out <- matrix(0.0, n_indiv, K_actions)
  for (k in seq_len(K_types)) {
    # Average CCP across states for type k (use uniform state weight as proxy)
    avg_ccp_k <- colMeans(ccp_list[[k]])   # length K_actions
    for (i in seq_len(n_indiv)) {
      out[i, ] <- out[i, ] + posterior[i, k] * avg_ccp_k
    }
  }
  colnames(out) <- as.character(object$action_levels)
  rownames(out) <- as.character(object$indiv_ids)
  out
}


# -- nobs

#' Number of observations in a finite-mixture DDC model
#'
#' @param object A `"ddcm_mixture"` object.
#' @param ...    Ignored.
#' @return Integer scalar.
#' @importFrom stats nobs
#' @export
nobs.ddcm_mixture <- function(object, ...) object$n_obs


# -- em_diagnostics

#' Extract EM convergence diagnostics from a fitted finite-mixture DDC model
#'
#' Returns the iteration-level diagnostic paths stored on a
#' `"ddcm_mixture"` object fitted with `method = "em"`.  Returns `NULL`
#' invisibly when the object was fitted with MLE.
#'
#' @param object A `"ddcm_mixture"` object.
#' @param ...    Ignored.
#' @return A named list with elements:
#'   \describe{
#'     \item{`theta_path`}{List of K matrices (n_iter \eqn{\times} p_theta)
#'       recording per-type utility parameter values at each EM iteration.}
#'     \item{`weight_path`}{n_iter \eqn{\times} K matrix of mixing weights.}
#'     \item{`aitken_path`}{Numeric vector of Aitken \eqn{\ell_\infty}
#'       estimates; `NA` for iterations with insufficient history.}
#'     \item{`convergence_criteria`}{Named list: `ll_converged`,
#'       `param_converged`, `weight_converged`, `aitken_converged`, `iter`.}
#'   }
#'   Returns `NULL` invisibly when the object was fitted with `method = "mle"`.
#' @seealso [ddcm_mixture()], [em_iterate()]
#' @export
em_diagnostics <- function(object, ...) UseMethod("em_diagnostics")

#' @rdname em_diagnostics
#' @export
em_diagnostics.ddcm_mixture <- function(object, ...) {
  if (is.null(object$em_diagnostics)) {
    message(
      "[ddcm] em_diagnostics(): object was fitted with method = \"mle\"; ",
      "no EM paths available."
    )
    return(invisible(NULL))
  }
  object$em_diagnostics
}


# -- as_dgp

#' Convert a fitted finite-mixture DDC model to a mixture DGP
#'
#' Creates a [new_mixture_dgp()] object from the estimated parameters, useful
#' for simulation-based post-estimation analysis and Monte Carlo studies
#' centred on the estimated mixture.
#'
#' @param x             A `"ddcm_mixture"` object.
#' @param initial_dist  Passed to each component [new_dgp()].  Default
#'   `"ergodic"`.
#' @param obs_design    Observation-layer design.  Default `NULL`.
#' @param ...           Additional arguments passed to [new_dgp()].
#' @return A `"ddcm_mixture_dgp"` object.
#' @export
as_dgp.ddcm_mixture <- function(x, initial_dist = "ergodic",
                                 obs_design = NULL, ...) {
  if (!inherits(x, "ddcm_mixture")) {
    stop_ddcm("`x` must be a `\"ddcm_mixture\"` object.")
  }

  K         <- x$n_types
  S         <- x$S
  K_actions <- x$K

  dgp_list <- lapply(seq_len(K), function(k) {
    P_k <- if (!is.null(x$transition_model) && !is.null(x$gamma_list)) {
      tryCatch(
        build_P_from_gamma(x$transition_model, x$gamma_list[[k]],
                           S, K_actions, x$action_levels),
        error = function(e) x$P
      )
    } else {
      x$P
    }

    dgp_k <- new_dgp(
      util_fn      = x$util_fn,
      theta        = x$theta_list[[k]],
      transitions  = P_k,
      beta         = x$beta,
      initial_dist = initial_dist,
      obs_design   = obs_design,
      ...
    )

    # Populate Bellman output by re-solving
    solve_dgp(dgp_k)
  })

  names(dgp_list) <- x$type_labels

  # Guard against degenerate MLE solutions where one weight underflows to 0.
  # new_mixture_dgp() requires strictly positive weights; clip and warn.
  safe_weights <- x$weights
  degenerate   <- !is.finite(safe_weights) | safe_weights <= 0
  if (any(degenerate)) {
    warning(
      "[ddcm] as_dgp(): mixing weight(s) for type(s) ",
      paste(which(degenerate), collapse = ", "),
      " are non-positive or non-finite (degenerate MLE solution). ",
      "Clipping to a small positive value. ",
      "Consider re-fitting with different starting values."
    )
    safe_weights[degenerate] <- .Machine$double.xmin
    safe_weights <- safe_weights / sum(safe_weights)
  }

  result <- new_mixture_dgp(dgp_list, safe_weights)
  # All component DGPs were solved above; mark the mixture as solved too
  result$solved <- TRUE
  result
}
