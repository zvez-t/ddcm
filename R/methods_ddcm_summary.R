# S3 summary and core extraction methods for the ddcm class.


# -- print ----------------------------------------------------------------------

#' Print a fitted DDC model
#'
#' @param x   A `"ddcm"` object.
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.ddcm <- function(x, ...) {
  hor_str <- if (identical(x$horizon, "infinite")) "infinite" else
    paste(x$horizon, "periods")

  cat("<ddcm> Dynamic Discrete Choice Model\n")
  cat(sprintf("  Formula   : %s\n", deparse(x$formula)))
  cat(sprintf("  Algorithm : %s\n", toupper(x$algorithm)))
  cat(sprintf("  Horizon   : %s\n", hor_str))
  cat(sprintf("  Beta      : %.4f\n", x$beta))
  if (!is.null(x$engine_used))
    cat(sprintf("  Engine    : %s (specified: %s)\n", x$engine_used, x$engine))
  if (!is.null(x$inner_algo))
    cat(sprintf("  Inner algo: %s\n", x$inner_algo))
  if (!is.null(x$error_dist))
    cat(sprintf("  Error dist: %s\n", .error_dist_type(x$error_dist)))
  cat(sprintf("  Error sep : %s\n", if (is.null(x$error_sep)) TRUE else x$error_sep))
  if (!is.null(x$n_sim_draws) && !isTRUE(x$error_sep))
    cat(sprintf("  Sim draws : %d\n", x$n_sim_draws))
  if (!is.null(x$obs_model))
    cat(sprintf("  HMM obs   : %s emission\n", x$obs_model$type))
  cat(sprintf("  States    : %d\n",   x$state_space$n_states))
  cat(sprintf("  N obs     : %d\n",   x$n_obs))
  cat(sprintf("  Converged : %s\n",   x$converged))
  cat(sprintf("  Log-lik   : %.4f\n", x$loglik))
  cat("  Parameters:\n")
  nms <- names(x$theta)
  if (is.null(nms)) nms <- paste0("theta[", seq_along(x$theta), "]")
  for (i in seq_along(x$theta)) {
    cat(sprintf("    %-20s %10.6f\n", nms[i], x$theta[i]))
  }
  if (!is.null(x$gamma) && length(x$gamma) > 0L) {
    cat("  Transition parameters:\n")
    gnms <- names(x$gamma)
    if (is.null(gnms)) gnms <- paste0("gamma[", seq_along(x$gamma), "]")
    for (i in seq_along(x$gamma)) {
      cat(sprintf("    %-20s %10.6f\n", gnms[i], x$gamma[i]))
    }
  }
  invisible(x)
}


# -- summary --------------------------------------------------------------------

#' Summarise a fitted DDC model
#'
#' Returns a `"summary.ddcm"` object that is auto-printed with a formatted
#' coefficient table (including standard errors and z-statistics), model
#' dimensions, AIC, BIC, and convergence status.
#'
#' @param object  A `"ddcm"` object.
#' @param vcov.   Logical. If `TRUE` (default) the observed information matrix
#'   is numerically inverted to produce standard errors, z-values, and
#'   p-values. Set to `FALSE` for a faster summary showing only point estimates.
#' @param ...     Ignored.
#'
#' @return An object of class `"summary.ddcm"`.  Key fields: `$coef_tbl`,
#'   `$loglik`, `$aic`, `$bic`, `$vcov`, `$n_obs`, `$n_states`,
#'   `$n_actions`, `$converged`.
#' @export
summary.ddcm <- function(object, vcov. = TRUE, ...) {
  nms <- names(object$theta)
  if (is.null(nms)) nms <- paste0("theta[", seq_along(object$theta), "]")

  has_gamma  <- !is.null(object$gamma) && length(object$gamma) > 0L
  n_gamma    <- if (has_gamma) length(object$gamma) else 0L
  np         <- length(object$theta) + n_gamma
  all_pars   <- coef(object, which = "all")  # c(theta, gamma) or just theta
  all_nms    <- names(all_pars)
  if (is.null(all_nms)) all_nms <- paste0("par[", seq_len(np), "]")

  aic <- -2 * object$loglik + 2 * np
  bic <- -2 * object$loglik + np * log(max(object$n_obs, 1L))

  vc <- if (vcov.) {
    tryCatch(stats::vcov(object), warning = function(w) NULL, error = function(e) NULL)
  } else NULL
  coef_tbl <- .format_coef_table(all_pars, vc, all_nms)

  eng      <- if (!is.null(object$engine))       object$engine       else "auto"
  eng_used <- if (!is.null(object$engine_used))  object$engine_used  else .resolve_engine(eng)
  ialgo    <- if (!is.null(object$inner_algo))   object$inner_algo   else "vfi"
  opts_obj <- object$opts %||% bellman_opts()
  btol     <- opts_obj$tol
  biter    <- opts_obj$max_iter
  edist    <- if (!is.null(object$error_dist))   .error_dist_type(object$error_dist) else "ev1"
  esep     <- if (!is.null(object$error_sep)) object$error_sep else TRUE
  nsdraw   <- if (!is.null(object$n_sim_draws)) object$n_sim_draws else 500L

  structure(
    list(
      formula      = object$formula,
      algorithm    = object$algorithm,
      horizon      = object$horizon,
      beta         = object$beta,
      engine       = eng,
      engine_used  = eng_used,
      inner_algo   = ialgo,
      bellman_tol  = btol,
      bellman_iter = biter,
      error_dist   = edist,
      error_sep    = esep,
      n_sim_draws  = nsdraw,
      obs_model    = object$obs_model,
      joint_model  = has_gamma,
      transition_model = object$transition_model,
      n_gamma      = n_gamma,
      n_obs     = object$n_obs,
      n_states  = object$state_space$n_states,
      n_actions = attr(object$P, "n_actions"),
      converged = object$converged,
      loglik    = object$loglik,
      aic       = aic,
      bic       = bic,
      vcov      = vc,
      coef_tbl  = coef_tbl
    ),
    class = "summary.ddcm"
  )
}

#' @importFrom stats pnorm printCoefmat vcov
#' @export
print.summary.ddcm <- function(x, ...) {
  hor_str <- if (identical(x$horizon, "infinite")) "infinite" else
    paste(x$horizon, "periods")

  cat("\nDynamic Discrete Choice Model\n")
  cat(strrep("-", 52), "\n", sep = "")
  cat(sprintf("Formula   : %s\n",    deparse(x$formula)))
  cat(sprintf("Algorithm : %s\n",    toupper(x$algorithm)))
  cat(sprintf("Horizon   : %s\n",    hor_str))
  cat(sprintf("Beta      : %.4f\n",  x$beta))
  cat(sprintf("Engine    : %s (specified: %s)\n", x$engine_used, x$engine))
  cat(sprintf("Inner algo: %s\n",    x$inner_algo))
  cat(sprintf("Bellman   : tol = %.2g,  max_iter = %d\n", x$bellman_tol, x$bellman_iter))
  if (!is.null(x$error_dist))
    cat(sprintf("Error dist: %s\n", x$error_dist))
  cat(sprintf("Error sep : %s\n", x$error_sep))
  if (!isTRUE(x$error_sep))
    cat(sprintf("Sim draws : %d\n", x$n_sim_draws))
  if (!is.null(x$obs_model))
    cat(sprintf("HMM obs   : %s emission\n", x$obs_model$type))
  if (isTRUE(x$joint_model) && !is.null(x$transition_model))
    cat(sprintf("Trans mdl : %s (%d gamma params)\n",
                x$transition_model$type, x$n_gamma))
  cat(sprintf("N obs     : %d\n",    x$n_obs))
  cat(sprintf("States    : %d\n",    x$n_states))
  cat(sprintf("Actions   : %d\n",    x$n_actions))
  cat(sprintf("Converged : %s\n",    x$converged))
  cat(sprintf("Log-lik   : %.6f\n",  x$loglik))
  cat(sprintf("AIC       : %.4f\n",  x$aic))
  cat(sprintf("BIC       : %.4f\n\n", x$bic))
  cat("Coefficients:\n")
  stats::printCoefmat(
    x$coef_tbl, digits = 6L, signif.stars = TRUE,
    has.Pvalue = "Pr(>|z|)" %in% names(x$coef_tbl), ...
  )
  cat(strrep("-", 52), "\n", sep = "")
  invisible(x)
}


# -- coef / logLik --------------------------------------------------------------

#' Extract coefficients from a fitted DDC model
#'
#' @param object A `"ddcm"` object.
#' @param which  Character scalar.  `"all"` (default) returns the full
#'   parameter vector — both utility parameters `theta` and, for jointly
#'   estimated models, transition parameters `gamma`.  `"theta"` returns only
#'   the utility parameters.  `"gamma"` returns only the transition parameters
#'   (a zero-length vector for non-joint models).
#' @param ...    Ignored.
#'
#' @return Named numeric vector.
#' @export
coef.ddcm <- function(object, which = c("all", "theta", "gamma"), ...) {
  which     <- match.arg(which)
  has_gamma <- !is.null(object$gamma) && length(object$gamma) > 0L
  if (which == "theta") return(object$theta)
  if (which == "gamma") {
    if (!has_gamma) return(setNames(numeric(0L), character(0L)))
    return(object$gamma)
  }
  # "all": include gamma when present
  if (!has_gamma) return(object$theta)
  c(object$theta, object$gamma)
}

#' Extract the log-likelihood from a fitted DDC model
#'
#' @param object A `"ddcm"` object.
#' @param ...    Ignored.
#'
#' @return A `"logLik"` object with attributes `df` (number of parameters)
#'   and `nobs` (number of observations used in estimation).
#' @export
logLik.ddcm <- function(object, ...) {
  if (!is.null(object$algorithm) && object$algorithm %in% c("smm", "gmm")) {
    stop_ddcm(
      object$algorithm, " has no log-likelihood. ",
      "Use the SMM/GMM objective value from `summary()` or fit with ",
      "algorithm = \"nfxp\" / \"ccp\" / \"mpec\" for a likelihood."
    )
  }
  val <- object$loglik
  n_gamma         <- if (!is.null(object$gamma)) length(object$gamma) else 0L
  attr(val, "df")   <- length(object$theta) + n_gamma
  attr(val, "nobs") <- object$n_obs
  class(val)        <- "logLik"
  val
}