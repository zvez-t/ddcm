# Diagnostic methods for the ddcm class.


# -- vcov -----------------------------------------------------------------------

#' Variance-covariance matrix of estimated parameters
#'
#' Computes the variance-covariance matrix by numerically inverting the
#' observed information matrix (Hessian of the negative log-likelihood at the
#' MLE). The log-likelihood is reconstructed from stored model components so
#' no original data is needed.
#'
#' For SMM and GMM models, the sandwich delta-method variance is used instead:
#' \deqn{V(\hat\theta) = \frac{1}{n}(J^\top W J)^{-1} J^\top W \Omega W J
#'   (J^\top W J)^{-1}}
#' where \eqn{J = \partial m(\hat\theta)/\partial\theta'} is the numerical
#' Jacobian of the model moments, \eqn{W} is the weight matrix used in
#' estimation, and \eqn{\Omega = \text{diag}(\hat{m}) - \hat{m}\hat{m}'} is
#' the multinomial variance of the empirical moments.
#'
#' @param object A `"ddcm"` object.
#' @param ...    Ignored.
#'
#' @details
#' The exact log-likelihood (Bellman-based) is used for all algorithms,
#' including models originally estimated with `"ccp"`. Standard errors are
#' therefore consistent and comparable with those from NFXP.
#'
#' For finite-horizon models, `time_ids` must be stored in the object; this
#' requires fitting with the current package version.
#'
#' @return A \eqn{p \times p} named numeric matrix, or a matrix of `NA` with
#'   a warning if the Hessian is singular or could not be computed.
#'
#' @importFrom stats optimHess vcov coef
#' @export
vcov.ddcm <- function(object, ...) {
  n_theta     <- length(object$theta)
  n_gamma     <- if (!is.null(object$gamma)) length(object$gamma) else 0L
  np          <- n_theta + n_gamma        # total parameter count
  S           <- object$state_space$n_states
  K           <- attr(object$P, "n_actions")
  is_infinite <- identical(object$horizon, "infinite")
  esep        <- if (!is.null(object$error_sep)) object$error_sep else TRUE
  nsdraw      <- if (!is.null(object$n_sim_draws)) object$n_sim_draws else 500L
  shproc      <- object$shock_process

  # Build combined parameter names (theta then gamma)
  nms_theta <- names(object$theta)
  if (is.null(nms_theta)) nms_theta <- paste0("theta[", seq_len(n_theta), "]")
  nms_gamma <- if (n_gamma > 0L) names(object$gamma) else character(0L)
  if (n_gamma > 0L && is.null(nms_gamma))
    nms_gamma <- paste0("gamma[", seq_len(n_gamma), "]")
  nms <- c(nms_theta, nms_gamma)

  # -- SMM / GMM: delta-method sandwich variance -----------------------------
  if (object$algorithm %in% c("smm", "gmm")) {
    m_hat   <- object$inner$moments_hat
    W       <- object$inner$weight_matrix
    P_obj   <- object$P
    beta    <- object$beta
    ufn     <- object$util_fn
    theta0  <- object$theta
    n_obs   <- object$n_obs
    L       <- length(m_hat)

    # Model moment function
    m_fn <- if (object$algorithm == "smm") {
      function(theta) {
        util <- .base_util_from_fn(ufn, theta, S, K)
        bel  <- tryCatch(
          bellman_operator(util, P_obj, beta,
                           opts          = object$opts,
                           error_sep     = esep,
                           n_sim_draws   = nsdraw,
                           shock_process = shproc,
                           util_fn       = ufn,
                           theta         = theta),
          error = function(e) NULL
        )
        if (is.null(bel)) return(rep(NA_real_, L))
        .smm_forward_moments(
          ccp       = bel$ccp,
          P         = P_obj,
          S         = S,
          K         = K,
          n_agents  = object$inner$n_sim_smm,
          n_periods = object$inner$n_sim_smm,
          burn_in   = 50L,
          seed      = object$inner$smm_seed
        )
      }
    } else {
      # gmm: analytic ergodic moments
      function(theta) {
        util <- .base_util_from_fn(ufn, theta, S, K)
        bel  <- tryCatch(
          bellman_operator(util, P_obj, beta,
                           opts          = object$opts,
                           error_sep     = esep,
                           n_sim_draws   = nsdraw,
                           shock_process = shproc,
                           util_fn       = ufn,
                           theta         = theta),
          error = function(e) NULL
        )
        if (is.null(bel)) return(rep(NA_real_, L))
        .gmm_ergodic_moments(bel$ccp, P_obj, S, K)
      }
    }

    # Numerical Jacobian: J (L x p)
    m0  <- m_fn(theta0)
    if (anyNA(m0)) return(.na_vcov(np, nms))
    h   <- 1e-5
    J   <- matrix(0.0, L, np)
    for (j in seq_len(np)) {
      th_h     <- theta0
      th_h[j]  <- th_h[j] + h
      m_h      <- m_fn(th_h)
      if (anyNA(m_h)) return(.na_vcov(np, nms))
      J[, j]   <- (m_h - m0) / h
    }

    # Omega: multinomial variance of m_hat (L x L)
    Omega <- diag(m_hat) - tcrossprod(m_hat)

    # Sandwich: A = J'WJ  (p x p);  B = J'W*Omega*W*J  (p x p)
    JtW <- t(J) %*% W
    A   <- JtW %*% J
    B   <- JtW %*% Omega %*% W %*% J

    Ainv <- tryCatch(
      solve(A),
      error = function(e) {
        warning("[ddcm] SMM/GMM: J'WJ is singular; standard errors unavailable.")
        NULL
      }
    )
    if (is.null(Ainv)) return(.na_vcov(np, nms))

    vc <- (Ainv %*% B %*% Ainv) / n_obs
    dimnames(vc) <- list(nms, nms)
    return(vc)
  }

  # Snapshot variables for closure (avoids capturing the full ddcm object)
  s_ids <- object$state_ids
  a_ids <- object$action_ids
  P     <- object$P
  beta  <- object$beta
  ufn   <- object$util_fn

  # ── Joint model: NLL over c(theta, gamma) ────────────────────────────────────
  is_joint <- n_gamma > 0L && !is.null(object$inner$trans_from)

  if (is_joint && is_infinite) {
    tm_fit     <- object$inner$transition_model
    trans_from <- object$inner$trans_from
    trans_act  <- object$inner$trans_action_id
    trans_to   <- object$inner$trans_to
    al         <- attr(P, "action_levels")

    nll_fn_joint <- function(par) {
      theta <- par[seq_len(n_theta)]
      gamma <- par[n_theta + seq_len(n_gamma)]
      sol <- .solve_model(theta, ufn, P, beta, S, K, object$opts,
                          gamma = gamma, transition_model = tm_fit,
                          action_levels = al)
      if (is.null(sol)) return(1e15)
      choice_ll <- sum(.obs_loglik(sol$ccp, s_ids, a_ids))
      trans_ll  <- .trans_loglik_vec(.as_dense_P(sol$P_used),
                                     trans_from, trans_act, trans_to)
      -(choice_ll + trans_ll)
    }

    return(.compute_vcov(c(object$theta, object$gamma), nll_fn_joint, nms))
  }

  # ── Standard theta-only NLL (NFXP / CCP / MSL) ───────────────────────────────
  if (is_infinite) {
    nll_fn <- function(theta) {
      sol <- .solve_model(theta, ufn, P, beta, S, K, object$opts,
                          error_sep = esep, n_sim_draws = nsdraw,
                          shock_process = shproc)
      if (is.null(sol)) return(1e15)
      -sum(.obs_loglik(sol$ccp, s_ids, a_ids))
    }
  } else {
    tids <- object$time_ids
    if (is.null(tids)) {
      warning("[ddcm] vcov() for finite-horizon models requires time indices. ",
              "Re-fit with the current package version to enable vcov().")
      return(.na_vcov(n_theta, nms_theta))
    }
    T_hor  <- object$horizon
    nll_fn <- function(theta) {
      util  <- .base_util_from_fn(ufn, theta, S, K)
      bel   <- bellman_finite(util, P, beta, T_hor)
      log_p <- vapply(seq_along(s_ids), function(i) {
        .safe_log(bel$ccp[[tids[i]]][s_ids[i], a_ids[i]])
      }, numeric(1L))
      -sum(log_p)
    }
  }

  .compute_vcov(object$theta, nll_fn, nms_theta)
}


# -- nobs -----------------------------------------------------------------------

#' Number of observations used in estimation
#'
#' @param object A `"ddcm"` object.
#' @param ...    Ignored.
#' @return Integer scalar -- number of agent-period observations.
#' @importFrom stats nobs
#' @export
nobs.ddcm <- function(object, ...) object$n_obs


# -- residuals -----------------------------------------------------------------

#' Generalised residuals from a fitted DDC model
#'
#' Returns the difference between observed choice indicators and predicted
#' conditional choice probabilities.
#'
#' @param object A `"ddcm"` object.
#' @param type   Character. `"response"` (default) returns the raw matrix
#'   \eqn{1[a_{it}=k] - \hat{P}(k \mid s_{it};\hat\theta)}.
#'   `"pearson"` standardises each cell by
#'   \eqn{\sqrt{\hat{P}(1-\hat{P})}}.
#' @param ...    Ignored.
#'
#' @return An \eqn{n \times K} numeric matrix.  Column names are the original
#'   action labels.
#' @importFrom stats residuals
#' @export
residuals.ddcm <- function(object, type = c("response", "pearson"), ...) {
  type  <- match.arg(type)
  probs <- predict(object, type = "prob")
  n     <- nrow(probs)
  K     <- ncol(probs)

  obs_mat <- matrix(0.0, n, K)
  for (i in seq_len(n)) obs_mat[i, object$action_ids[i]] <- 1.0

  raw <- obs_mat - probs
  colnames(raw) <- colnames(probs)
  if (type == "response") return(raw)

  denom <- sqrt(pmax(probs * (1.0 - probs), .Machine$double.eps))
  raw / denom
}


# -- plot -----------------------------------------------------------------------

#' Diagnostic plots for a fitted DDC model
#'
#' @param x      A `"ddcm"` object.
#' @param type   Character. One of `"value"`, `"policy"`, `"transitions"`.
#' @param action Integer. Which action's transition matrix to show when
#'   `type = "transitions"`.  Default `1L`.
#' @param period Integer. Which period to plot for finite-horizon models
#'   (ignored for infinite-horizon).  Default `1L`.
#' @param ...    Additional graphical parameters forwarded to the base-graphics
#'   function.
#'
#' @return Invisibly returns `x`.
#' @export
plot.ddcm <- function(x, type = c("value", "policy", "transitions"),
                      action = 1L, period = 1L, ...) {
  type        <- match.arg(type)
  is_infinite <- identical(x$horizon, "infinite")

  col <- .ddcm_col()
  old_par <- .ddcm_par_bump()
  on.exit(graphics::par(old_par), add = TRUE)

  if (type == "value") {
    V     <- if (is_infinite) x$V else x$V[, min(as.integer(period), ncol(x$V))]
    idx   <- which(is.finite(V))
    if (length(idx) == 0L) {
      message("plot.ddcm: value function contains no finite values; skipping value plot.")
      return(invisible(x))
    }
    graphics::plot(
      idx, V[idx],
      type = "b", pch = 16, lwd = 1.5, col = col$primary,
      xlab = "State index", ylab = "V(s)",
      main = "Value function", ...
    )
    .ddcm_panel_grid()

  } else if (type == "policy") {
    ccp <- if (is_infinite) x$ccp else
      x$ccp[[min(as.integer(period), length(x$ccp))]]
    K   <- ncol(ccp)
    S   <- nrow(ccp)
    al  <- as.character(attr(x$P, "action_levels"))
    cols <- col$actions[seq_len(min(K, length(col$actions)))]
    graphics::matplot(
      seq_len(S), ccp,
      type = "b", pch = 16, lty = 1, lwd = 1.8, col = cols,
      xlab = "State index", ylab = "P(a | s)",
      main = "Policy function (CCPs)", ...
    )
    graphics::legend("topright", legend = al, col = cols,
                     lty = 1, pch = 16, lwd = 1.8, bty = "n", cex = 0.9)
    .ddcm_panel_grid(h = c(0.25, 0.5, 0.75))

  } else if (type == "transitions") {
    action <- as.integer(action)
    if (action < 1L || action > length(x$P)) {
      stop_ddcm("`action` must be an integer in 1:", length(x$P), ".")
    }
    Pk <- as.matrix(x$P[[action]])
    S  <- nrow(Pk)
    al <- as.character(attr(x$P, "action_levels"))
    graphics::image(
      x    = seq_len(S), y = seq_len(S), z = t(Pk),
      zlim = c(0, max(Pk, 1e-9)),
      xlab = "From state (s)", ylab = "To state (s')",
      main = paste0("Transition matrix - ", al[action]),
      col  = .ddcm_heatmap_pal(50L, "blue"), ...
    )
  }

  invisible(x)
}