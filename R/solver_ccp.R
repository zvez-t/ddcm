# Conditional Choice Probability (CCP) estimator — Hotz & Miller (1993),
# extended by Aguirregabiria & Mira (2002) AM-CCP.
#
# The CCP approach avoids the expensive inner Bellman fixed-point by
# inverting the mapping from CCPs to value functions using observed choice
# frequencies as initial estimates, then iterating the policy-function
# representation of the Bellman equation.
#
# Two estimators are provided:
#   ccp_solve()      — AM-style iterated CCP (default: 1 NPL iteration)
#   ccp_emax()       — compute the Emax from a given CCP matrix (helper)


# ── Internal helpers ──────────────────────────────────────────────────────────

#' Compute the Emax from a CCP matrix under logit errors
#'
#' Given a matrix of conditional choice probabilities P(a|s), the integrated
#' expected maximum utility (Emax) is:
#' \deqn{W(s) = \sum_a P(a|s)\,[v(s,a) - \log P(a|s)]}
#' where v(s,a) = u(s,a) + beta * EV(s,a).  This uses Hotz-Miller's inversion:
#' log P(a|s) - log P(a_0|s) = v(s,a) - v(s,a_0), so with action a_0 = 1 as
#' the normalisation:
#' \deqn{v(s,a) - v(s,1) = \log P(a|s) - \log P(a_0|s)}
#' Combined with the logit Emax formula, the full expression simplifies to:
#' \deqn{W(s) = v(s,1) - \log P(1|s) + \gamma}
#' which only requires the normalised value of the reference action.
#'
#' @param v_ref  Numeric vector of length S. Choice-specific value of the
#'   reference action (a = 1).
#' @param p_ref  Numeric vector of length S. CCP of the reference action.
#'
#' @return Numeric vector of length S. The Emax W(s).
#'
#' @keywords internal
ccp_emax_hm <- function(v_ref, p_ref) {
  # Euler-Mascheroni + Hotz-Miller inversion for logit
  v_ref - log(pmax(p_ref, .Machine$double.eps)) + 0.5772156649015329
}


#' Forward iteration of the Bellman equation given a fixed CCP matrix
#'
#' Evaluates the value function under the *policy* implied by `ccp` using the
#' identity (Aguirregabiria & Mira 2002, eq. 8):
#' \deqn{V(s;\,\tilde{P}) =
#'   \sum_a \tilde{P}(a|s)\,\bigl[u(s,a) - \log\tilde{P}(a|s)\bigr]
#'   + \gamma
#'   + \beta \sum_a \tilde{P}(a|s)\,\sum_{s'} P(s'|s,a)\,V(s';\,\tilde{P})}
#'
#' Solving for V gives a linear system V = c + beta * A %*% V, where
#' A[s,s'] = sum_a ccp[s,a] * P(a)[s,s']. Solved directly via solve() for
#' small S, iteratively otherwise.
#'
#' @param util  S × K numeric matrix.
#' @param P     ddcm_transitions object.
#' @param ccp   S × K CCP matrix (row-stochastic).
#' @param beta  Discount factor.
#' @param iterative Logical. When TRUE (default for S > 500), use VFI instead
#'   of a direct linear solve.
#' @param tol   Tolerance for the iterative solver. Default `1e-10`.
#' @param max_iter Max iterations for the iterative solver.
#'
#' @return Numeric vector of length S — the value function under policy `ccp`.
#'
#' @keywords internal
ccp_policy_value <- function(util, P, ccp, beta,
                              iterative = NULL,
                              tol       = 1e-10,
                              max_iter  = 5000L) {
  S <- nrow(util)
  K <- ncol(util)

  # Policy-weighted utility + entropy correction for logit shocks
  safe_log_ccp <- log(pmax(ccp, .Machine$double.eps))
  u_bar <- rowSums(ccp * (util - safe_log_ccp))   # length S

  # Policy-weighted transition: A[s,s'] = sum_a ccp[s,a] * P(a)[s,s']
  A <- Matrix::sparseMatrix(i = integer(0), j = integer(0),
                             x = numeric(0), dims = c(S, S))
  for (k in seq_len(K)) {
    A <- A + Matrix::Diagonal(x = ccp[, k]) %*% P[[k]]
  }

  if (is.null(iterative)) iterative <- (S > 500L)

  if (!iterative) {
    # Direct: V = (I - beta*A)^{-1} (u_bar + gamma)
    rhs <- u_bar + 0.5772156649015329
    mat <- Matrix::Diagonal(S) - beta * A
    V   <- as.numeric(Matrix::solve(mat, rhs))
  } else {
    # Iterative: V_{n+1} = u_bar + gamma + beta * A %*% V_n
    V     <- rep(0.0, S)
    delta <- Inf
    iter  <- 0L
    const <- u_bar + 0.5772156649015329
    while (iter < max_iter && delta >= tol) {
      V_new <- const + beta * as.numeric(A %*% V)
      delta <- max(abs(V_new - V))
      V     <- V_new
      iter  <- iter + 1L
    }
  }
  V
}


# ── Main estimator ────────────────────────────────────────────────────────────

#' Estimate a DDC model via the CCP / NPL algorithm
#'
#' @description
#' Implements the Nested Pseudo Likelihood (NPL) estimator of
#' Aguirregabiria & Mira (2002).  Starting from empirical CCP estimates
#' \eqn{\hat{P}^{(0)}(a \mid s)}, each NPL iteration:
#' \enumerate{
#'   \item Computes the value function \eqn{V(s;\hat{P}^{(r)})} via the
#'     policy-value linear system.
#'   \item Updates the CCP estimate by maximising the pseudo log-likelihood
#'     \eqn{\ell(\theta; \hat{P}^{(r)})} with respect to \eqn{\theta}.
#'   \item Sets \eqn{\hat{P}^{(r+1)}} to the logit CCP implied by the new
#'     \eqn{\hat{\theta}^{(r)}}.
#' }
#' Setting `npl_iter = 1` recovers the one-step CCP / Hotz-Miller estimator.
#'
#' @param dt           A `data.frame` or `data.table`.
#' @param P            A `ddcm_transitions` object.
#' @param util_fn      Function `(theta, S, K) -> matrix(S, K)`.
#' @param theta_init   Numeric vector of starting values.
#' @param beta         Discount factor.
#' @param state_var    State index column name. Default `"state_id"`.
#' @param action_var   Observed choice column name.
#' @param npl_iter     Number of NPL outer iterations. Default `1L`
#'   (one-step CCP / Hotz-Miller).
#' @param lower        Lower bounds for [stats::nlminb()].
#' @param upper        Upper bounds.
#' @param control      Control list for [stats::nlminb()].
#' @param policy_iterative Passed to [ccp_policy_value()].  `NULL` means
#'   auto (direct for S <= 500, iterative otherwise).
#' @param engine Character.  Compute engine: `"auto"` (default), `"cpp"`, or
#'   `"r"`.  When C++ is active, the pseudo log-likelihood extraction inside
#'   each NPL iteration delegates to `ddcm_loglik_cpp()` for a speed gain
#'   proportional to the number of observations.  The policy-value linear
#'   solve in [ccp_policy_value()] always uses the pure-R path via
#'   [Matrix::solve()].  See [bellman_operator()] for full details.
#' @param error_dist Character scalar or object from [make_error_dist()].
#'   Included for API consistency with [ddcm()] and [nfxp_solve()]. The CCP /
#'   Hotz-Miller estimator is only valid under Type I EV errors, so any value
#'   other than `"ev1"` triggers an informative error.
#' @param opts An optional [bellman_opts()] object providing defaults for
#'   `engine` and `error_dist`.  Explicit arguments take precedence.
#'
#' @return An S3 object of class `"ddcm_ccp"` with elements:
#' \describe{
#'   \item{`theta`}{Estimated parameter vector.}
#'   \item{`loglik`}{Pseudo log-likelihood at the last iteration.}
#'   \item{`V`}{Value function at convergence.}
#'   \item{`ccp`}{S × K CCP matrix.}
#'   \item{`ccp_init`}{Empirical CCP matrix used as starting point.}
#'   \item{`npl_iter`}{Number of NPL iterations actually performed.}
#'   \item{`optimizer`}{Raw [stats::nlminb()] output from the last iteration.}
#'   \item{`converged`}{Logical.}
#' }
#'
#' @seealso [nfxp_solve()], [bellman_operator()], [estimate_transitions()]
#' @export
ccp_solve <- function(dt,
                       P,
                       util_fn,
                       theta_init,
                       beta,
                       state_var         = "state_id",
                       action_var,
                       npl_iter          = 1L,
                       lower             = -Inf,
                       upper             =  Inf,
                       control           = list(),
                       policy_iterative  = NULL,
                       engine            = c("auto", "cpp", "r"),
                       error_dist        = "ev1",
                       opts              = NULL) {

  # opts provides defaults; explicit engine / error_dist take precedence
  if (!is.null(opts)) {
    if (!inherits(opts, "bellman_opts")) {
      stop_ddcm("`opts` must be a `bellman_opts` object from bellman_opts().")
    }
    if (missing(engine))     engine     <- opts$engine
    if (missing(error_dist)) error_dist <- opts$error_dist
  }

  dt <- check_data(dt, required = c(state_var, action_var))
  check_discount(beta)
  check_positive_integer(npl_iter, "npl_iter")

  # The CCP / NPL estimator uses the Hotz-Miller inversion, which is specific
  # to Type I EV (logit) errors.  For other error distributions, use NFXP.
  if (!identical(.error_dist_type(error_dist), "ev1")) {
    stop_ddcm(
      'The CCP estimator (Hotz-Miller / NPL) requires Type I EV (logit) ',
      'errors (error_dist = "ev1"). For probit or GEV errors, use ',
      'algorithm = "nfxp" instead.'
    )
  }

  if (!inherits(P, "ddcm_transitions")) {
    stop_ddcm("`P` must be a ddcm_transitions object.")
  }
  if (!is.function(util_fn)) {
    stop_ddcm("`util_fn` must be a function(theta, S, K) -> matrix(S, K).")
  }

  S             <- attr(P, "n_states")
  K             <- attr(P, "n_actions")
  action_levels <- attr(P, "action_levels")

  # Resolve engine once; all NPL iterations use the same path
  eng <- .resolve_engine(engine)

  obs_action_idx <- match(dt[[action_var]], action_levels)
  obs_state_idx  <- as.integer(dt[[state_var]])

  if (anyNA(obs_action_idx)) {
    stop_ddcm("Some observed actions are not present in the action levels of `P`.")
  }

  # ── Step 0: empirical CCP estimates ──────────────────────────────────────────
  # Smooth by adding a small constant (Laplace / add-0.5 smoothing)
  # to avoid log(0) issues in states observed only with one action.
  ccp_dt <- data.table::data.table(
    s = obs_state_idx,
    a = obs_action_idx
  )
  counts_sa <- ccp_dt[, .N, by = .(s, a)]
  counts_s  <- ccp_dt[, .N, by = .(s)]

  ccp_cur <- matrix(1.0 / K, nrow = S, ncol = K)  # uniform fallback
  for (kk in seq_len(K)) {
    for (ss in seq_len(S)) {
      n_sa <- counts_sa[s == ss & a == kk, N]
      n_s  <- counts_s[s == ss, N]
      if (length(n_s) > 0L && n_s > 0L) {
        n_sa <- if (length(n_sa) == 0L) 0L else n_sa
        ccp_cur[ss, kk] <- (n_sa + 0.5) / (n_s + 0.5 * K)
      }
    }
  }
  ccp_init <- ccp_cur

  # ── NPL iterations ────────────────────────────────────────────────────────────
  # Extract 'scale' from control if supplied; remove it so it is not forwarded
  # to nlminb's control list (nlminb takes scale as a top-level argument).
  user_scale     <- control$scale
  control$scale  <- NULL

  opt        <- NULL
  theta_cur  <- theta_init
  ll_cur     <- -Inf
  ccp_frozen <- ccp_init  # will track the CCP frozen in the last optimisation step

  for (r in seq_len(npl_iter)) {

    ccp_r      <- ccp_cur   # freeze for this iteration's pseudo-likelihood
    ccp_frozen <- ccp_r     # remember which CCP was frozen for SE computation

    # Pseudo negative log-likelihood: uses pre-computed policy value
    pnll <- function(theta) {
      util <- .base_util_from_fn(util_fn, theta, S, K)
      if (!is.matrix(util) || !identical(dim(util), c(S, K))) {
        stop_ddcm("util_fn() must return an S x K matrix (", S, " x ", K, ").")
      }

      V    <- ccp_policy_value(util, P, ccp_r, beta,
                                iterative = policy_iterative)
      EV   <- compute_ev(P, V)           # S x K
      v    <- util + beta * EV           # choice-specific values

      if (eng == "cpp") {
        return(-ddcm_loglik_cpp(v, obs_state_idx, obs_action_idx))
      }

      rm_v <- apply(v, 1L, max)
      ev_v <- exp(v - rm_v)
      ccp_new <- ev_v / rowSums(ev_v)    # S x K

      log_p <- log(pmax(ccp_new[cbind(obs_state_idx, obs_action_idx)],
                         .Machine$double.eps))
      -sum(log_p)
    }

    nlminb_scale <- if (!is.null(user_scale)) user_scale else
                      pmax(abs(theta_cur), 1e-4)

    opt <- stats::nlminb(
      start     = theta_cur,
      objective = pnll,
      scale     = nlminb_scale,
      lower     = lower,
      upper     = upper,
      control   = control
    )
    theta_cur <- opt$par
    ll_cur    <- -opt$objective

    # Update CCP for next NPL iteration
    util_cur <- util_fn(theta_cur, S, K)
    V_cur    <- ccp_policy_value(util_cur, P, ccp_r, beta,
                                  iterative = policy_iterative)
    EV_cur   <- compute_ev(P, V_cur)
    v_cur    <- util_cur + beta * EV_cur
    rm_cur   <- apply(v_cur, 1L, max)
    ev_cur   <- exp(v_cur - rm_cur)
    ccp_cur  <- ev_cur / rowSums(ev_cur)
  }

  if (!is.null(names(theta_init))) names(theta_cur) <- names(theta_init)

  # ── Post-fit Hessian and variance-covariance ─────────────────────────────────
  # Compute the Hessian of the pseudo-NLL (frozen at ccp_frozen) at theta_cur.
  # Storing both $hessian and $vcov lets callers use either:
  #   solve(fit$hessian)  ("Hessian → covariance" pattern), or
  #   vcov(fit)           (direct S3 dispatch).
  ccp_fix_final <- ccp_frozen
  pnll_final <- function(theta) {
    util <- tryCatch(.base_util_from_fn(util_fn, theta, S, K), error = function(e) NULL)
    if (is.null(util)) return(1e15)
    V <- tryCatch(
      ccp_policy_value(util, P, ccp_fix_final, beta, iterative = policy_iterative),
      error = function(e) NULL
    )
    if (is.null(V)) return(1e15)
    EV  <- compute_ev(P, V)
    v   <- util + beta * EV
    rm_v    <- apply(v, 1L, max)
    ev_v    <- exp(v - rm_v)
    ccp_new <- ev_v / rowSums(ev_v)
    log_p   <- log(pmax(ccp_new[cbind(obs_state_idx, obs_action_idx)],
                        .Machine$double.eps))
    -sum(log_p)
  }

  H_fit <- tryCatch(
    stats::optimHess(theta_cur, pnll_final),
    error = function(e) NULL
  )
  vcov_fit <- if (!is.null(H_fit)) {
    nms_par  <- names(theta_cur)
    .invert_hessian_robust(H_fit, par_names = nms_par)
  } else NULL
  if (!is.null(vcov_fit)) {
    nms_par <- names(theta_cur)
    if (!is.null(nms_par)) dimnames(H_fit)    <- list(nms_par, nms_par)
    if (!is.null(nms_par)) dimnames(vcov_fit) <- list(nms_par, nms_par)
  }

  structure(
    list(
      theta         = theta_cur,
      loglik        = ll_cur,
      V             = V_cur,
      ccp           = ccp_cur,
      ccp_init      = ccp_init,
      # Frozen CCP used in the last optimisation step — needed for SE computation
      # (the Hessian must be of the pseudo-NLL that was actually minimised).
      ccp_frozen    = ccp_frozen,
      hessian       = H_fit,      # Hessian of pnll at theta_cur (information matrix)
      vcov          = vcov_fit,   # solve(hessian) — direct covariance matrix
      npl_iter      = as.integer(npl_iter),
      optimizer     = opt,
      converged     = (opt$convergence == 0L),
      # Cache for vcov / summary
      .util_fn      = util_fn,
      .P            = P,
      .beta         = beta,
      .obs_s        = obs_state_idx,
      .obs_a        = obs_action_idx,
      .S            = S,
      .K            = K,
      .policy_iterative = policy_iterative,
      .n_obs        = nrow(dt)
    ),
    class = "ddcm_ccp"
  )
}


# ── S3 methods ────────────────────────────────────────────────────────────────

#' @export
print.ddcm_ccp <- function(x, ...) {
  cat("<ddcm_ccp>\n")
  cat(sprintf("  NPL iter    : %d\n", x$npl_iter))
  cat(sprintf("  Converged   : %s\n", x$converged))
  cat(sprintf("  Log-lik     : %.6f\n", x$loglik))
  cat(sprintf("  Parameters  : %s\n",
              paste(names(x$theta), sprintf("%.4f", x$theta),
                    sep = " = ", collapse = ",  ")))
  invisible(x)
}

#' @export
coef.ddcm_ccp <- function(object, ...) object$theta

#' @export
logLik.ddcm_ccp <- function(object, ...) {
  val <- object$loglik
  attr(val, "df") <- length(object$theta)
  class(val) <- "logLik"
  val
}


#' Variance-covariance matrix for a CCP / NPL estimator
#'
#' Returns the variance-covariance matrix of \eqn{\hat\theta}.  When the
#' object was fitted with the current version of the package, the Hessian of
#' the pseudo log-likelihood is pre-computed inside [ccp_solve()] and cached
#' as `$hessian`/`$vcov`; this method simply returns that cache.  For legacy
#' objects that lack the cache, the Hessian is recomputed via
#' [stats::optimHess()].
#'
#' @param object A `"ddcm_ccp"` object.
#' @param ...    Ignored.
#' @return Numeric matrix of dimension `p x p`, or a matrix of `NA` values
#'   when the Hessian is singular.
#' @importFrom stats optimHess
#' @export
vcov.ddcm_ccp <- function(object, ...) {
  np  <- length(object$theta)
  nms <- names(object$theta)
  if (is.null(nms)) nms <- paste0("theta[", seq_len(np), "]")

  na_mat <- function() {
    m <- matrix(NA_real_, np, np)
    dimnames(m) <- list(nms, nms)
    m
  }

  # -- Fast path: use the Hessian that was computed inside ccp_solve() --------
  if (!is.null(object$vcov)) {
    vc <- object$vcov
    if (is.null(dimnames(vc))) dimnames(vc) <- list(nms, nms)
    return(vc)
  }

  # -- Slow path: recompute for legacy objects (fitted before this version) ---
  if (is.null(object$.util_fn) || is.null(object$.P) ||
      is.null(object$.obs_s)   || is.null(object$.obs_a)) {
    warning(
      "[ddcm] vcov.ddcm_ccp(): this object was fitted with an older version ",
      "of ddcm that did not cache the data needed for SE computation. ",
      "Please re-fit the model."
    )
    return(na_mat())
  }

  util_fn   <- object$.util_fn
  P         <- object$.P
  beta      <- object$.beta
  obs_s     <- object$.obs_s
  obs_a     <- object$.obs_a
  S         <- object$.S
  K         <- object$.K
  poly_iter <- object$.policy_iterative
  ccp_fix   <- object$ccp_frozen %||% object$ccp_init

  pnll <- function(theta) {
    util <- tryCatch(
      .base_util_from_fn(util_fn, theta, S, K),
      error = function(e) NULL
    )
    if (is.null(util)) return(1e15)
    V  <- tryCatch(
      ccp_policy_value(util, P, ccp_fix, beta, iterative = poly_iter),
      error = function(e) NULL
    )
    if (is.null(V)) return(1e15)
    EV      <- compute_ev(P, V)
    v       <- util + beta * EV
    rm_v    <- apply(v, 1L, max)
    ev_v    <- exp(v - rm_v)
    ccp_new <- ev_v / rowSums(ev_v)
    log_p   <- log(pmax(ccp_new[cbind(obs_s, obs_a)], .Machine$double.eps))
    -sum(log_p)
  }

  H <- tryCatch(
    stats::optimHess(object$theta, pnll),
    error = function(e) {
      warning("[ddcm] vcov.ddcm_ccp(): Hessian computation failed: ",
              conditionMessage(e))
      NULL
    }
  )
  if (is.null(H)) return(na_mat())

  vc <- tryCatch(
    solve(H),
    error = function(e) {
      warning(
        "[ddcm] vcov.ddcm_ccp(): information matrix is singular; ",
        "standard errors unavailable."
      )
      NULL
    }
  )
  if (is.null(vc)) return(na_mat())

  dimnames(vc) <- list(nms, nms)
  vc
}


#' Summarise a CCP / NPL fitted model
#'
#' Prints a formatted coefficient table with estimates, standard errors,
#' z-statistics and p-values.  Standard errors are computed via
#' [vcov.ddcm_ccp()].
#'
#' @param object A `"ddcm_ccp"` object.
#' @param ...    Ignored.
#' @return An object of class `"summary.ddcm_ccp"` (invisibly).
#' @export
summary.ddcm_ccp <- function(object, ...) {
  np    <- length(object$theta)
  n_obs <- object$.n_obs %||% NA_integer_
  n_par <- np
  aic   <- -2 * object$loglik + 2 * n_par
  bic   <- if (!is.na(n_obs)) -2 * object$loglik + n_par * log(n_obs) else NA_real_

  vc <- suppressWarnings(
    tryCatch(stats::vcov(object), error = function(e) NULL)
  )

  theta <- object$theta
  nms   <- names(theta)
  if (is.null(nms)) nms <- paste0("theta[", seq_len(np), "]")

  coef_tbl <- data.frame(
    Estimate  = theta,
    row.names = nms,
    stringsAsFactors = FALSE
  )

  if (!is.null(vc) && !anyNA(diag(vc)) && all(diag(vc) >= 0)) {
    se <- sqrt(diag(vc))
    z  <- theta / se
    p  <- 2 * stats::pnorm(-abs(z))
    coef_tbl$`Std. Error` <- se
    coef_tbl$`z value`    <- z
    coef_tbl$`Pr(>|z|)`   <- p
  }

  out <- structure(
    list(
      coef_tbl  = coef_tbl,
      loglik    = object$loglik,
      n_par     = n_par,
      n_obs     = n_obs,
      aic       = aic,
      bic       = bic,
      npl_iter  = object$npl_iter,
      converged = object$converged,
      vcov      = vc
    ),
    class = "summary.ddcm_ccp"
  )
  print(out)
  invisible(out)
}

#' @importFrom stats printCoefmat
#' @export
print.summary.ddcm_ccp <- function(x, digits = 4L, ...) {
  cat("\nCCP / NPL DDC Model\n")
  cat(strrep("-", 44), "\n", sep = "")
  cat(sprintf("NPL iterations : %d\n", x$npl_iter))
  cat(sprintf("Converged      : %s\n", x$converged))
  cat(sprintf("Log-lik        : %.6f\n", x$loglik))
  cat(sprintf("AIC            : %.4f\n", x$aic))
  if (!is.na(x$bic)) cat(sprintf("BIC            : %.4f\n", x$bic))
  if (!is.na(x$n_obs)) cat(sprintf("N obs          : %d\n", x$n_obs))
  cat("\nCoefficients:\n")
  stats::printCoefmat(
    x$coef_tbl, digits = digits, signif.stars = TRUE,
    has.Pvalue = "Pr(>|z|)" %in% names(x$coef_tbl), ...
  )
  cat(strrep("-", 44), "\n", sep = "")
  invisible(x)
}
