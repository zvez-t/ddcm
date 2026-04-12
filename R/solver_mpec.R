# MPEC (Mathematical Programming with Equilibrium Constraints) estimator.
# Su & Judd (2012) "Constrained Optimization Approaches to Estimation of
# Structural Models", Econometrica 80(5), 2213–2230.
#
# MPEC treats the value function V as a free decision variable alongside the
# structural parameter vector theta, and enforces the Bellman equation as an
# equality constraint.  This moves convergence responsibility to the outer
# SLSQP solver (nloptr), so the inner Bellman loop is never run to full
# convergence during the optimisation — only the constraint residual is
# evaluated at each iteration.
#
# Joint optimisation:
#   max_{theta, V}  sum_{i,t} ell(theta, V)
#   s.t.  V(s) = T(V; theta)(s)  for all s          (Bellman constraints)
#
# where T is the log-sum-exp Bellman operator and ell is the logit CCP
# log-likelihood.
#
# Gradient strategy:
#   * Gradient of -ell w.r.t. V:  analytical (see mpec_loglik_grad_V_cpp).
#   * Gradient of -ell w.r.t. theta:  forward finite differences (p calls).
#   * Constraint Jacobian w.r.t. V:   analytical (I - beta * A_pi), O(S^2 K).
#   * Constraint Jacobian w.r.t. theta: forward finite differences (p calls).
#
# The C++ hot path (engine = "cpp") is used for the Bellman residual
# (mpec_bellman_residual_cpp) and the V gradient (mpec_loglik_grad_V_cpp).
# Both accept pre-converted dense matrices so the dgCMatrix parsing cost is
# paid exactly once before the nloptr call.


# ── Internal helpers ──────────────────────────────────────────────────────────

# Compute EV[s, a] = sum_{s'} P_a(s, s') V(s') for each action.
# Returns an S x K matrix.
.mpec_compute_ev <- function(V, P, S, K) {
  EV <- matrix(0.0, S, K)
  for (k in seq_len(K)) EV[, k] <- as.numeric(P[[k]] %*% V)
  EV
}

# Bellman residual: V - T(V; theta).  Uses C++ when available.
.mpec_bellman_residual <- function(V, util, P, P_dense, beta, S, K, eng) {
  if (eng == "cpp") {
    mpec_bellman_residual_cpp(V, util, P_dense, beta)
  } else {
    EV    <- .mpec_compute_ev(V, P, S, K)
    v     <- util + beta * EV
    v_max <- apply(v, 1L, max)
    emax  <- v_max + log(rowSums(exp(v - v_max))) + 0.5772156649015329
    V - emax
  }
}

# Softmax (row-wise) of an S x K matrix.
.mpec_softmax <- function(v) {
  v_max <- apply(v, 1L, max)
  e     <- exp(v - v_max)
  e / rowSums(e)
}

# Log-likelihood given S x K choice-specific value matrix v.
.mpec_loglik <- function(v, obs_state, obs_action, eng) {
  if (eng == "cpp") {
    ddcm_loglik_cpp(v, obs_state, obs_action)
  } else {
    v_max <- apply(v, 1L, max)
    lse   <- v_max + log(rowSums(exp(v - v_max)))
    sum(v[cbind(obs_state, obs_action)] - lse[obs_state])
  }
}


# ── Main estimator ────────────────────────────────────────────────────────────

#' Estimate a DDC model via MPEC (Su & Judd 2012)
#'
#' @description
#' Implements the **Mathematical Programming with Equilibrium Constraints**
#' (MPEC) estimator of Su & Judd (2012).  Instead of solving the Bellman
#' equation to full convergence inside every likelihood evaluation (as in
#' NFXP), MPEC treats the value function \eqn{V} as a free variable alongside
#' the structural parameter vector \eqn{\theta} and enforces the Bellman
#' equation as a set of equality constraints passed to an interior-point /
#' SLSQP solver:
#'
#' \deqn{
#'   \max_{\theta,\, V}\; \sum_{i,t} \ell_{it}(\theta, V) \qquad
#'   \text{s.t.}\quad
#'   V(s) = \log\sum_a \exp\!\bigl[u_a(s;\theta) + \beta\!\sum_{s'}
#'     P_a(s,s')\,V(s')\bigr] + \gamma \quad \forall s
#' }
#'
#' The outer solver is NLOPT's SLSQP algorithm ([nloptr::nloptr()]).
#'
#' @section Gradient strategy:
#' \describe{
#'   \item{Objective — \eqn{\nabla_V(-\ell)}}{Analytical:
#'     \eqn{\beta \sum_a P_a^\top \cdot \text{score}(\cdot, a)} where
#'     \eqn{\text{score}(s,a) = C(s,a) - N(s)\hat P(a|s)}.
#'     Computed by [mpec_loglik_grad_V_cpp()] (C++ path) or by pure R.}
#'   \item{Objective — \eqn{\nabla_\theta(-\ell)}}{Forward finite differences
#'     (\eqn{p} extra utility evaluations per call).}
#'   \item{Constraint Jacobian — \eqn{\partial c / \partial V}}{Analytical:
#'     \eqn{I - \beta A_\pi} where
#'     \eqn{A_\pi(s,s') = \sum_a \hat P(a|s)\,P_a(s,s')}.}
#'   \item{Constraint Jacobian — \eqn{\partial c / \partial \theta}}{Forward
#'     finite differences (\eqn{p} extra Bellman residual evaluations per
#'     call).}
#' }
#'
#' @param dt           A `data.frame` or `data.table` with `state_var` and
#'   `action_var` columns.
#' @param P            A `ddcm_transitions` object from [estimate_transitions()].
#' @param util_fn      A function `(theta, S, K) -> matrix(S, K)`.
#' @param theta_init   Numeric starting values.
#' @param beta         Discount factor; must satisfy \eqn{0 \le \beta < 1}.
#' @param state_var    State index column name.  Default `"state_id"`.
#' @param action_var   Observed choice column name.
#' @param lower,upper  Parameter bounds for \eqn{\theta}.  Default `±Inf`.
#' @param V_init       Optional numeric vector of length S.  Initial value
#'   function.  Default `NULL` — warm-starts from a Bellman solution at
#'   `theta_init`.
#' @param mpec_tol     SLSQP convergence tolerance (`xtol_rel`).
#'   Default `1e-6`.
#' @param mpec_iter    Maximum SLSQP iterations (`maxeval`).  Default `2000L`.
#' @param constraint_tol Tolerance for the final Bellman-constraint check:
#'   `max|V - T(V; theta)| < constraint_tol`.  Default `1e-6`.
#' @param engine       Compute engine: `"auto"` (default), `"cpp"`, or `"r"`.
#'   When C++ is available the Bellman residual and V gradient are computed
#'   by [mpec_bellman_residual_cpp()] and [mpec_loglik_grad_V_cpp()].
#' @param grad_h       Forward finite-difference step for \eqn{\theta}
#'   gradients.  Default `1e-6`.
#' @param opts An optional [bellman_opts()] object providing a default for
#'   `engine`.  The explicit `engine` argument takes precedence.
#'
#' @return An S3 object of class `"ddcm_mpec"` with elements:
#' \describe{
#'   \item{`theta`}{Named numeric vector of estimated parameters.}
#'   \item{`loglik`}{Log-likelihood at the MPEC optimum.}
#'   \item{`V`}{Value function at the solution (length S).}
#'   \item{`ccp`}{S × K matrix of conditional choice probabilities.}
#'   \item{`constraint_norm`}{`max |V - T(V; theta)|` at the solution.}
#'   \item{`optimizer`}{Raw [nloptr::nloptr()] output list.}
#'   \item{`converged`}{Logical — SLSQP converged AND constraint satisfied.}
#' }
#'
#' @references
#' Su, C.-L., & Judd, K. L. (2012). Constrained optimization approaches to
#' estimation of structural models. *Econometrica*, 80(5), 2213–2230.
#'
#' @seealso [nfxp_solve()], [ccp_solve()], [bellman_operator()]
#' @export
mpec_solve <- function(dt,
                       P,
                       util_fn,
                       theta_init,
                       beta,
                       state_var       = "state_id",
                       action_var,
                       lower           = -Inf,
                       upper           =  Inf,
                       V_init          = NULL,
                       mpec_tol        = 1e-6,
                       mpec_iter       = 2000L,
                       constraint_tol  = 1e-6,
                       engine          = c("auto", "cpp", "r"),
                       grad_h          = 1e-6,
                       opts            = NULL) {

  # opts provides engine default; explicit engine takes precedence
  if (!is.null(opts)) {
    if (!inherits(opts, "bellman_opts")) {
      stop_ddcm("`opts` must be a `bellman_opts` object from bellman_opts().")
    }
    if (missing(engine)) engine <- opts$engine
  }

  # ── Dependency check ─────────────────────────────────────────────────────────
  if (!requireNamespace("nloptr", quietly = TRUE)) {
    stop_ddcm(
      'The nloptr package is required for algorithm = "mpec". ',
      'Install it with: install.packages("nloptr").'
    )
  }

  # ── Input validation ─────────────────────────────────────────────────────────
  dt <- check_data(dt, required = c(state_var, action_var))
  check_discount(beta)

  if (!inherits(P, "ddcm_transitions")) {
    stop_ddcm("`P` must be a ddcm_transitions object from estimate_transitions().")
  }
  if (!is.function(util_fn)) {
    stop_ddcm("`util_fn` must be a function(theta, S, K) -> matrix(S, K).")
  }
  if (!is.numeric(theta_init) || length(theta_init) < 1L) {
    stop_ddcm("`theta_init` must be a non-empty numeric vector.")
  }

  S             <- attr(P, "n_states")
  K             <- attr(P, "n_actions")
  action_levels <- attr(P, "action_levels")
  p             <- length(theta_init)
  eng           <- .resolve_engine(engine)

  # Observed (state, action) index vectors (1-based, aligned with P)
  obs_action <- match(dt[[action_var]], action_levels)
  obs_state  <- as.integer(dt[[state_var]])
  if (anyNA(obs_action)) {
    stop_ddcm(
      "Some observed actions in `action_var` are not present in `P`. ",
      "Ensure `P` was estimated on the same data."
    )
  }

  # ── Pre-convert transition matrices to dense once ─────────────────────────────
  # MPEC is designed for moderate S (≤ ~200) where dense matrices are cheap.
  # Converting from dgCMatrix once here avoids repeated S4 slot parsing inside
  # the nloptr callback loop.
  P_dense <- lapply(unclass(P), function(m) as.matrix(m))

  # ── Warm-start V ─────────────────────────────────────────────────────────────
  if (is.null(V_init)) {
    util0  <- util_fn(theta_init, S, K)
    bel0   <- bellman_operator(util0, P, beta = beta, engine = engine)
    V_init <- bel0$V
  }

  # ── Joint variable: x = c(theta[1:p], V[(p+1):(p+S)]) ────────────────────────
  x0         <- c(theta_init, V_init)
  # Recycle scalar bounds to length p before extending with V bounds.
  lower_p    <- if (length(lower) == 1L) rep(lower, p) else lower
  upper_p    <- if (length(upper) == 1L) rep(upper, p) else upper
  lower_full <- c(lower_p, rep(-Inf, S))
  upper_full <- c(upper_p, rep( Inf, S))

  # ── Pre-compute observation count tables (fixed across all evaluations) ──────
  # obs_count[s, a] = # observations with state s and action a.
  # n_state[s]      = # observations in state s.
  obs_count <- matrix(0.0, S, K)
  for (i in seq_along(obs_state)) {
    obs_count[obs_state[i], obs_action[i]] <-
      obs_count[obs_state[i], obs_action[i]] + 1.0
  }
  n_state <- rowSums(obs_count)   # length S

  # ── Objective: -ell(theta, V)  with analytical V gradient ───────────────────
  eval_f <- function(x) {
    theta <- x[seq_len(p)]
    V     <- x[p + seq_len(S)]

    util <- .base_util_from_fn(util_fn, theta, S, K)
    EV   <- .mpec_compute_ev(V, P, S, K)
    v    <- util + beta * EV          # S x K choice-specific values

    ll   <- .mpec_loglik(v, obs_state, obs_action, eng)

    # ── Gradient w.r.t. V: analytical ────────────────────────────────────────
    if (eng == "cpp") {
      grad_V_ll <- mpec_loglik_grad_V_cpp(v, P_dense, obs_state, obs_action, beta)
    } else {
      ccp       <- .mpec_softmax(v)
      score     <- obs_count - n_state * ccp   # S x K
      grad_V_ll <- numeric(S)
      for (k in seq_len(K)) {
        grad_V_ll <- grad_V_ll + beta * as.numeric(crossprod(P[[k]], score[, k]))
      }
    }

    # ── Gradient w.r.t. theta: forward finite differences ────────────────────
    # Re-use EV (depends only on V, not theta) to save K sparse mat-vec products
    # per FD step.
    grad_theta_ll <- numeric(p)
    for (j in seq_len(p)) {
      theta_h       <- theta; theta_h[j] <- theta_h[j] + grad_h
      util_h        <- util_fn(theta_h, S, K)
      v_h           <- util_h + beta * EV
      ll_h          <- .mpec_loglik(v_h, obs_state, obs_action, eng)
      # d(-ell)/d theta_j  ≈  ((-ll_h) - (-ll)) / h = (ll - ll_h) / h
      grad_theta_ll[j] <- (ll - ll_h) / grad_h
    }

    list(
      objective = -ll,
      gradient  = c(grad_theta_ll, -grad_V_ll)
    )
  }

  # ── Equality constraints: Bellman residual c(x) = V - T(V; theta) ────────────
  eval_g_eq <- function(x) {
    theta <- x[seq_len(p)]
    V     <- x[p + seq_len(S)]

    util  <- .base_util_from_fn(util_fn, theta, S, K)
    resid <- .mpec_bellman_residual(V, util, P, P_dense, beta, S, K, eng)

    # ── Jacobian w.r.t. V: analytical (I - beta * A_pi) ─────────────────────
    EV    <- .mpec_compute_ev(V, P, S, K)
    v     <- util + beta * EV
    ccp   <- .mpec_softmax(v)   # S x K

    # A_pi[s, s'] = sum_a CCP(a|s) * P_a(s, s')
    # = sum_a diag(ccp[,a]) %*% P_a  (element-wise row-scaling then add)
    A_pi <- matrix(0.0, S, S)
    for (k in seq_len(K)) A_pi <- A_pi + ccp[, k] * as.matrix(P[[k]])
    J_V <- diag(S) - beta * A_pi   # S x S

    # ── Jacobian w.r.t. theta: forward finite differences ────────────────────
    # Re-use current EV (V is fixed here, only util changes with theta).
    J_theta <- matrix(0.0, S, p)
    for (j in seq_len(p)) {
      theta_h   <- theta; theta_h[j] <- theta_h[j] + grad_h
      util_h    <- util_fn(theta_h, S, K)
      resid_h   <- .mpec_bellman_residual(V, util_h, P, P_dense, beta, S, K, eng)
      J_theta[, j] <- (resid_h - resid) / grad_h
    }

    # Full Jacobian: S x (p + S)
    list(constraints = resid, jacobian = cbind(J_theta, J_V))
  }

  # ── Call nloptr SLSQP ─────────────────────────────────────────────────────────
  opt <- nloptr::nloptr(
    x0        = x0,
    eval_f    = eval_f,
    eval_g_eq = eval_g_eq,
    lb        = lower_full,
    ub        = upper_full,
    opts      = list(
      algorithm   = "NLOPT_LD_SLSQP",
      xtol_rel    = mpec_tol,
      maxeval     = as.integer(mpec_iter),
      print_level = 0L
    )
  )

  # ── Extract solution ──────────────────────────────────────────────────────────
  theta_hat <- opt$solution[seq_len(p)]
  V_hat     <- opt$solution[p + seq_len(S)]
  if (!is.null(names(theta_init))) names(theta_hat) <- names(theta_init)

  # Compute CCP and loglik at the solution
  util_hat <- .base_util_from_fn(util_fn, theta_hat, S, K)
  EV_hat   <- .mpec_compute_ev(V_hat, P, S, K)
  v_hat    <- util_hat + beta * EV_hat
  ccp_hat  <- .mpec_softmax(v_hat)
  ll_hat   <- .mpec_loglik(v_hat, obs_state, obs_action, eng)

  # Final constraint norm
  resid_hat       <- .mpec_bellman_residual(V_hat, util_hat, P, P_dense, beta, S, K, eng)
  constraint_norm <- max(abs(resid_hat))

  # Converged if SLSQP exited cleanly (status 1-4) AND constraint is satisfied
  converged <- (opt$status %in% c(1L, 2L, 3L, 4L)) &&
               (constraint_norm < constraint_tol)

  structure(
    list(
      theta           = theta_hat,
      loglik          = ll_hat,
      V               = V_hat,
      ccp             = ccp_hat,
      constraint_norm = constraint_norm,
      optimizer       = opt,
      converged       = converged
    ),
    class = "ddcm_mpec"
  )
}


# ── S3 methods ────────────────────────────────────────────────────────────────

#' @export
print.ddcm_mpec <- function(x, ...) {
  cat("<ddcm_mpec>\n")
  cat(sprintf("  Converged        : %s\n",   x$converged))
  cat(sprintf("  Log-lik          : %.6f\n", x$loglik))
  cat(sprintf("  Constraint norm  : %.2e\n", x$constraint_norm))
  cat(sprintf("  SLSQP status     : %d\n",   x$optimizer$status))
  cat(sprintf("  SLSQP iterations : %d\n",   x$optimizer$iterations))
  cat(sprintf("  Parameters       : %s\n",
              paste(names(x$theta), sprintf("%.4f", x$theta),
                    sep = " = ", collapse = ",  ")))
  invisible(x)
}

#' @export
coef.ddcm_mpec <- function(object, ...) object$theta

#' @export
logLik.ddcm_mpec <- function(object, ...) {
  val <- object$loglik
  attr(val, "df") <- length(object$theta)
  class(val) <- "logLik"
  val
}
