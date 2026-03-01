# Core Bellman operators — pure R, type I extreme-value (logit) errors.
#
# These functions are the mathematical heart of the package.  Both the NFXP
# and CCP solvers call them; the C++ acceleration layer (Phase 3) will drop in
# as a faster replacement with the same API.
#
# Notation (follows Rust 1987 / Aguirregabiria & Mira 2010):
#   S          — number of discrete states
#   K          — number of discrete actions
#   beta       — discount factor
#   u[s, a]    — per-period utility of choosing action a in state s
#   P[[a]]     — S x S sparse transition matrix  P(s' | s, a)
#   V[s]       — infinite-horizon expected value function
#   EV[s, a]   — E_s'[ V(s') | s, a ] = P[[a]] %*% V  (row = from-state)
#   emax[s]    — log-sum-exp over actions (the Emax / social surplus function)


# ── Helpers ───────────────────────────────────────────────────────────────────

#' Log-sum-exp across actions (the Emax / social surplus function)
#'
#' For Type I extreme-value (logit) errors the expected maximum utility
#' over actions, integrating out the private information shock, equals:
#' \deqn{\text{emax}(s) = \log \sum_{a=1}^{K} \exp\!\bigl(v(s,a)\bigr) + \gamma}
#' where \eqn{\gamma \approx 0.5772} is the Euler–Mascheroni constant and
#' \eqn{v(s,a) = u(s,a) + \beta \, E[V(s') \mid s, a]} is the choice-specific
#' value function.
#'
#' Numerical overflow is avoided by subtracting the row-wise maximum before
#' exponentiating (the log-sum-exp trick).
#'
#' @param v  Numeric matrix, S rows × K columns.  Choice-specific value
#'   functions \eqn{v(s,a)}.
#'
#' @return Numeric vector of length S.
#'
#' @keywords internal
emax_logsum <- function(v) {
  # v is S x K
  row_max <- apply(v, 1L, max)
  log(rowSums(exp(v - row_max))) + row_max + 0.5772156649015329
}


#' Compute choice-specific continuation values
#'
#' Computes the S x K matrix of expected continuation values
#' \eqn{EV(s,a) = \sum_{s'} P(s' \mid s, a)\, V(s')} for every state-action
#' pair by multiplying each sparse transition matrix against the current
#' value vector.
#'
#' @param P  A `ddcm_transitions` list of K sparse S x S matrices.
#' @param V  Numeric vector of length S.
#'
#' @return Numeric matrix with S rows and K columns.  Entry (s, a) equals
#'   the probability-weighted sum of V over next-period states under action a.
#'
#' @keywords internal
compute_ev <- function(P, V) {
  K  <- length(P)
  S  <- length(V)
  EV <- matrix(0.0, nrow = S, ncol = K)
  for (k in seq_len(K)) {
    EV[, k] <- as.numeric(P[[k]] %*% V)
  }
  EV
}


# ── Infinite Horizon: Value Function Iteration ────────────────────────────────

#' Bellman operator for the infinite-horizon DDC model
#'
#' @description
#' Iterates the Bellman equation
#' \deqn{V^{(n+1)}(s) =
#'   \text{emax}_a\!\bigl[u(s,a) + \beta\,E[V^{(n)}(s') \mid s, a]\bigr]}
#' until the sup-norm \eqn{\|V^{(n+1)} - V^{(n)}\|_\infty < \varepsilon}
#' or `max_iter` is reached.
#'
#' @param util    Numeric matrix, S rows × K columns.  Per-period utility
#'   \eqn{u(s, a)}.  The solver does **not** add any structural parameters;
#'   the caller must supply the evaluated utility matrix.
#' @param P       A `ddcm_transitions` list of K sparse S × S transition
#'   matrices produced by [estimate_transitions()].
#' @param beta    Numeric scalar in [0, 1).  Discount factor.
#' @param tol     Convergence tolerance on the sup-norm.  Defaults to `1e-10`.
#' @param max_iter Maximum number of Bellman iterations.  Defaults to `10000`.
#' @param V_init  Optional starting value vector of length S.  Defaults to
#'   zero.
#'
#' @return A named list:
#' \describe{
#'   \item{`V`}{Numeric vector of length S — converged value function.}
#'   \item{`EV`}{S × K matrix — expected continuation values.}
#'   \item{`ccp`}{S × K matrix — conditional choice probabilities
#'     \eqn{P(a \mid s)} under logit errors.}
#'   \item{`iter`}{Integer — number of iterations taken.}
#'   \item{`tol_achieved`}{Numeric — sup-norm at convergence.}
#'   \item{`converged`}{Logical — whether the tolerance was met.}
#' }
#'
#' @seealso [bellman_finite()], [nfxp_solve()], [ccp_solve()]
#' @export
bellman_operator <- function(util, P, beta,
                              tol      = 1e-10,
                              max_iter = 10000L,
                              V_init   = NULL) {

  S <- nrow(util)
  K <- ncol(util)

  check_discount(beta)
  if (!is.matrix(util) || !is.numeric(util)) {
    stop_ddcm("`util` must be a numeric matrix.")
  }
  if (!inherits(P, "ddcm_transitions") || attr(P, "n_states") != S) {
    stop_ddcm(
      "`P` must be a ddcm_transitions object whose n_states matches nrow(util)."
    )
  }
  if (length(P) != K) {
    stop_ddcm("`P` must have one matrix per action (ncol(util) = ", K, ").")
  }

  V <- if (is.null(V_init)) rep(0.0, S) else as.numeric(V_init)
  if (length(V) != S) stop_ddcm("`V_init` must have length S = ", S, ".")

  conv  <- FALSE
  delta <- Inf
  iter  <- 0L

  while (iter < max_iter) {
    iter  <- iter + 1L
    EV    <- compute_ev(P, V)          # S x K
    v_new <- util + beta * EV          # choice-specific value function
    V_new <- emax_logsum(v_new)        # S-vector: integrated emax
    delta <- max(abs(V_new - V))
    V     <- V_new

    if (delta < tol) {
      conv <- TRUE
      break
    }
  }

  if (!conv) {
    warning(
      "bellman_operator: did not converge after ", max_iter, " iterations. ",
      "Final sup-norm: ", signif(delta, 4), ". ",
      "Try increasing max_iter or tol."
    )
  }

  # Conditional choice probabilities: logit formula
  EV  <- compute_ev(P, V)
  v   <- util + beta * EV
  # Numerically stable softmax row-wise
  rm  <- apply(v, 1L, max)
  ev  <- exp(v - rm)
  ccp <- ev / rowSums(ev)   # S x K

  list(
    V            = V,
    EV           = EV,
    ccp          = ccp,
    iter         = iter,
    tol_achieved = delta,
    converged    = conv
  )
}


# ── Finite Horizon: Backward Induction ────────────────────────────────────────

#' Finite-horizon DDC solver via backward induction
#'
#' @description
#' Solves the T-period problem by iterating the Bellman equation backward from
#' a terminal value function:
#' \deqn{V_t(s) = \text{emax}_a\!\bigl[u_t(s,a) + \beta\,E[V_{t+1}(s') \mid s,a]\bigr],
#'       \quad t = T, T-1, \ldots, 1.}
#'
#' @param util  Either:
#'   * A single numeric matrix (S × K) if utilities are time-stationary.
#'   * A length-T list of S × K matrices for time-varying utilities
#'     `util[[t]]`.
#' @param P     A `ddcm_transitions` object (or a length-T list of them for
#'   time-varying transitions).
#' @param beta  Numeric scalar in [0, 1).  Discount factor.
#' @param T     Positive integer.  Number of periods.
#' @param V_terminal  Numeric vector of length S giving the terminal period
#'   value \eqn{V_{T+1}(s)}.  Defaults to zero (the most common assumption).
#'
#' @return A named list:
#' \describe{
#'   \item{`V`}{S × T numeric matrix.  Column t is \eqn{V_t(s)}.}
#'   \item{`ccp`}{Length-T list of S × K CCP matrices, one per period.}
#'   \item{`EV`}{Length-T list of S × K EV matrices, one per period.}
#' }
#'
#' @seealso [bellman_operator()], [nfxp_solve()]
#' @export
bellman_finite <- function(util, P, beta, T, V_terminal = NULL) {

  check_discount(beta)
  check_positive_integer(T, "T")
  T <- as.integer(T)

  # Normalise util to a list of T matrices
  if (is.matrix(util)) {
    util_list <- replicate(T, util, simplify = FALSE)
  } else if (is.list(util) && length(util) == T) {
    util_list <- util
  } else {
    stop_ddcm(
      "`util` must be an S x K matrix (time-stationary) or a length-T list ",
      "of S x K matrices."
    )
  }

  S <- nrow(util_list[[1L]])
  K <- ncol(util_list[[1L]])

  # Normalise P to a list of T transition objects
  if (inherits(P, "ddcm_transitions")) {
    P_list <- replicate(T, P, simplify = FALSE)
  } else if (is.list(P) && length(P) == T) {
    P_list <- P
  } else {
    stop_ddcm(
      "`P` must be a ddcm_transitions object or a length-T list of them."
    )
  }

  V_next <- if (is.null(V_terminal)) rep(0.0, S) else as.numeric(V_terminal)
  if (length(V_next) != S) {
    stop_ddcm("`V_terminal` must have length S = ", S, ".")
  }

  V_mat  <- matrix(0.0, nrow = S, ncol = T)
  ccp_list <- vector("list", T)
  EV_list  <- vector("list", T)

  # Backward pass: t = T, T-1, ..., 1
  for (t in rev(seq_len(T))) {
    EV   <- compute_ev(P_list[[t]], V_next)   # S x K
    v_t  <- util_list[[t]] + beta * EV        # choice-specific values
    V_t  <- emax_logsum(v_t)                  # S-vector

    # Logit CCPs for period t
    rm_t  <- apply(v_t, 1L, max)
    ev_t  <- exp(v_t - rm_t)
    ccp_t <- ev_t / rowSums(ev_t)

    V_mat[, t]   <- V_t
    ccp_list[[t]] <- ccp_t
    EV_list[[t]]  <- EV
    V_next       <- V_t
  }

  list(V = V_mat, ccp = ccp_list, EV = EV_list)
}
