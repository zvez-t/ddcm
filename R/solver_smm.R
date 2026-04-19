# SMM (Simulated Method of Moments) and GMM (Generalised Method of Moments)
# estimators for dynamic discrete choice models.
#
# References:
#   McFadden, D. (1989). A method of simulated moments for estimation of
#   discrete response models without numerical integration.
#   Econometrica, 57(5), 995-1026.
#
#   Pakes, A., & Pollard, D. (1989). Simulation and the asymptotics of
#   optimization estimators. Econometrica, 57(5), 1027-1057.
#
# Mathematical framework:
#
#   SMM objective:
#     theta_hat = argmin_theta  [m(theta) - m_hat]' W [m(theta) - m_hat]
#
#   where m_hat = empirical moment vector (joint state-action frequencies),
#         m(theta) = simulated moment vector at theta,
#         W = positive semi-definite weight matrix.
#
#   GMM: analytic model moments via ergodic CCP distribution (no simulation).
#
#   Optimal weight matrix: W = Omega^{-1} where Omega = Var(sqrt(n) * m_hat).
#   For i.i.d. observations with indicator moments:
#     Omega = diag(m_hat) - m_hat %*% t(m_hat)


# ── Internal helpers ──────────────────────────────────────────────────────────

# Fast vectorised multinomial row sampler.
# For each agent i (row i of the prob_cum matrix indexed by states[i]),
# draw one integer in 1..ncol(prob_cum) using the inverse-CDF trick.
# prob_cum: S x K matrix of CUMULATIVE probabilities (rows need not sum to 1
# exactly, but each row's last element should be >= 1).
# Returns integer vector of length n_agents.
.smm_draw_from_rows <- function(states, prob_cum) {
  u  <- stats::runif(length(states))
  # For each agent, count how many cumulative thresholds are < u => category
  rowSums(prob_cum[states, , drop = FALSE] < u) + 1L
}

# Simulate ergodic (state, action) moments by forward simulation.
# ccp      : S x K matrix of conditional choice probabilities.
# P        : ddcm_transitions object (list of K S x S transition matrices).
# S, K     : integers.
# n_agents : number of parallel simulation paths.
# n_periods: number of periods to record (after burn-in).
# burn_in  : number of initial periods discarded.
# seed     : random seed (integer).
# Returns a named numeric vector of length S * K.
.smm_forward_moments <- function(ccp, P, S, K,
                                  n_agents  = 200L,
                                  n_periods = 200L,
                                  burn_in   = 50L,
                                  seed      = 42L) {
  set.seed(seed)

  # Pre-build dense cumulative matrices for O(1) inverse-CDF sampling.
  # Each row of ccp_cum / P_cum is the cumulative probability vector.
  ccp_r <- ccp / rowSums(ccp)                       # normalise rows
  ccp_cum <- t(apply(ccp_r, 1L, cumsum))            # S x K cumulative

  P_dense <- lapply(P, function(Pk) {
    m  <- as.matrix(Pk)
    m  <- m / rowSums(m)                            # normalise rows
    t(apply(m, 1L, cumsum))                         # S x S cumulative
  })

  # Random starting states
  states <- sample.int(S, n_agents, replace = TRUE)

  # Burn-in: advance without recording
  for (t in seq_len(burn_in)) {
    acts <- .smm_draw_from_rows(states, ccp_cum)
    new_st <- integer(n_agents)
    for (k in seq_len(K)) {
      idx <- which(acts == k)
      if (length(idx) > 0L) {
        new_st[idx] <- .smm_draw_from_rows(states[idx], P_dense[[k]])
      }
    }
    states <- new_st
  }

  # Recording phase
  total <- n_agents * n_periods
  s_rec <- integer(total)
  a_rec <- integer(total)
  pos   <- 0L

  for (t in seq_len(n_periods)) {
    acts <- .smm_draw_from_rows(states, ccp_cum)

    s_rec[pos + seq_len(n_agents)] <- states
    a_rec[pos + seq_len(n_agents)] <- acts
    pos <- pos + n_agents

    new_st <- integer(n_agents)
    for (k in seq_len(K)) {
      idx <- which(acts == k)
      if (length(idx) > 0L) {
        new_st[idx] <- .smm_draw_from_rows(states[idx], P_dense[[k]])
      }
    }
    states <- new_st
  }

  # Joint (state, action) frequencies
  m  <- tabulate(s_rec + S * (a_rec - 1L), nbins = S * K) / total
  nm <- paste0("s", rep(seq_len(S), K), "_a", rep(seq_len(K), each = S))
  stats::setNames(m, nm)
}

# Compute the ergodic (stationary-distribution) model moments analytically.
# ccp : S x K CCP matrix.
# P   : ddcm_transitions object.
# Returns named numeric vector of length S * K (joint frequencies under π).
.gmm_ergodic_moments <- function(ccp, P, S, K) {
  # Aggregate transition matrix under the policy ccp:
  #   Q[s, s'] = sum_a CCP(a|s) * P_a(s, s')
  P_raw <- .as_dense_P(P)
  Q <- matrix(0.0, S, S)
  for (k in seq_len(K)) Q <- Q + ccp[, k] * P_raw[[k]]

  # Stationary distribution π satisfies π = Q' π, sum(π) = 1.
  # Solve (I - Q') π = 0 with normalization: replace last row of
  # (I - Q') with all-ones and set RHS = [0, ..., 0, 1].
  A      <- diag(S) - t(Q)
  A[S, ] <- 1.0
  b      <- c(rep(0.0, S - 1L), 1.0)

  pi_vec <- tryCatch(
    solve(A, b),
    error = function(e) rep(1.0 / S, S)
  )
  pi_vec <- pmax(pi_vec, 0.0)
  pi_vec <- pi_vec / sum(pi_vec)

  # Joint frequencies: m[s, a] = pi[s] * CCP(a|s)
  m_mat <- pi_vec * ccp          # S x K (row-wise scaling)
  m     <- as.vector(m_mat)      # column-major: s=1..S, then k=1..K
  nm    <- paste0("s", rep(seq_len(S), K), "_a", rep(seq_len(K), each = S))
  stats::setNames(m, nm)
}

# Weighted quadratic distance between two moment vectors.
.smm_objective <- function(m_model, m_hat, W) {
  d <- m_model - m_hat
  as.numeric(t(d) %*% W %*% d)
}


# ── Public helpers ────────────────────────────────────────────────────────────

#' Compute empirical moment conditions for SMM/GMM estimation
#'
#' Returns the vector of joint (state, action) frequencies from observed data:
#' the proportion of agent-period observations with state index \eqn{s} and
#' action index \eqn{a}.  The resulting \eqn{S \times K} vector forms the
#' empirical counterpart to the model moments minimised by [smm_solve()] and
#' [gmm_solve()].
#'
#' @param dt         A `data.table` (or `data.frame`) with at least the columns
#'   `state_var` and `action_var`.
#' @param P          A `ddcm_transitions` object (see [estimate_transitions()]).
#'   Used to infer `S`, `K`, and the ordered action levels.
#' @param state_var  Name of the integer state-id column (1-indexed).  Default
#'   `"state_id"`.
#' @param action_var Name of the observed action column.  Matched against
#'   `attr(P, "action_levels")`.
#'
#' @return A named numeric vector of length \eqn{S \times K} with names of
#'   the form `"s<i>_a<j>"`.
#'
#' @export
compute_moments <- function(dt, P, state_var = "state_id", action_var) {
  check_data(dt)
  S             <- attr(P, "n_states")
  K             <- attr(P, "n_actions")
  action_levels <- attr(P, "action_levels")

  s <- as.integer(dt[[state_var]])
  a <- match(as.character(dt[[action_var]]), as.character(action_levels))

  n  <- nrow(dt)
  m  <- tabulate(s + S * (a - 1L), nbins = S * K) / n
  nm <- paste0("s", rep(seq_len(S), K), "_a", rep(seq_len(K), each = S))
  stats::setNames(m, nm)
}


#' Newey-West HAC weight matrix for SMM/GMM
#'
#' Estimates the optimal \eqn{(SK \times SK)} weight matrix as the
#' pseudo-inverse of the heteroscedasticity-and-autocorrelation-consistent
#' (HAC) variance-covariance matrix of the empirical moment vector
#' \eqn{\hat{m}}.
#'
#' For independent observations the long-run variance reduces to
#' \eqn{\Omega = \text{diag}(\hat{m}) - \hat{m}\hat{m}'} (standard multinomial
#' variance).  A Newey-West correction (Bartlett kernel, bandwidth `bw`) is
#' applied for panel data when `time_var` is supplied.
#'
#' @param dt         A `data.table` of observations.
#' @param P          A `ddcm_transitions` object.
#' @param state_var  Name of the integer state-id column.  Default `"state_id"`.
#' @param action_var Name of the action column.
#' @param time_var   Optional character. Name of a period/time column for
#'   Newey-West autocorrelation correction.  `NULL` (default) uses the HC0
#'   (cross-sectional) estimator.
#' @param bw         Bandwidth for the Bartlett kernel (number of lags).
#'   Default `NULL` auto-selects as `floor(4 * (n/100)^(2/9))`.
#'
#' @return An \eqn{SK \times SK} positive semi-definite numeric matrix.
#'
#' @details
#' The returned matrix is the **weight matrix** \eqn{W = \hat\Omega^+}
#' (pseudoinverse), not the variance-covariance itself.  Pass it directly
#' to `weight_matrix` in [smm_solve()] or [gmm_solve()].
#'
#' @export
hac_weight <- function(dt, P, state_var = "state_id", action_var,
                        time_var = NULL, bw = NULL) {
  check_data(dt)
  S             <- attr(P, "n_states")
  K             <- attr(P, "n_actions")
  action_levels <- attr(P, "action_levels")
  M             <- S * K

  m_hat <- compute_moments(dt, P, state_var, action_var)

  n  <- nrow(dt)
  s  <- as.integer(dt[[state_var]])
  a  <- match(as.character(dt[[action_var]]), as.character(action_levels))
  idx <- s + S * (a - 1L)       # linear index, 1..M

  # Score matrix: n x M,  z_i = e_{idx_i} - m_hat  (zero-mean indicator)
  # Gamma_0 = (1/n) sum_i z_i z_i'  = (1/n) * (count_outer) - m_hat m_hat'
  # For indicator vectors: (1/n) * diag of counts = diag(m_hat)
  Gamma0 <- diag(m_hat) - tcrossprod(m_hat)

  if (!is.null(time_var)) {
    # Newey-West: add Bartlett-weighted autocovariance terms
    t_vec <- as.integer(dt[[time_var]])
    T_max <- max(t_vec)

    if (is.null(bw)) bw <- max(1L, floor(4.0 * (n / 100.0)^(2.0 / 9.0)))
    bw <- min(bw, T_max - 1L)

    for (l in seq_len(bw)) {
      # Gamma_l = (1/n) sum_{t: t-l exists} z_t z_{t-l}'
      wt  <- 1.0 - l / (bw + 1L)    # Bartlett weight
      # Build indices for periods t and t-l
      idx_l <- match(t_vec - l, t_vec)   # may have NAs
      keep  <- which(!is.na(idx_l))
      if (length(keep) == 0L) next

      # Sparse outer product: sum_i e_{idx[keep[i]]} e_{idx[idx_l[keep[i]]]}' / n
      row_k <- idx[keep]
      col_k <- idx[idx_l[keep]]
      Gl    <- matrix(0.0, M, M)
      for (i in seq_along(keep)) Gl[row_k[i], col_k[i]] <- Gl[row_k[i], col_k[i]] + 1.0
      Gl    <- Gl / n
      Gamma0 <- Gamma0 + wt * (Gl + t(Gl))
    }
  }

  # W = (Omega / n)^{+}   where Omega = Gamma0 (long-run variance of m_hat)
  # We want W such that the variance of the GMM estimator is (1/n)(J'WJ)^{-1}
  # Standard convention: W = Omega^{-1} (per-observation precision)
  # Use pseudoinverse for numerical stability when Omega is rank-deficient
  # (which it always is: m_hat sums to 1 so Omega has rank M-1)
  Omega <- Gamma0
  eig   <- eigen(Omega, symmetric = TRUE)
  tol   <- max(abs(eig$values)) * M * .Machine$double.eps * 1e3
  pos   <- eig$values > tol
  if (!any(pos)) {
    return(diag(M))    # degenerate: return identity
  }
  W <- eig$vectors[, pos, drop = FALSE] %*%
       diag(1.0 / eig$values[pos], sum(pos)) %*%
       t(eig$vectors[, pos, drop = FALSE])
  W
}


#' Update weight matrix using the efficient two-step GMM formula
#'
#' Given an initial SMM/GMM fit, computes the efficient weight matrix
#' \eqn{W^* = \hat\Omega^{-1}} where \eqn{\hat\Omega} is the variance of the
#' empirical moments, and returns it for use in a second-step re-estimation.
#'
#' @param dt         A `data.table` of observations.
#' @param P          A `ddcm_transitions` object.
#' @param state_var  Name of the integer state-id column.
#' @param action_var Name of the action column.
#' @param time_var   Optional period column for Newey-West correction.
#' @param bw         Bartlett bandwidth; `NULL` (default) = auto.
#'
#' @return An \eqn{SK \times SK} optimal weight matrix.
#'
#' @export
optimal_weight <- function(dt, P, state_var = "state_id", action_var,
                            time_var = NULL, bw = NULL) {
  hac_weight(dt, P, state_var, action_var, time_var = time_var, bw = bw)
}


# ── SMM solver ────────────────────────────────────────────────────────────────

#' Estimate a DDC model via Simulated Method of Moments (SMM)
#'
#' @description
#' Implements the **Simulated Method of Moments** (SMM) estimator for dynamic
#' discrete choice models (McFadden 1989, Pakes & Pollard 1989).
#'
#' At each candidate parameter vector \eqn{\theta} the solver:
#' \enumerate{
#'   \item Solves the Bellman equation to obtain the optimal CCP
#'         \eqn{P(a \mid s;\theta)}.
#'   \item Simulates \eqn{R} agent paths of length \eqn{T} from the ergodic
#'         distribution under those CCPs.
#'   \item Computes simulated moments \eqn{m(\theta)} (joint state-action
#'         frequencies from the simulated panel).
#'   \item Returns the weighted distance
#'         \eqn{[m(\theta) - \hat{m}]^\top W\, [m(\theta) - \hat{m}]}.
#' }
#'
#' The outer optimiser is [stats::optim()] with the L-BFGS-B method.
#'
#' @param dt          A `data.table` of observations.
#' @param P           A `ddcm_transitions` object.
#' @param util_fn     Utility function `function(theta, S, K)` returning an
#'   \eqn{S \times K} matrix.
#' @param theta_init  Numeric starting values.
#' @param beta        Discount factor.
#' @param state_var   Name of the state-id column (default `"state_id"`).
#' @param action_var  Name of the action column.
#' @param moments_fn  Optional function `function(dt, P)` returning a named
#'   numeric moment vector from a `data.table`.  Default `NULL` uses joint
#'   (state, action) frequencies via [compute_moments()].
#' @param n_sim_smm   Integer. Number of agents to simulate per candidate
#'   \eqn{\theta}.  Default `200L`.
#' @param weight_matrix  Optional \eqn{(SK \times SK)} positive semi-definite
#'   weight matrix.  Default `NULL` uses the identity matrix.  Use
#'   [hac_weight()] or [optimal_weight()] to obtain the efficient weight.
#' @param smm_seed    Integer random seed for the forward simulation.
#'   Default `42L`.
#' @param lower,upper Numeric. Parameter bounds passed to `optim()` (L-BFGS-B).
#'   Default `±Inf` (unconstrained).
#' @param control     Named list of control options for `optim()`.
#' @param opts A [bellman_opts()] object bundling all Bellman tuning parameters
#'   (tolerance, iterations, algorithm, engine, error distribution, etc.).
#'   See [bellman_opts()] for full documentation and defaults.
#' @param error_sep   Logical.  `FALSE` activates the non-separable Monte Carlo
#'   Bellman path.
#' @param n_sim_draws Positive integer.  Simulation draws used by the
#'   non-separable Bellman path.
#' @param shock_process Optional shock-process specification.
#' @param approx_vf Optional list produced by [check_approx_vf()] (or a raw
#'   spec that will be validated internally).  When non-`NULL`, the inner
#'   Bellman fixed-point loop inside each objective evaluation is replaced by
#'   [approx_bellman_iterate()] using the supplied approximator settings.
#'   `state_features` must also be supplied.  Not compatible with
#'   `algorithm = "mpec"`.  Default `NULL` (exact VFI).
#' @param state_features Data frame with one row per state giving the features
#'   used by the approximator.  Required when `approx_vf` is non-`NULL`.
#'   Default `NULL`.
#'
#' @return A `"ddcm_smm"` object — a list with elements:
#' \describe{
#'   \item{`theta`}{Estimated parameter vector.}
#'   \item{`loglik`}{`NA_real_` (SMM has no likelihood).}
#'   \item{`V`}{Value function vector at \eqn{\hat\theta}.}
#'   \item{`ccp`}{Conditional choice probability matrix at \eqn{\hat\theta}.}
#'   \item{`converged`}{Logical convergence flag.}
#'   \item{`obj_value`}{Minimised SMM objective value.}
#'   \item{`moments_hat`}{Empirical moment vector \eqn{\hat{m}}.}
#'   \item{`moments_model`}{Model moment vector \eqn{m(\hat\theta)}.}
#'   \item{`weight_matrix`}{Weight matrix \eqn{W} used.}
#'   \item{`optimizer`}{Raw `optim` output.}
#'   \item{`S`}{Number of states.}
#'   \item{`K`}{Number of actions.}
#'   \item{`n_sim_smm`}{Agents simulated per evaluation.}
#'   \item{`smm_seed`}{Random seed used.}
#' }
#'
#' @seealso [gmm_solve()], [compute_moments()], [hac_weight()], [ddcm()]
#'
#' @importFrom utils modifyList
#' @export
smm_solve <- function(dt,
                       P,
                       util_fn,
                       theta_init,
                       beta,
                       state_var    = "state_id",
                       action_var,
                       moments_fn   = NULL,
                       n_sim_smm    = 200L,
                       weight_matrix = NULL,
                       smm_seed     = 42L,
                       lower        = -Inf,
                       upper        =  Inf,
                       control      = list(),
                       opts         = bellman_opts(),
                       error_sep    = TRUE,
                       n_sim_draws  = 500L,
                       shock_process = NULL,
                       approx_vf    = NULL,
                       state_features = NULL) {
  # ── Validate inputs ──────────────────────────────────────────────────────────
  check_data(dt)
  check_discount(beta)
  if (!inherits(P, "ddcm_transitions")) {
    stop_ddcm("`P` must be a `ddcm_transitions` object from estimate_transitions().")
  }
  if (!is.function(util_fn)) {
    stop_ddcm("`util_fn` must be a function `function(theta, S, K)`.")
  }
  if (!is.numeric(theta_init) || length(theta_init) == 0L) {
    stop_ddcm("`theta_init` must be a non-empty numeric vector.")
  }

  S             <- attr(P, "n_states")
  K             <- attr(P, "n_actions")
  n_sim_smm     <- as.integer(n_sim_smm)
  smm_seed      <- as.integer(smm_seed)
  n_sim_draws   <- check_positive_integer(n_sim_draws, "n_sim_draws")

  # ── Auto-scale simulation budget ─────────────────────────────────────────────
  # Total draws = n_agents * n_periods = n_sim_smm^2.  The SMM objective is a
  # piecewise-constant step function of theta (fixed seed ⇒ same simulation
  # paths for small perturbations), so the finite-difference gradient used by
  # L-BFGS-B requires each call to have low enough simulation variance that the
  # *expected* change in m(theta) over the step ndeps dominates simulation noise.
  # Targeting ≥200 expected draws per cell (n_sim_smm^2 / (S*K) >= 200) gives
  # reliable gradients with the default ndeps=0.01 for typical DDC models.
  # Formula: n_sim_smm >= ceil(sqrt(200 * S * K)), with a hard floor of 200.
  n_sim_min <- max(200L, ceiling(sqrt(200.0 * S * K)))
  if (n_sim_smm < n_sim_min) {
    message(sprintf(
      "[smm_solve] n_sim_smm auto-scaled %d -> %d (targeting >=200 draws/cell for reliable FD gradients at S=%d, K=%d)",
      n_sim_smm, n_sim_min, S, K))
    n_sim_smm <- n_sim_min
  }

  # ── Empirical moments ────────────────────────────────────────────────────────
  if (is.null(moments_fn)) {
    m_hat <- compute_moments(dt, P, state_var, action_var)
  } else {
    m_hat <- moments_fn(dt, P)
  }

  L <- length(m_hat)

  # ── Weight matrix ────────────────────────────────────────────────────────────
  if (is.null(weight_matrix)) {
    W <- diag(L)
  } else {
    if (!is.matrix(weight_matrix) ||
        !all(dim(weight_matrix) == c(L, L))) {
      stop_ddcm(
        "`weight_matrix` must be a ", L, " x ", L, " numeric matrix.")
    }
    W <- weight_matrix
  }

  # ── Objective function ───────────────────────────────────────────────────────
  smm_obj <- function(theta) {
    # Solve Bellman at this theta
    util <- .base_util_from_fn(util_fn, theta, S, K)
    bel  <- if (!is.null(approx_vf) && !is.null(state_features)) {
      tryCatch(
        approx_bellman_iterate(util, P, beta,
                               approx_vf      = approx_vf,
                               state_features = state_features,
                               error_dist     = "ev1"),
        error = function(e) NULL
      )
    } else {
      tryCatch(
        bellman_operator(util, P, beta,
                         opts          = opts,
                         error_sep     = error_sep,
                         n_sim_draws   = n_sim_draws,
                         shock_process = shock_process,
                         util_fn       = util_fn,
                         theta         = theta),
        error = function(e) NULL
      )
    }
    if (is.null(bel)) return(.Machine$double.xmax / 2.0)

    # Simulate ergodic paths and compute model moments
    m_model <- .smm_forward_moments(
      ccp       = bel$ccp,
      P         = P,
      S         = S,
      K         = K,
      n_agents  = n_sim_smm,
      n_periods = n_sim_smm,
      burn_in   = 50L,
      seed      = smm_seed
    )

    .smm_objective(m_model, m_hat, W)
  }

  # ── Optimise ─────────────────────────────────────────────────────────────────
  # ndeps=0.01: the SMM objective is piecewise-constant in theta (fixed
  # simulation seed), so the default L-BFGS-B finite-difference step (1e-3)
  # is too small to cross simulation discontinuities and yields a zero or
  # wrongly-signed gradient.  A step of 0.01 is large enough to see the
  # expected change in m(theta) while remaining economically small.
  ctrl_default <- list(maxit = 1000L, factr = 1e7,
                       ndeps = rep(1e-2, length(theta_init)))
  ctrl_used    <- modifyList(ctrl_default, control)

  opt <- tryCatch(
    stats::optim(
      par     = theta_init,
      fn      = smm_obj,
      method  = "L-BFGS-B",
      lower   = lower,
      upper   = upper,
      control = ctrl_used
    ),
    error = function(e) {
      warning("[smm_solve] optim failed: ", conditionMessage(e))
      list(par = theta_init, value = NA_real_, convergence = 1L)
    }
  )

  theta_hat <- opt$par
  if (!is.null(names(theta_init))) names(theta_hat) <- names(theta_init)

  # ── Final Bellman solve at theta_hat ─────────────────────────────────────────
  util_hat <- .base_util_from_fn(util_fn, theta_hat, S, K)
  bel_hat  <- if (!is.null(approx_vf) && !is.null(state_features)) {
    approx_bellman_iterate(util_hat, P, beta,
                           approx_vf      = approx_vf,
                           state_features = state_features,
                           error_dist     = "ev1")
  } else {
    bellman_operator(util_hat, P, beta,
                     opts          = opts,
                     error_sep     = error_sep,
                     n_sim_draws   = n_sim_draws,
                     shock_process = shock_process,
                     util_fn       = util_fn,
                     theta         = theta_hat)
  }
  V_hat    <- bel_hat$V
  ccp_hat  <- bel_hat$ccp

  # ── Final model moments ──────────────────────────────────────────────────────
  m_model_hat <- .smm_forward_moments(
    ccp       = ccp_hat,
    P         = P,
    S         = S,
    K         = K,
    n_agents  = n_sim_smm,
    n_periods = n_sim_smm,
    burn_in   = 50L,
    seed      = smm_seed
  )

  converged <- isTRUE(opt$convergence == 0L)

  structure(
    list(
      theta          = theta_hat,
      loglik         = NA_real_,
      V              = V_hat,
      ccp            = ccp_hat,
      converged      = converged,
      obj_value      = opt$value,
      moments_hat    = m_hat,
      moments_model  = m_model_hat,
      weight_matrix  = W,
      optimizer      = opt,
      S              = S,
      K              = K,
      n_sim_smm      = n_sim_smm,
      smm_seed       = smm_seed
    ),
    class = "ddcm_smm"
  )
}


# ── GMM solver ────────────────────────────────────────────────────────────────

#' Estimate a DDC model via Generalised Method of Moments (GMM)
#'
#' @description
#' Implements the **Generalised Method of Moments** (GMM) estimator using
#' analytic moment conditions based on the ergodic conditional choice
#' probability distribution — no forward simulation is required.
#'
#' The moment conditions are:
#' \deqn{
#'   m(\theta) - \hat{m} = 0
#' }
#' where \eqn{m(\theta)} is the vector of joint (state, action) probabilities
#' under the ergodic distribution induced by the policy \eqn{P(a \mid s;\theta)}
#' (computed analytically from the stationary distribution), and
#' \eqn{\hat{m}} is the empirical counterpart from the data.
#'
#' @inheritParams smm_solve
#'
#' @return A `"ddcm_gmm"` object with the same slots as [smm_solve()], plus:
#' \describe{
#'   \item{`stationary_dist`}{Ergodic distribution \eqn{\pi} at
#'     \eqn{\hat\theta}.}
#' }
#'
#' @seealso [smm_solve()], [compute_moments()], [hac_weight()], [ddcm()]
#'
#' @importFrom utils modifyList
#' @export
gmm_solve <- function(dt,
                       P,
                       util_fn,
                       theta_init,
                       beta,
                       state_var    = "state_id",
                       action_var,
                       moments_fn   = NULL,
                       n_sim_smm    = 200L,         # unused; kept for API consistency
                       weight_matrix = NULL,
                       smm_seed     = 42L,          # unused; kept for API consistency
                       lower        = -Inf,
                       upper        =  Inf,
                       control      = list(),
                       opts         = bellman_opts(),
                       error_sep    = TRUE,
                       n_sim_draws  = 500L,
                       shock_process = NULL,
                       approx_vf    = NULL,
                       state_features = NULL) {
  # ── Validate inputs ──────────────────────────────────────────────────────────
  check_data(dt)
  check_discount(beta)
  if (!inherits(P, "ddcm_transitions")) {
    stop_ddcm("`P` must be a `ddcm_transitions` object from estimate_transitions().")
  }
  if (!is.function(util_fn)) {
    stop_ddcm("`util_fn` must be a function `function(theta, S, K)`.")
  }
  if (!is.numeric(theta_init) || length(theta_init) == 0L) {
    stop_ddcm("`theta_init` must be a non-empty numeric vector.")
  }

  S  <- attr(P, "n_states")
  K  <- attr(P, "n_actions")
  L  <- S * K
  n_sim_draws <- check_positive_integer(n_sim_draws, "n_sim_draws")

  # ── Empirical moments ────────────────────────────────────────────────────────
  if (is.null(moments_fn)) {
    m_hat <- compute_moments(dt, P, state_var, action_var)
  } else {
    m_hat <- moments_fn(dt, P)
  }

  # ── Weight matrix ────────────────────────────────────────────────────────────
  if (is.null(weight_matrix)) {
    # Default: restrict to the support of m_hat.  At large S the empirical
    # moment vector is sparse — many cells are never visited.  Including those
    # zero-data cells in the objective with unit weight drowns the gradient
    # signal from the well-identified cells.  We give weight 1 to cells where
    # m_hat > 0 and weight 0 elsewhere (equivalent to dropping unidentified
    # moment conditions), which is the standard "support-restricted GMM" fix.
    support <- m_hat > 0
    if (!any(support)) support <- rep(TRUE, L)   # fallback: all-zero m_hat
    W <- diag(as.numeric(support), nrow = L)
  } else {
    if (!is.matrix(weight_matrix) || !all(dim(weight_matrix) == c(L, L))) {
      stop_ddcm("`weight_matrix` must be a ", L, " x ", L, " numeric matrix.")
    }
    W <- weight_matrix
  }

  # ── Objective function ───────────────────────────────────────────────────────
  gmm_obj <- function(theta) {
    util <- .base_util_from_fn(util_fn, theta, S, K)
    bel  <- if (!is.null(approx_vf) && !is.null(state_features)) {
      tryCatch(
        approx_bellman_iterate(util, P, beta,
                               approx_vf      = approx_vf,
                               state_features = state_features,
                               error_dist     = "ev1"),
        error = function(e) NULL
      )
    } else {
      tryCatch(
        bellman_operator(util, P, beta,
                         opts          = opts,
                         error_sep     = error_sep,
                         n_sim_draws   = n_sim_draws,
                         shock_process = shock_process,
                         util_fn       = util_fn,
                         theta         = theta),
        error = function(e) NULL
      )
    }
    if (is.null(bel)) return(.Machine$double.xmax / 2.0)

    m_model <- .gmm_ergodic_moments(bel$ccp, P, S, K)
    .smm_objective(m_model, m_hat, W)
  }

  # ── Optimise ─────────────────────────────────────────────────────────────────
  # GMM ergodic moments are smooth (analytic linear solve), so the default
  # L-BFGS-B ndeps (1e-3) works fine.  No override needed.
  ctrl_default <- list(maxit = 1000L, factr = 1e7)
  ctrl_used    <- modifyList(ctrl_default, control)

  opt <- tryCatch(
    stats::optim(
      par     = theta_init,
      fn      = gmm_obj,
      method  = "L-BFGS-B",
      lower   = lower,
      upper   = upper,
      control = ctrl_used
    ),
    error = function(e) {
      warning("[gmm_solve] optim failed: ", conditionMessage(e))
      list(par = theta_init, value = NA_real_, convergence = 1L)
    }
  )

  theta_hat <- opt$par
  if (!is.null(names(theta_init))) names(theta_hat) <- names(theta_init)

  # ── Final Bellman solve and ergodic moments at theta_hat ─────────────────────
  util_hat <- .base_util_from_fn(util_fn, theta_hat, S, K)
  bel_hat  <- if (!is.null(approx_vf) && !is.null(state_features)) {
    approx_bellman_iterate(util_hat, P, beta,
                           approx_vf      = approx_vf,
                           state_features = state_features,
                           error_dist     = "ev1")
  } else {
    bellman_operator(util_hat, P, beta,
                     opts          = opts,
                     error_sep     = error_sep,
                     n_sim_draws   = n_sim_draws,
                     shock_process = shock_process,
                     util_fn       = util_fn,
                     theta         = theta_hat)
  }
  V_hat    <- bel_hat$V
  ccp_hat  <- bel_hat$ccp

  m_model_hat    <- .gmm_ergodic_moments(ccp_hat, P, S, K)
  # Recover stationary distribution: pi[s] = sum_a m_model[s, a]
  m_mat          <- matrix(m_model_hat, S, K)
  stationary_hat <- rowSums(m_mat)

  converged <- isTRUE(opt$convergence == 0L)

  structure(
    list(
      theta          = theta_hat,
      loglik         = NA_real_,
      V              = V_hat,
      ccp            = ccp_hat,
      converged      = converged,
      obj_value      = opt$value,
      moments_hat    = m_hat,
      moments_model  = m_model_hat,
      weight_matrix  = W,
      stationary_dist = stationary_hat,
      optimizer      = opt,
      S              = S,
      K              = K
    ),
    class = "ddcm_gmm"
  )
}


# ── S3 methods — ddcm_smm ─────────────────────────────────────────────────────

#' @export
print.ddcm_smm <- function(x, ...) {
  cat("<ddcm_smm>\n")
  cat(sprintf("  Converged        : %s\n",   x$converged))
  cat(sprintf("  SMM objective    : %.6g\n", x$obj_value))
  cat(sprintf("  Agents simulated : %d\n",   x$n_sim_smm))
  cat(sprintf("  optim status     : %d\n",   x$optimizer$convergence))
  cat(sprintf("  optim iterations : %d\n",   x$optimizer$counts["function"]))
  nms <- names(x$theta)
  if (is.null(nms)) nms <- paste0("theta[", seq_along(x$theta), "]")
  cat(sprintf("  Parameters       : %s\n",
              paste(nms, sprintf("%.4f", x$theta), sep = " = ", collapse = ",  ")))
  invisible(x)
}

#' @export
coef.ddcm_smm <- function(object, ...) object$theta

#' @export
logLik.ddcm_smm <- function(object, ...) {
  stop_ddcm(
    "SMM has no log-likelihood. ",
    "Use `object$obj_value` for the minimised SMM objective, or ",
    "`vcov()` for parameter uncertainty via the delta method.")
}


# ── S3 methods — ddcm_gmm ─────────────────────────────────────────────────────

#' @export
print.ddcm_gmm <- function(x, ...) {
  cat("<ddcm_gmm>\n")
  cat(sprintf("  Converged        : %s\n",   x$converged))
  cat(sprintf("  GMM objective    : %.6g\n", x$obj_value))
  cat(sprintf("  optim status     : %d\n",   x$optimizer$convergence))
  cat(sprintf("  optim iterations : %d\n",   x$optimizer$counts["function"]))
  nms <- names(x$theta)
  if (is.null(nms)) nms <- paste0("theta[", seq_along(x$theta), "]")
  cat(sprintf("  Parameters       : %s\n",
              paste(nms, sprintf("%.4f", x$theta), sep = " = ", collapse = ",  ")))
  invisible(x)
}

#' @export
coef.ddcm_gmm <- function(object, ...) object$theta

#' @export
logLik.ddcm_gmm <- function(object, ...) {
  stop_ddcm(
    "GMM has no log-likelihood. ",
    "Use `object$obj_value` for the minimised GMM objective, or ",
    "`vcov()` for parameter uncertainty via the delta method.")
}
