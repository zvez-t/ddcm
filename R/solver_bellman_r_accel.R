# ── Howard's policy-function iteration (pure-R) ───────────────────────────────

#' Howard's policy-function iteration for the infinite-horizon DDC model
#'
#' Internal implementation called by [bellman_operator()] when
#' `inner_algo = "howard"`.  Alternates between:
#' 1. **Policy evaluation** — exact linear solve
#'    \eqn{(I - \beta P_\pi) V = u_\pi} via [Matrix::solve()].
#' 2. **Policy improvement** — CCP update from the new V via softmax.
#'
#' Converges in far fewer iterations than plain VFI on well-behaved problems
#' because the linear solve gives the *exact* value of the current policy in
#' one step (rather than iterating it to convergence).
#'
#' @param util,P,beta,tol,max_iter Same as [bellman_operator()].
#' @param V_init Starting value vector of length S.
#'
#' @return Same named list as [bellman_operator()].
#' @noRd
.bellman_howard_r <- function(util, P, beta, tol, max_iter, V_init,
                              error_dist = "ev1") {
  # Howard's method uses the EV1 entropy correction; non-EV1 falls back to VFI.
  if (!identical(.error_dist_type(error_dist), "ev1")) {
    return(bellman_operator(util, P, beta, tol, max_iter, V_init,
                            inner_algo = "vfi", engine = "r",
                            error_dist = error_dist))
  }
  S <- nrow(util)
  K <- ncol(util)

  V     <- as.numeric(V_init)
  delta <- Inf
  iter  <- 0L
  conv  <- FALSE

  while (iter < max_iter) {
    iter <- iter + 1L

    # ── Step 1: stochastic policy (CCP) from current V ──────────────────────
    EV  <- compute_ev(P, V)
    v   <- util + beta * EV
    ccp <- .softmax_rows(v)              # S x K  (current policy)

    # ── Step 2: policy evaluation — solve (I - beta P_pi) V = u_pi ──────────
    # Policy-weighted utility with logit entropy correction:
    #   u_pi(s) = Σ_a ccp(s,a) [u(s,a) - log ccp(s,a)] + γ
    safe_log <- .safe_log(ccp)
    u_pi <- rowSums(ccp * (util - safe_log)) + 0.5772156649015329

    # Policy-weighted transition: A[s,s'] = Σ_a ccp[s,a] P_a[s,s']
    A <- Matrix::sparseMatrix(i = integer(0), j = integer(0),
                               x = numeric(0), dims = c(S, S))
    for (k in seq_len(K)) {
      A <- A + Matrix::Diagonal(x = ccp[, k]) %*% P[[k]]
    }

    # Direct linear solve for S ≤ 500; iterative otherwise
    if (S <= 500L) {
      lhs   <- Matrix::Diagonal(S) - beta * A
      V_new <- as.numeric(Matrix::solve(lhs, u_pi))
    } else {
      V_new <- .howard_cg(A, u_pi, beta, V, tol = tol * 0.01)
    }

    delta <- max(abs(V_new - V))
    V     <- V_new

    if (delta < tol) {
      conv <- TRUE
      break
    }
  }

  if (!conv) {
    warning(
      "bellman_operator (Howard): did not converge after ", max_iter,
      " iterations. Final sup-norm: ", signif(delta, 4), ". ",
      "Try increasing max_iter or tol."
    )
  }

  # Final EV and CCP at the converged V
  EV  <- compute_ev(P, V)
  v   <- util + beta * EV
  ccp <- .softmax_rows(v)

  list(V = V, EV = EV, ccp = ccp, iter = iter, tol_achieved = delta,
       converged = conv)
}
# ── Pure-R VFI reference (usedly and in test-rcpp.R) ────────────────

#' Pure-R Bellman VFI — reference implementation
#'
#' Thin wrapper around the pure-R VFI body so `test-rcpp.R` can invoke it
#' explicitly by name without having to set `engine = "r"` on every call.
#' This avoids any risk of accidentally routing to the C++ path during
#' numerical-equivalence tests.
#'
#' @noRd
bellman_iterate_r_ref <- function(util, P, beta, tol, max_iter, V_init,
                                  error_dist = "ev1") {
  V     <- as.numeric(V_init)
  conv  <- FALSE
  delta <- Inf
  iter  <- 0L

  while (iter < max_iter) {
    iter  <- iter + 1L
    EV    <- compute_ev(P, V)
    v_new <- util + beta * EV
    V_new <- emax_fn(v_new, error_dist)
    delta <- max(abs(V_new - V))
    V     <- V_new
    if (delta < tol) { conv <- TRUE; break }
  }

  EV  <- compute_ev(P, V)
  v   <- util + beta * EV
  ccp <- ccp_fn(v, error_dist)

  list(V = V, EV = EV, ccp = ccp, iter = iter,
       tol_achieved = delta, converged = conv)
}

# Sparse-system iterative solver used by .bellman_howard_r() for large S.
# Solves (I - beta * A) V = rhs via Gauss-Seidel-style fixed-point iteration.
.howard_cg <- function(A, rhs, beta, V_init, tol = 1e-12, max_iter = 5000L) {
  V     <- V_init
  delta <- Inf
  iter  <- 0L
  while (iter < max_iter && delta >= tol) {
    V_new <- rhs + beta * as.numeric(A %*% V)
    delta <- max(abs(V_new - V))
    V     <- V_new
    iter  <- iter + 1L
  }
  V
}


# ── Phase 4: Acceleration methods for the Bellman contraction (pure R) ────────
#
# All functions share the same API as bellman_operator() but implement different
# acceleration strategies for the contraction mapping.  Each returns the same
# named list: V, EV, ccp, iter, tol_achieved, converged.
#
# Internal helper: one Bellman contraction step T(V) → V_new
.bellman_step_r <- function(util, P, beta, V, error_dist = "ev1") {
  EV <- compute_ev(P, V)
  v  <- util + beta * EV
  emax_fn(v, error_dist)   # length-S vector
}

# Internal helper: final EV/CCP from converged V
.bellman_finalize_r <- function(util, P, beta, V, iter, delta, converged,
                                error_dist = "ev1") {
  EV  <- compute_ev(P, V)
  v   <- util + beta * EV
  ccp <- ccp_fn(v, error_dist)   # S x K
  list(V = V, EV = EV, ccp = ccp, iter = iter,
       tol_achieved = delta, converged = converged)
}


# ── 1. Aitken Δ² pure-R ──────────────────────────────────────────────────────

#' Aitken Δ² component-wise accelerated VFI (pure R)
#'
#' After every two Bellman steps produces V1 = T(V) and V2 = T(V1), applies
#' the Aitken Δ² extrapolation component-wise:
#' \eqn{V_{\text{acc}}[s] = V[s] - (V_1[s]-V[s])^2 / (V_2[s]-2V_1[s]+V[s])}
#' with a safeguard against near-zero denominators.
#'
#' @inheritParams bellman_operator
#' @return Same named list as [bellman_operator()].
#' @noRd
bellman_aitken_r <- function(util, P, beta,
                              tol        = 1e-10,
                              max_iter   = 10000L,
                              V_init     = NULL,
                              error_dist = "ev1") {
  S     <- nrow(util)
  V     <- if (is.null(V_init)) rep(0.0, S) else as.numeric(V_init)
  delta <- Inf
  iter  <- 0L
  conv  <- FALSE
  eps   <- .Machine$double.eps * 1e4

  while (iter < max_iter) {
    V1 <- .bellman_step_r(util, P, beta, V, error_dist); iter <- iter + 1L
    if (iter >= max_iter) { delta <- max(abs(V1 - V)); V <- V1; break }
    V2 <- .bellman_step_r(util, P, beta, V1, error_dist); iter <- iter + 1L
    dV  <- V1 - V
    d2V <- V2 - 2.0 * V1 + V
    V_acc       <- ifelse(abs(d2V) < eps, V2, V - dV^2 / d2V)
    # Monotone safeguard: test whether V_acc makes progress relative to V2
    if (iter < max_iter) {
      V_test     <- .bellman_step_r(util, P, beta, V_acc, error_dist); iter <- iter + 1L
      delta_test <- max(abs(V_test - V_acc))
      delta_base <- max(abs(V2 - V1))
      if (delta_test <= delta_base) {
        delta <- max(abs(V_acc - V)); V <- V_acc
      } else {
        delta <- delta_base; V <- V2
      }
    } else {
      delta <- max(abs(V_acc - V)); V <- V_acc
    }
    if (delta < tol) { conv <- TRUE; break }
  }
  if (!conv) warning("bellman_aitken_r: did not converge after ", max_iter,
                     " iterations. Final sup-norm: ", signif(delta, 4))
  .bellman_finalize_r(util, P, beta, V, iter, delta, conv, error_dist)
}


# ── 2. Steffensen pure-R ─────────────────────────────────────────────────────

#' Steffensen fixed-point accelerated VFI (pure R)
#'
#' Applies Steffensen's method (Aitken applied to the fixed-point residual
#' \eqn{g(V) = T(V) - V}) for superlinear convergence near the fixed point.
#'
#' @inheritParams bellman_operator
#' @return Same named list as [bellman_operator()].
#' @noRd
bellman_steffensen_r <- function(util, P, beta,
                                  tol        = 1e-10,
                                  max_iter   = 10000L,
                                  V_init     = NULL,
                                  error_dist = "ev1") {
  S     <- nrow(util)
  V     <- if (is.null(V_init)) rep(0.0, S) else as.numeric(V_init)
  delta <- Inf
  iter  <- 0L
  conv  <- FALSE
  eps   <- .Machine$double.eps * 1e4

  while (iter < max_iter) {
    V1 <- .bellman_step_r(util, P, beta, V, error_dist); iter <- iter + 1L
    if (iter >= max_iter) { delta <- max(abs(V1 - V)); V <- V1; break }
    V2 <- .bellman_step_r(util, P, beta, V1, error_dist); iter <- iter + 1L
    gV  <- V1 - V
    d2V <- V2 - 2.0 * V1 + V
    V_acc       <- ifelse(abs(d2V) < eps, V2, V - gV^2 / d2V)
    # Monotone safeguard: test whether V_acc makes progress relative to V2
    if (iter < max_iter) {
      V_test     <- .bellman_step_r(util, P, beta, V_acc, error_dist); iter <- iter + 1L
      delta_test <- max(abs(V_test - V_acc))
      delta_base <- max(abs(V2 - V1))
      if (delta_test <= delta_base) {
        delta <- max(abs(V_acc - V)); V <- V_acc
      } else {
        delta <- delta_base; V <- V2
      }
    } else {
      delta <- max(abs(V_acc - V)); V <- V_acc
    }
    if (delta < tol) { conv <- TRUE; break }
  }
  if (!conv) warning("bellman_steffensen_r: did not converge after ", max_iter,
                     " iterations. Final sup-norm: ", signif(delta, 4))
  .bellman_finalize_r(util, P, beta, V, iter, delta, conv, error_dist)
}


# ── 3. SQUAREM pure-R ────────────────────────────────────────────────────────

#' SQUAREM squared-extrapolation accelerated VFI (pure R)
#'
#' Implements the SQUAREM scheme (Varadhan & Roland 2008).  Computes a scalar
#' step-length \eqn{\alpha} from two auxiliary steps and extrapolates.
#' A monotone safeguard reverts to the plain VFI iterate when needed.
#'
#' @inheritParams bellman_operator
#' @return Same named list as [bellman_operator()].
#' @noRd
bellman_squarem_r <- function(util, P, beta,
                               tol        = 1e-10,
                               max_iter   = 10000L,
                               V_init     = NULL,
                               error_dist = "ev1") {
  S     <- nrow(util)
  V     <- if (is.null(V_init)) rep(0.0, S) else as.numeric(V_init)
  delta <- Inf
  iter  <- 0L
  conv  <- FALSE

  while (iter < max_iter) {
    V1 <- .bellman_step_r(util, P, beta, V, error_dist); iter <- iter + 1L
    if (iter >= max_iter) { delta <- max(abs(V1 - V)); V <- V1; break }
    V2 <- .bellman_step_r(util, P, beta, V1, error_dist); iter <- iter + 1L

    r    <- V1 - V
    v_sq <- V2 - V1 - r
    r_norm   <- sum(r^2)
    vsq_norm <- sum(v_sq^2)
    alpha <- if (vsq_norm < 1e-300) -1.0 else -sqrt(r_norm / vsq_norm)
    if (alpha > -1.0) alpha <- -1.0

    V_acc <- V - 2.0 * alpha * r + alpha^2 * v_sq

    if (iter < max_iter) {
      V_safe     <- .bellman_step_r(util, P, beta, V_acc, error_dist); iter <- iter + 1L
      delta_acc  <- max(abs(V_safe - V_acc))
      delta_base <- max(abs(V2 - V1))
      if (delta_acc <= delta_base) {
        delta <- max(abs(V_acc - V)); V <- V_acc
      } else {
        delta <- delta_base; V <- V2
      }
    } else {
      delta <- max(abs(V_acc - V)); V <- V_acc
    }
    if (delta < tol) { conv <- TRUE; break }
  }
  if (!conv) warning("bellman_squarem_r: did not converge after ", max_iter,
                     " iterations. Final sup-norm: ", signif(delta, 4))
  .bellman_finalize_r(util, P, beta, V, iter, delta, conv, error_dist)
}


# ── 4. Anderson Mixing pure-R ────────────────────────────────────────────────

#' Anderson mixing accelerated VFI (pure R)
#'
#' Maintains a ring buffer of \code{m} past (V, F=T(V)-V) pairs.  At each
#' step solves a small constrained least-squares problem to find the optimal
#' affine combination of past iterates.
#'
#' @inheritParams bellman_operator
#' @param m Window size (number of past iterates).  Default 5.
#' @return Same named list as [bellman_operator()].
#' @noRd
bellman_anderson_r <- function(util, P, beta,
                                tol        = 1e-10,
                                max_iter   = 10000L,
                                V_init     = NULL,
                                m          = 5L,
                                error_dist = "ev1") {
  S        <- nrow(util)
  V        <- if (is.null(V_init)) rep(0.0, S) else as.numeric(V_init)
  delta    <- Inf
  iter     <- 0L
  conv     <- FALSE
  buf_size <- max(1L, min(as.integer(m), 50L))
  V_hist   <- matrix(0.0, nrow = S, ncol = buf_size)
  F_hist   <- matrix(0.0, nrow = S, ncol = buf_size)
  hist_count <- 0L
  buf_pos    <- 0L   # 0-based index

  while (iter < max_iter) {
    iter    <- iter + 1L
    TV      <- .bellman_step_r(util, P, beta, V, error_dist)
    F       <- TV - V

    V_hist[, buf_pos + 1L] <- V
    F_hist[, buf_pos + 1L] <- F
    buf_pos    <- (buf_pos + 1L) %% buf_size
    hist_count <- min(hist_count + 1L, buf_size)

    if (hist_count < 2L) {
      V_new <- TV
    } else {
      m_cur <- hist_count
      # Collect the m_cur most recent columns in order
      idx <- ((buf_pos - m_cur) %% buf_size + buf_size) %% buf_size
      idx <- ((idx + seq_len(m_cur) - 1L) %% buf_size) + 1L
      Fm  <- F_hist[, idx, drop = FALSE]

      Fd  <- Fm[, -1L, drop = FALSE] - Fm[, 1L]
      f0  <- Fm[, 1L]
      FdtFd <- crossprod(Fd)
      diag(FdtFd) <- diag(FdtFd) + 1e-10 * sum(diag(FdtFd)) / (m_cur - 1L)
      gamma <- tryCatch(
        solve(FdtFd, -crossprod(Fd, f0)),
        error = function(e) NULL
      )

      if (is.null(gamma)) {
        V_new <- TV
      } else {
        theta    <- c(1.0 - sum(gamma), as.numeric(gamma))
        TV_hist  <- V_hist[, idx, drop = FALSE] + F_hist[, idx, drop = FALSE]
        V_new    <- as.numeric(TV_hist %*% theta)
      }
    }
    delta <- max(abs(V_new - V))
    V     <- V_new
    if (delta < tol) { conv <- TRUE; break }
  }
  if (!conv) warning("bellman_anderson_r: did not converge after ", max_iter,
                     " iterations. Final sup-norm: ", signif(delta, 4))
  .bellman_finalize_r(util, P, beta, V, iter, delta, conv, error_dist)
}


# ── 5. Wynn Epsilon pure-R ───────────────────────────────────────────────────

#' Wynn epsilon (Shanks) accelerated VFI (pure R)
#'
#' Applies the Wynn epsilon algorithm component-wise to the sequence of
#' Bellman iterates.  Generalises Aitken Δ² and achieves higher-order
#' acceleration when the error decays geometrically.
#'
#' @inheritParams bellman_operator
#' @return Same named list as [bellman_operator()].
#' @noRd
bellman_epsilon_r <- function(util, P, beta,
                               tol        = 1e-10,
                               max_iter   = 10000L,
                               V_init     = NULL,
                               error_dist = "ev1") {
  S         <- nrow(util)
  V         <- if (is.null(V_init)) rep(0.0, S) else as.numeric(V_init)
  delta     <- Inf
  iter      <- 0L
  conv      <- FALSE
  eps_floor <- 1e-200

  # Rolling window of 3 consecutive Bellman iterates: V0, V1, V2
  # Wynn epsilon-2 step:  V_acc = V0 + 1 / (1/(V1-V0) - 1/(V2-V1))  per comp.
  V0 <- V
  V1 <- .bellman_step_r(util, P, beta, V0, error_dist);  iter <- iter + 1L
  V2 <- .bellman_step_r(util, P, beta, V1, error_dist);  iter <- iter + 1L

  while (iter < max_iter) {
    # Epsilon-2 acceleration using (V0, V1, V2)
    d1 <- V1 - V0
    d2 <- V2 - V1
    # Reciprocal differences; fall back to plain iterate where denominator tiny
    r1 <- ifelse(abs(d1) < eps_floor, 0.0, 1.0 / d1)
    r2 <- ifelse(abs(d2) < eps_floor, 0.0, 1.0 / d2)
    dr <- r2 - r1
    V_acc <- ifelse(abs(dr) < eps_floor, V2, V0 + 1.0 / dr)

    # Safety: reject extrapolation if it jumps further than 2 plain steps
    delta_plain <- max(abs(V2 - V0))
    delta_acc   <- max(abs(V_acc - V2))
    if (delta_acc > 10.0 * delta_plain + 1.0) {
      V_acc <- V2  # monotone safeguard: revert to plain iterate
    }

    delta <- max(abs(V_acc - V))
    V     <- V_acc

    if (delta < tol) { conv <- TRUE; break }

    # Advance window
    V0  <- V2
    V1  <- .bellman_step_r(util, P, beta, V0, error_dist);  iter <- iter + 1L
    if (iter >= max_iter) break
    V2  <- .bellman_step_r(util, P, beta, V1, error_dist);  iter <- iter + 1L
  }
  if (!conv) warning("bellman_epsilon_r: did not converge after ", max_iter,
                     " iterations. Final sup-norm: ", signif(delta, 4))
  .bellman_finalize_r(util, P, beta, V, iter, delta, conv, error_dist)
}


# ── 6. Modified Policy Iteration (Newton-MPI) pure-R ─────────────────────────

#' Modified Policy Iteration (Newton-MPI) VFI (pure R)
#'
#' After each greedy policy-improvement step, evaluates the policy for
#' \code{k_eval} steps.  \code{k_eval = 1} equals VFI; large \code{k_eval}
#' approaches Howard's exact PI.
#'
#' @inheritParams bellman_operator
#' @param k_eval Number of policy-evaluation steps per improvement.  Default 20.
#' @return Same named list as [bellman_operator()].
#' @noRd
bellman_newton_mpi_r <- function(util, P, beta,
                                  tol        = 1e-10,
                                  max_iter   = 10000L,
                                  V_init     = NULL,
                                  k_eval     = 20L,
                                  error_dist = "ev1") {
  S     <- nrow(util)
  K     <- ncol(util)
  V     <- if (is.null(V_init)) rep(0.0, S) else as.numeric(V_init)
  delta <- Inf
  iter  <- 0L
  conv  <- FALSE

  while (iter < max_iter) {
    iter <- iter + 1L
    # Policy improvement
    EV  <- compute_ev(P, V)
    v   <- util + beta * EV
    ccp <- .softmax_rows(v)

    # Policy-weighted utility
    safe_log <- .safe_log(ccp)
    u_pi     <- rowSums(ccp * (util - safe_log)) + 0.5772156649015329

    # k_eval policy evaluation steps
    V_eval <- V
    for (pe in seq_len(k_eval)) {
      if (iter >= max_iter) break
      iter  <- iter + 1L
      # Policy-weighted EV
      ev_pi <- Reduce("+", lapply(seq_len(K), function(k)
        ccp[, k] * as.numeric(P[[k]] %*% V_eval)))
      V_new    <- u_pi + beta * ev_pi
      pe_delta <- max(abs(V_new - V_eval))
      V_eval   <- V_new
      if (pe_delta < tol * 0.01) break
    }
    delta <- max(abs(V_eval - V))
    V     <- V_eval
    if (delta < tol) { conv <- TRUE; break }
  }
  if (!conv) warning("bellman_newton_mpi_r: did not converge after ", max_iter,
                     " iterations. Final sup-norm: ", signif(delta, 4))
  .bellman_finalize_r(util, P, beta, V, iter, delta, conv, error_dist)
}


# ── 7. SOR / Gauss-Seidel pure-R ─────────────────────────────────────────────

#' Successive over-relaxation (SOR / Gauss-Seidel) VFI (pure R)
#'
#' Updates states sequentially, immediately re-using the updated values.
#' \code{omega = 1} is standard Gauss-Seidel; \code{omega > 1} is SOR.
#'
#' @inheritParams bellman_operator
#' @param omega Relaxation parameter in (0, 2).  Default 1.5.
#' @return Same named list as [bellman_operator()].
#' @noRd
bellman_sor_r <- function(util, P, beta,
                           tol        = 1e-10,
                           max_iter   = 10000L,
                           V_init     = NULL,
                           omega      = 1.5,
                           error_dist = "ev1") {
  S     <- nrow(util)
  K     <- ncol(util)
  V     <- if (is.null(V_init)) rep(0.0, S) else as.numeric(V_init)
  delta <- Inf
  iter  <- 0L
  conv  <- FALSE
  if (omega <= 0 || omega >= 2) omega <- 1.0

  # Pre-extract sparse matrices as dense base-R matrices for per-row indexing.
  # The per-state inner loop needs row s of P_a as a plain vector; dense
  # conversion is unavoidable here and is done once before the outer loop.
  P_raw <- .as_dense_P(P)

  while (iter < max_iter) {
    iter  <- iter + 1L
    delta <- 0.0
    for (s in seq_len(S)) {
      ev_s <- vapply(seq_len(K), function(k) sum(P_raw[[k]][s, ] * V), 0.0)
      v_s  <- util[s, ] + beta * ev_s
      rm_s <- max(v_s)
      tv_s <- log(sum(exp(v_s - rm_s))) + rm_s + 0.5772156649015329
      v_new_s <- (1.0 - omega) * V[s] + omega * tv_s
      diff    <- abs(v_new_s - V[s])
      if (diff > delta) delta <- diff
      V[s] <- v_new_s
    }
    if (delta < tol) { conv <- TRUE; break }
  }
  if (!conv) warning("bellman_sor_r: did not converge after ", max_iter,
                     " iterations. Final sup-norm: ", signif(delta, 4))
  .bellman_finalize_r(util, P, beta, V, iter, delta, conv, error_dist)
}


# ── 8. Randomised Async VFI pure-R ───────────────────────────────────────────

#' Randomised asynchronous VFI (pure R)
#'
#' Updates a random subset of \code{floor(frac * S)} states per sweep.
#'
#' @inheritParams bellman_operator
#' @param frac Fraction of states to update per sweep.  Default 0.3.
#' @param seed Random seed for reproducibility.  Default 42.
#' @return Same named list as [bellman_operator()].
#' @noRd
bellman_randomized_r <- function(util, P, beta,
                                  tol        = 1e-10,
                                  max_iter   = 10000L,
                                  V_init     = NULL,
                                  frac       = 0.3,
                                  seed       = 42L,
                                  error_dist = "ev1") {
  S        <- nrow(util)
  K        <- ncol(util)
  V        <- if (is.null(V_init)) rep(0.0, S) else as.numeric(V_init)
  delta    <- Inf
  iter     <- 0L
  conv     <- FALSE
  frac     <- max(0.01, min(1.0, frac))
  n_update <- max(1L, ceiling(frac * S))
  # Pre-extract as dense matrices: randomised per-state updates require
  # direct row indexing of P_a; sparse-matrix row extraction would be slower.
  P_raw    <- .as_dense_P(P)

  .ddcm_restore_seed <- .ddcm_seed_guard(seed)
  on.exit(.ddcm_restore_seed(), add = TRUE)
  while (iter < max_iter) {
    iter  <- iter + 1L
    delta <- 0.0
    idx   <- sample.int(S, n_update, replace = FALSE)
    for (s in idx) {
      ev_s <- vapply(seq_len(K), function(k) sum(P_raw[[k]][s, ] * V), 0.0)
      v_s  <- util[s, ] + beta * ev_s
      rm_s <- max(v_s)
      tv_s <- log(sum(exp(v_s - rm_s))) + rm_s + 0.5772156649015329
      diff <- abs(tv_s - V[s])
      if (diff > delta) delta <- diff
      V[s] <- tv_s
    }
    if (delta < tol) { conv <- TRUE; break }
  }
  if (!conv) warning("bellman_randomized_r: did not converge after ", max_iter,
                     " iterations. Final sup-norm: ", signif(delta, 4))
  .bellman_finalize_r(util, P, beta, V, iter, delta, conv, error_dist)
}


# ── 9. Two-Level Multigrid VFI pure-R ────────────────────────────────────────

#' Two-level multigrid warm-start VFI (pure R)
#'
#' Solves a coarse-state problem first, then uses the group-average solution
#' as a warm start for fine-grid VFI.
#'
#' @inheritParams bellman_operator
#' @param n_coarse  Number of coarse groups.  Default \code{max(2, min(S/5, 20))}.
#' @param coarse_tol Coarse-grid tolerance.  Default \code{tol * 100}.
#' @return Same named list as [bellman_operator()].
#' @importFrom stats setNames
#' @noRd
bellman_multigrid_r <- function(util, P, beta,
                                 tol        = 1e-10,
                                 max_iter   = 10000L,
                                 V_init     = NULL,
                                 n_coarse   = NULL,
                                 coarse_tol = NULL,
                                 error_dist = "ev1") {
  S   <- nrow(util)
  K   <- ncol(util)
  V   <- if (is.null(V_init)) rep(0.0, S) else as.numeric(V_init)

  if (is.null(n_coarse)) n_coarse <- max(2L, min(S %/% 5L, 20L))
  n_coarse <- max(2L, min(as.integer(n_coarse), S %/% 2L))
  if (is.null(coarse_tol)) coarse_tol <- tol * 100.0

  group_size  <- ceiling(S / n_coarse)
  fine2coarse <- pmin((seq_len(S) - 1L) %/% group_size, n_coarse - 1L) + 1L

  # Build coarse utility
  U_c <- matrix(0.0, nrow = n_coarse, ncol = K)
  for (g in seq_len(n_coarse)) {
    rows_g <- which(fine2coarse == g)
    U_c[g, ] <- colMeans(util[rows_g, , drop = FALSE])
  }

  # Build coarse transitions (average rows within groups, average target groups)
  P_raw <- .as_dense_P(P)
  P_c <- lapply(P_raw, function(Pk) {
    Pc <- matrix(0.0, n_coarse, n_coarse)
    for (g in seq_len(n_coarse)) {
      rows_g <- which(fine2coarse == g)
      for (g2 in seq_len(n_coarse)) {
        cols_g2 <- which(fine2coarse == g2)
        Pc[g, g2] <- mean(Pk[rows_g, cols_g2, drop = FALSE])
      }
    }
    Pc
  })

  # Build a fake ddcm_transitions wrapper for the coarse problem
  P_c_tr <- structure(
    setNames(lapply(P_c, function(m)
      Matrix::Matrix(m, sparse = TRUE)), names(P)),
    class         = c("ddcm_transitions", "list"),
    n_states      = n_coarse,
    n_actions     = K,
    action_levels = attr(P, "action_levels")
  )

  total_iter <- 0L
  # Coarse-grid VFI
  V_c <- rep(0.0, n_coarse)
  for (ci in seq_len(5000L)) {
    V_c_new <- .bellman_step_r(U_c, P_c_tr, beta, V_c, error_dist)
    d_c     <- max(abs(V_c_new - V_c))
    V_c     <- V_c_new
    total_iter <- total_iter + 1L
    if (d_c < coarse_tol) break
  }

  # Prolongate
  V <- V_c[fine2coarse]

  # Fine-grid VFI from warm start
  conv  <- FALSE
  delta <- Inf
  while (total_iter < max_iter) {
    V_new <- .bellman_step_r(util, P, beta, V, error_dist)
    delta <- max(abs(V_new - V))
    V     <- V_new
    total_iter <- total_iter + 1L
    if (delta < tol) { conv <- TRUE; break }
  }
  if (!conv) warning("bellman_multigrid_r: did not converge after ", max_iter,
                     " iterations. Final sup-norm: ", signif(delta, 4))
  .bellman_finalize_r(util, P, beta, V, total_iter, delta, conv, error_dist)
}


# ── 10. Monotone Concavity Argmax-Bounding VFI pure-R ────────────────────────

#' Monotone concavity argmax-bounding VFI (pure R)
#'
#' Exploits a monotone optimal policy to restrict the argmax search per state.
#' The lower bound of the action search at state s cannot decrease from state
#' s-1, so the scan starts at the previous state's best action.
#'
#' @inheritParams bellman_operator
#' @return Same named list as [bellman_operator()].
#' @noRd
bellman_concave_monotone_r <- function(util, P, beta,
                                        tol        = 1e-10,
                                        max_iter   = 10000L,
                                        V_init     = NULL,
                                        error_dist = "ev1") {
  S     <- nrow(util)
  K     <- ncol(util)
  V     <- if (is.null(V_init)) rep(0.0, S) else as.numeric(V_init)
  delta <- Inf
  iter  <- 0L
  conv  <- FALSE

  while (iter < max_iter) {
    iter    <- iter + 1L
    EV      <- compute_ev(P, V)
    v_mat   <- util + beta * EV
    V_new   <- numeric(S)
    lower_k <- 1L
    for (s in seq_len(S)) {
      v_s     <- v_mat[s, ]
      best_k  <- lower_k
      best_v  <- v_s[lower_k]
      if (lower_k < K) {
        for (k in (lower_k + 1L):K) {
          if (v_s[k] > best_v) { best_v <- v_s[k]; best_k <- k }
        }
      }
      lower_k <- best_k
      rm_s    <- max(v_s)
      V_new[s] <- log(sum(exp(v_s - rm_s))) + rm_s + 0.5772156649015329
    }
    delta <- max(abs(V_new - V))
    V     <- V_new
    if (delta < tol) { conv <- TRUE; break }
  }
  if (!conv) warning("bellman_concave_monotone_r: did not converge after ",
                     max_iter, " iterations. Final sup-norm: ",
                     signif(delta, 4))
  .bellman_finalize_r(util, P, beta, V, iter, delta, conv, error_dist)
}



