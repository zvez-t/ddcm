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


# ── Compute-engine helpers ───────────────────────────────────────────────────

#' Check whether the Rcpp acceleration layer was compiled and loaded
#'
#' Returns `TRUE` when the compiled `bellman_iterate_cpp` native routine is
#' actually callable, i.e. the package shared library was compiled with Rcpp
#' **and** has been loaded into the current session.
#'
#' The check works by probing the symbol via [getNativeSymbolInfo()] with a
#' fallback to a safe test `.Call()`, handling both the standard
#' `library(ddcm)` load path and the `pkgload::load_all()` path used by
#' `devtools` / `testthat`.
#'
#' @keywords internal
.ddcm_rcpp_loaded <- function() {
  # Try the registered-routine lookup first (installed package path).
  # If that fails (e.g. pkgload::load_all() environment), fall back to
  # checking the R wrapper and probing with a trivial .Call attempt.
  found <- tryCatch(
    !is.null(getNativeSymbolInfo("bellman_iterate_cpp", PACKAGE = "ddcm")),
    error = function(e) {
      # Under pkgload::load_all() the DLL may be registered under a
      # different handle; try the unqualified mangled name instead.
      tryCatch(
        !is.null(getNativeSymbolInfo("_ddcm_bellman_iterate_cpp")),
        error = function(e2) FALSE
      )
    }
  )
  found
}

#' Resolve the compute engine for a DDC solver
#'
#' Converts the user-facing `engine` argument
#' (`"auto"` / `"cpp"` / `"r"`) into the concrete choice `"cpp"` or `"r"`
#' that the solver implementation acts on.
#'
#' * `"auto"` (default) — uses C++ when available, pure-R otherwise.
#' * `"cpp"`  — requests C++; falls back to pure-R with a `message()` when
#'   the package was installed without Rcpp.
#' * `"r"`   — always uses the pure-R reference implementation.
#'
#' @param engine Character scalar.  One of `"auto"`, `"cpp"`, `"r"`.
#'
#' @return Character scalar, either `"cpp"` or `"r"`.
#' @keywords internal
.resolve_engine <- function(engine) {
  engine <- match.arg(engine, c("auto", "cpp", "r"))
  if (engine == "auto") {
    if (.ddcm_rcpp_loaded()) "cpp" else "r"
  } else if (engine == "cpp" && !.ddcm_rcpp_loaded()) {
    message(
      "[ddcm] Rcpp engine requested but not available (pure-R build). ",
      "Re-install without --configure-args=\"--without-rcpp\" to enable C++."
    )
    "r"
  } else {
    engine
  }
}


# ── Prebuilt transition cache ─────────────────────────────────────────────────

#' Pre-convert a ddcm_transitions object for the C++ hot path
#'
#' Calls [pack_transitions_cpp()] once to parse the R S4 dgCMatrix slots and
#' store the resulting `arma::sp_mat` objects in a heap-allocated C++ struct
#' managed by an R external pointer (`XPtr`).  Pass the returned object to
#' [bellman_prebuilt_cpp()] / [howard_prebuilt_cpp()] so the conversion is
#' done exactly once per NFXP estimation, not on every likelihood evaluation.
#'
#' Returns `NULL` silently when Rcpp is not available.
#'
#' @param P A `ddcm_transitions` object.
#' @return An R external pointer (`XPtr<SpMatCache>`), or `NULL`.
#' @keywords internal
.ddcm_prebuilt_transitions <- function(P) {
  if (!.ddcm_rcpp_loaded()) return(NULL)
  pack_transitions_cpp(unclass(P))   # returns XPtr<SpMatCache>
}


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
#' @param inner_algo Character.  One of `"vfi"` (default) or `"howard"`.
#'   `"vfi"` runs plain value-function iteration (Bellman contraction).
#'   `"howard"` runs Howard's policy-function iteration, which alternates
#'   between exact policy evaluation — solving the sparse linear system
#'   \eqn{(I - \beta P_\pi)V = u_\pi} — and a greedy CCP update.  Howard
#'   converges in substantially fewer iterations than VFI for well-behaved
#'   problems.  When `engine = "cpp"` (or `"auto"` with Rcpp available),
#'   the full Howard loop runs in C++ via `howard_iterate_cpp()`;
#'   otherwise the pure-R path via [Matrix::solve()] is used.
#' @param engine Character.  One of `"auto"` (default), `"cpp"`, or `"r"`.
#'   Controls the compute engine for the VFI inner loop:
#'   \describe{
#'     \item{`"auto"`}{Uses the Rcpp/Armadillo C++ loop when the package was
#'       compiled with Rcpp; falls back to pure R otherwise.}
#'     \item{`"cpp"`}{Forces the C++ path.  Falls back to pure R with a
#'       message if Rcpp is not available.}
#'     \item{`"r"`}{Always uses the pure-R reference implementation.}
#'   }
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
                              tol        = 1e-10,
                              max_iter   = 10000L,
                              V_init     = NULL,
                              inner_algo = c("vfi", "howard"),
                              engine     = c("auto", "cpp", "r")) {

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

  inner_algo <- match.arg(inner_algo)

  # ── Howard's policy-function iteration ─────────────────────────────────────
  if (inner_algo == "howard") {
    eng <- .resolve_engine(engine)
    if (eng == "cpp") {
      return(
        howard_iterate_cpp(
          P_list   = unclass(P),
          util     = util,
          V_init   = V,
          beta     = beta,
          tol      = tol,
          max_iter = as.integer(max_iter),
          warn     = TRUE
        )
      )
    }
    return(.bellman_howard_r(util, P, beta, tol, max_iter, V))
  }

  # ── VFI: route to C++ or pure-R ────────────────────────────────────────────
  eng <- .resolve_engine(engine)

  if (eng == "cpp") {
    return(
      bellman_iterate_cpp(
        P_list   = unclass(P),
        util     = util,
        V_init   = V,
        beta     = beta,
        tol      = tol,
        max_iter = as.integer(max_iter),
        warn     = TRUE
      )
    )
  }

  # ── Pure-R VFI (reference implementation) ──────────────────────────────────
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


# ── Fast internal Bellman using XPtr-cached sp_mat objects ───────────────────

# Called by nfxp_solve() so the dgCMatrix S4 parse happens once, not per
# likelihood evaluation.  `prebuilt` is the XPtr returned by
# .ddcm_prebuilt_transitions(); when NULL (pure-R build) falls back to the
# normal bellman_operator() path.
.bellman_operator_prebuilt <- function(prebuilt, util, P, beta,
                                       tol, max_iter, inner_algo, eng, V) {
  if (is.null(prebuilt) || eng == "r") {
    return(bellman_operator(util, P, beta, tol, max_iter, V,
                            inner_algo = inner_algo, engine = eng))
  }
  if (inner_algo == "howard") {
    return(howard_prebuilt_cpp(prebuilt, util, V, beta, tol,
                               as.integer(max_iter), TRUE))
  }
  bellman_prebuilt_cpp(prebuilt, util, V, beta, tol,
                       as.integer(max_iter), TRUE)
}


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
#' @keywords internal
.bellman_howard_r <- function(util, P, beta, tol, max_iter, V_init) {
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
    rm  <- apply(v, 1L, max)
    ev  <- exp(v - rm)
    ccp <- ev / rowSums(ev)          # S x K  (current policy)

    # ── Step 2: policy evaluation — solve (I - beta P_pi) V = u_pi ──────────
    # Policy-weighted utility with logit entropy correction:
    #   u_pi(s) = Σ_a ccp(s,a) [u(s,a) - log ccp(s,a)] + γ
    safe_log <- log(pmax(ccp, .Machine$double.eps))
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
  rm  <- apply(v, 1L, max)
  ev  <- exp(v - rm)
  ccp <- ev / rowSums(ev)

  list(V = V, EV = EV, ccp = ccp, iter = iter, tol_achieved = delta,
       converged = conv)
}
# ── Pure-R VFI reference (used internally and in test-rcpp.R) ────────────────

#' Pure-R Bellman VFI — reference implementation
#'
#' Thin wrapper around the pure-R VFI body so `test-rcpp.R` can invoke it
#' explicitly by name without having to set `engine = "r"` on every call.
#' This avoids any risk of accidentally routing to the C++ path during
#' numerical-equivalence tests.
#'
#' @keywords internal
bellman_iterate_r_ref <- function(util, P, beta, tol, max_iter, V_init) {
  S     <- nrow(util)
  K     <- ncol(util)
  V     <- as.numeric(V_init)
  conv  <- FALSE
  delta <- Inf
  iter  <- 0L

  while (iter < max_iter) {
    iter  <- iter + 1L
    EV    <- compute_ev(P, V)
    v_new <- util + beta * EV
    V_new <- emax_logsum(v_new)
    delta <- max(abs(V_new - V))
    V     <- V_new
    if (delta < tol) { conv <- TRUE; break }
  }

  EV  <- compute_ev(P, V)
  v   <- util + beta * EV
  rm  <- apply(v, 1L, max)
  ev  <- exp(v - rm)
  ccp <- ev / rowSums(ev)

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
#' @param engine Character.  One of `"auto"` (default), `"cpp"`, or `"r"`.
#'   When `"cpp"` (or `"auto"` with Rcpp compiled in), each backward-induction
#'   step is executed by the Rcpp/Armadillo kernel for a speed gain proportional
#'   to T.  See [bellman_operator()] for full details.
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
bellman_finite <- function(util, P, beta, T, V_terminal = NULL,
                            engine = c("auto", "cpp", "r")) {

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

  eng <- .resolve_engine(engine)

  V_mat    <- matrix(0.0, nrow = S, ncol = T)
  ccp_list <- vector("list", T)
  EV_list  <- vector("list", T)

  # Backward pass: t = T, T-1, ..., 1
  for (t in rev(seq_len(T))) {

    if (eng == "cpp") {
      # Single-step C++ Bellman update: max_iter = 1, warn = FALSE
      step <- bellman_iterate_cpp(
        P_list   = unclass(P_list[[t]]),
        util     = util_list[[t]],
        V_init   = V_next,
        beta     = beta,
        tol      = Inf,
        max_iter = 1L,
        warn     = FALSE
      )
      V_mat[, t]    <- step$V
      ccp_list[[t]] <- step$ccp
      EV_list[[t]]  <- step$EV
      V_next        <- step$V
    } else {
      EV   <- compute_ev(P_list[[t]], V_next)   # S x K
      v_t  <- util_list[[t]] + beta * EV        # choice-specific values
      V_t  <- emax_logsum(v_t)                  # S-vector

      # Logit CCPs for period t
      rm_t  <- apply(v_t, 1L, max)
      ev_t  <- exp(v_t - rm_t)
      ccp_t <- ev_t / rowSums(ev_t)

      V_mat[, t]    <- V_t
      ccp_list[[t]] <- ccp_t
      EV_list[[t]]  <- EV
      V_next        <- V_t
    }
  }

  list(V = V_mat, ccp = ccp_list, EV = EV_list)
}
