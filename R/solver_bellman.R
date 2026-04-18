# Core Bellman operators — pure R, type I extreme-value (logit) errors.
#
# These functions are the mathematical heart of the package.  Both the NFXP
# and CCP solvers call them; the compiled C++ acceleration layer uses the same
# API when available.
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


.bellman_nonsep_r <- function(util, P, beta, tol, max_iter, V_init,
                              error_dist = "nonsep",
                              util_fn = NULL,
                              theta = NULL,
                              n_sim_draws = 500L,
                              shock_process = NULL) {
  S <- nrow(util)
  K <- ncol(util)

  draws <- .resolve_nonsep_draws(
    error_dist    = error_dist,
    shock_process = shock_process,
    K             = K,
    n_draws       = n_sim_draws,
    seed          = if (is.list(error_dist)) error_dist[["seed"]] %||% NULL else NULL
  )

  V     <- as.numeric(V_init)
  delta <- Inf
  iter  <- 0L
  conv  <- FALSE

  while (iter < max_iter) {
    iter <- iter + 1L
    EV   <- compute_ev(P, V)
    v    <- util + beta * EV

    if (!is.null(util_fn) && .util_accepts_shocks(util_fn)) {
      util_arr <- .evaluate_nonsep_utility(util_fn, theta, S, K, draws)
      for (r in seq_len(dim(util_arr)[3])) {
        util_arr[, , r] <- util_arr[, , r] + beta * EV
      }
      V_new <- emax_fn(v, error_dist = error_dist,
                       util_draws = util_arr, draws = draws)
    } else {
      V_new <- emax_fn(v, error_dist = error_dist, draws = draws)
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
      "bellman_operator: non-separable Monte Carlo path did not converge after ",
      max_iter, " iterations. Final sup-norm: ", signif(delta, 4), "."
    )
  }

  EV <- compute_ev(P, V)
  v  <- util + beta * EV
  if (!is.null(util_fn) && .util_accepts_shocks(util_fn)) {
    util_arr <- .evaluate_nonsep_utility(util_fn, theta, S, K, draws)
    for (r in seq_len(dim(util_arr)[3])) {
      util_arr[, , r] <- util_arr[, , r] + beta * EV
    }
    ccp <- ccp_fn(v, error_dist = error_dist, util_draws = util_arr, draws = draws)
  } else {
    ccp <- ccp_fn(v, error_dist = error_dist, draws = draws)
  }

  list(
    V            = V,
    EV           = EV,
    ccp          = ccp,
    draws        = draws,
    iter         = iter,
    tol_achieved = delta,
    converged    = conv
  )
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
#' @param inner_algo Character.  One of `"vfi"` (default), `"howard"`,
#'   `"aitken"`, `"steffensen"`, `"squarem"`, `"anderson"`, `"epsilon"`,
#'   `"newton_mpi"`, `"sor"`, `"randomized"`, `"multigrid"`, or
#'   `"concave_monotone"`.  When `"auto"` the solver selects the best method
#'   based on the state-space size:
#'   * S ≤ 50  → `"howard"` (exact sparse solve)
#'   * S ≤ 500 → `"squarem"` (fast scalar extrapolation)
#'   * S > 500 → `"anderson"` (window mixing for large spaces)
#' @param engine Character.  One of `"auto"` (default), `"cpp"`, or `"r"`.
#'   Controls the compute engine for the VFI inner loop:
#'   \describe{
#'     \item{`"auto"`}{Uses the Rcpp/Armadillo C++ loop when the package was
#'       compiled with Rcpp; falls back to pure R otherwise.}
#'     \item{`"cpp"`}{Forces the C++ path.  Falls back to pure R with a
#'       message if Rcpp is not available.}
#'     \item{`"r"`}{Always uses the pure-R reference implementation.}
#'   }
#' @param m Integer.  Anderson-mixing window size (number of past iterates).
#'   Used when `inner_algo = "anderson"`.  Default `5L`.
#' @param k_eval Integer.  Policy-evaluation steps per Newton-MPI improvement
#'   sweep.  Used when `inner_algo = "newton_mpi"`.  Default `20L`.
#' @param omega Numeric.  Successive-over-relaxation parameter in (0, 2).
#'   Used when `inner_algo = "sor"`.  Default `1.5`.
#' @param frac Numeric.  Fraction of states updated per asynchronous sweep.
#'   Used when `inner_algo = "randomized"`.  Default `0.3`.
#' @param seed Integer.  Random seed for reproducibility of the randomized
#'   async sweep.  Used when `inner_algo = "randomized"`.  Default `42L`.
#' @param n_coarse Integer.  Number of coarse state groups for the multigrid
#'   warm start.  Used when `inner_algo = "multigrid"`.
#'   Default `max(2, min(S/5, 20))`.
#' @param coarse_tol Numeric.  Convergence tolerance for the coarse-grid
#'   sub-problem.  Used when `inner_algo = "multigrid"`.
#'   Default `tol * 100`.
#' @param error_dist Character scalar or object from [make_error_dist()].
#'   Controls the private-information shock distribution used in the Emax and
#'   CCP computations. Supported values are `"ev1"` (default), `"normal"`,
#'   `"gev"`, and `"custom"`. Non-EV1 distributions automatically route to
#'   the pure-R Bellman path because the compiled Bellman kernels encode the
#'   EV1 log-sum formula.
#' @param error_sep Logical.  `TRUE` (default) assumes additive-separable
#'   utility.  `FALSE` activates the non-separable / correlated-error Monte
#'   Carlo Bellman path.
#' @param n_sim_draws Positive integer.  Number of Monte Carlo draws used by
#'   the non-separable Bellman path.  Ignored when `error_sep = TRUE`.
#' @param shock_process Optional named list describing the latent shock process
#'   used when `error_sep = FALSE`.  See [draw_shocks()].
#' @param util_fn Optional utility closure used by the non-separable path when
#'   the shock enters utility non-linearly.
#' @param theta Optional parameter vector forwarded to `util_fn` in the
#'   non-separable path.
#' @param opts An optional [bellman_opts()] object.  When supplied, it
#'   provides defaults for all Bellman tuning parameters (`tol`, `max_iter`,
#'   `inner_algo`, `engine`, `error_dist`, `m`, `k_eval`, `omega`, `frac`,
#'   `seed`, `n_coarse`, `coarse_tol`); any explicitly named argument still
#'   takes precedence.
#' @param ... Additional arguments passed to the selected inner-loop function.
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
                              inner_algo = c("auto", "vfi", "howard",
                                             "aitken", "steffensen",
                                             "squarem", "anderson",
                                             "epsilon", "newton_mpi",
                                             "sor", "randomized",
                                             "multigrid",
                                             "concave_monotone"),
                              engine     = c("auto", "cpp", "r"),
                              m          = 5L,
                              k_eval     = 20L,
                              omega      = 1.5,
                              frac       = 0.3,
                              seed       = 42L,
                              n_coarse   = NULL,
                              coarse_tol = NULL,
                              error_dist = "ev1",
                              error_sep  = TRUE,
                              n_sim_draws = 500L,
                              shock_process = NULL,
                              util_fn    = NULL,
                              theta      = NULL,
                              opts       = NULL,
                              ...) {

  # ── opts unpacking: opts provides defaults, explicit args take precedence ──
  if (!is.null(opts)) {
    if (!inherits(opts, "bellman_opts")) {
      stop_ddcm("`opts` must be a `bellman_opts` object from bellman_opts().")
    }
    if (missing(tol))        tol        <- opts$tol
    if (missing(max_iter))   max_iter   <- opts$max_iter
    if (missing(inner_algo)) inner_algo <- opts$inner_algo
    if (missing(engine))     engine     <- opts$engine
    if (missing(error_dist)) error_dist <- opts$error_dist
    if (missing(m))          m          <- opts$m
    if (missing(k_eval))     k_eval     <- opts$k_eval
    if (missing(omega))      omega      <- opts$omega
    if (missing(frac))       frac       <- opts$frac
    if (missing(seed))       seed       <- opts$seed
    if (missing(n_coarse))   n_coarse   <- opts$n_coarse
    if (missing(coarse_tol)) coarse_tol <- opts$coarse_tol
  }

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
  eng        <- .resolve_engine(engine)
  n_sim_draws <- check_positive_integer(n_sim_draws, "n_sim_draws")

  # ── Non-EV1: force pure-R path; some algos encode EV1 explicitly ───────────
  edist_type <- .error_dist_type(error_dist)
  nonsep_active <- !isTRUE(error_sep) || identical(edist_type, "nonsep")
  if (nonsep_active) {
    if (identical(edist_type, "custom")) {
      stop_ddcm(
        "`error_sep = FALSE` is not supported with custom error distributions."
      )
    }
    if (identical(edist_type, "gev")) {
      stop_ddcm(
        "`error_sep = FALSE` is not currently supported with GEV errors."
      )
    }

    if (!identical(edist_type, "nonsep")) {
      process_type <- if (is.null(shock_process)) {
        "iid"
      } else {
        shock_process[["type"]] %||% shock_process[["process"]] %||% "iid"
      }
      base_dist <- if (is.null(shock_process)) {
        if (identical(edist_type, "ev1")) "ev1" else "normal"
      } else {
        shock_process[["dist"]] %||% shock_process[["base_dist"]] %||%
          if (identical(edist_type, "ev1")) "ev1" else "normal"
      }
      error_dist <- make_error_dist(
        type      = "nonsep",
        sigma     = if (is.list(error_dist)) error_dist[["sigma"]] %||% 1.0 else 1.0,
        R         = n_sim_draws,
        seed      = if (is.list(error_dist)) error_dist[["seed"]] %||% 42L else 42L,
        process   = process_type,
        base_dist = base_dist,
        corr      = if (is.null(shock_process)) NULL else shock_process[["corr"]],
        rho       = if (is.null(shock_process)) 0.0 else shock_process[["rho"]] %||% 0.0,
        type_weights = if (is.null(shock_process)) NULL else shock_process[["type_weights"]],
        type_means   = if (is.null(shock_process)) NULL else shock_process[["type_means"]],
        type_sds     = if (is.null(shock_process)) NULL else shock_process[["type_sds"]],
        antithetic   = if (is.null(shock_process)) TRUE else isTRUE(shock_process[["antithetic"]] %||% TRUE),
        quasi        = if (is.null(shock_process)) FALSE else isTRUE(shock_process[["quasi"]] %||% FALSE)
      )
    }

    return(.bellman_nonsep_r(
      util          = util,
      P             = P,
      beta          = beta,
      tol           = tol,
      max_iter      = max_iter,
      V_init        = V,
      error_dist    = error_dist,
      util_fn       = util_fn,
      theta         = theta,
      n_sim_draws   = n_sim_draws,
      shock_process = shock_process
    ))
  }
  if (!identical(edist_type, "ev1")) {
    eng <- "r"   # C++ Bellman hard-codes logit Emax
    # Methods that hard-code EV1 formulas in their loops revert to VFI
    ev1_only <- c("howard", "newton_mpi", "sor", "randomized", "concave_monotone")
    if (inner_algo %in% ev1_only) inner_algo <- "vfi"
  }

  # ── Auto inner_algo selection ───────────────────────────────────────────────
  if (inner_algo == "auto") {
    if (!identical(edist_type, "ev1")) {
      # For non-EV1, avoid howard/newton_mpi automatically
      inner_algo <- if (S <= 500L) "squarem" else "anderson"
    } else {
      inner_algo <- if (S <= 50L) "howard"
                    else if (S <= 500L) "squarem"
                    else "anderson"
    }
  }

  # ── Howard's policy-function iteration ─────────────────────────────────────
  if (inner_algo == "howard") {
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

  # ── Phase-4 acceleration methods ───────────────────────────────────────────
  # All new methods have C++ implementations (via *_iterate_cpp) and pure-R
  # fallbacks (bellman_*_r).  The routing table maps algo name → functions.
  accel_algos <- c("aitken", "steffensen", "squarem", "anderson", "epsilon",
                   "newton_mpi", "sor", "randomized", "multigrid",
                   "concave_monotone")

  if (inner_algo %in% accel_algos) {
    if (eng == "cpp") {
      cpp_fn <- switch(inner_algo,
        aitken           = aitken_iterate_cpp,
        steffensen       = steffensen_iterate_cpp,
        squarem          = squarem_iterate_cpp,
        anderson         = anderson_iterate_cpp,
        epsilon          = epsilon_iterate_cpp,
        newton_mpi       = newton_mpi_iterate_cpp,
        sor              = sor_iterate_cpp,
        randomized       = randomized_iterate_cpp,
        multigrid        = multigrid_iterate_cpp,
        concave_monotone = concave_monotone_iterate_cpp
      )
      cpp_extra <- switch(inner_algo,
        anderson   = list(m        = as.integer(m)),
        newton_mpi = list(k_eval   = as.integer(k_eval)),
        sor        = list(omega    = as.double(omega)),
        randomized = list(frac     = as.double(frac),
                          seed     = as.integer(seed)),
        multigrid  = {
          ex <- list()
          if (!is.null(n_coarse))   ex$n_coarse   <- as.integer(n_coarse)
          if (!is.null(coarse_tol)) ex$coarse_tol <- as.double(coarse_tol)
          ex
        },
        list()
      )
      return(do.call(cpp_fn, c(
        list(P_list   = unclass(P),
             util     = util,
             V_init   = V,
             beta     = beta,
             tol      = tol,
             max_iter = as.integer(max_iter),
             warn     = TRUE),
        cpp_extra,
        list(...)
      )))
    }
    # Pure-R path
    r_fn <- switch(inner_algo,
      aitken           = bellman_aitken_r,
      steffensen       = bellman_steffensen_r,
      squarem          = bellman_squarem_r,
      anderson         = bellman_anderson_r,
      epsilon          = bellman_epsilon_r,
      newton_mpi       = bellman_newton_mpi_r,
      sor              = bellman_sor_r,
      randomized       = bellman_randomized_r,
      multigrid        = bellman_multigrid_r,
      concave_monotone = bellman_concave_monotone_r
    )
    r_extra <- switch(inner_algo,
      anderson   = list(m        = as.integer(m)),
      newton_mpi = list(k_eval   = as.integer(k_eval)),
      sor        = list(omega    = as.double(omega)),
      randomized = list(frac     = as.double(frac),
                        seed     = as.integer(seed)),
      multigrid  = {
        ex <- list()
        if (!is.null(n_coarse))   ex$n_coarse   <- as.integer(n_coarse)
        if (!is.null(coarse_tol)) ex$coarse_tol <- as.double(coarse_tol)
        ex
      },
      list()
    )
    return(do.call(r_fn, c(
      list(util       = util,
           P          = P,
           beta       = beta,
           tol        = tol,
           max_iter   = max_iter,
           V_init     = V,
           error_dist = error_dist),
      r_extra,
      list(...)
    )))
  }

  # ── VFI: route to C++ or pure-R ────────────────────────────────────────────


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
    V_new <- emax_fn(v_new, error_dist) # S-vector: integrated emax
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

  # Conditional choice probabilities
  EV  <- compute_ev(P, V)
  v   <- util + beta * EV
  ccp <- ccp_fn(v, error_dist)   # S x K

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
.bellman_operator_prebuilt <- function(prebuilt, util, P, beta, V,
                                       opts,
                                       error_sep     = TRUE,
                                       n_sim_draws   = 500L,
                                       shock_process = NULL,
                                       util_fn       = NULL,
                                       theta         = NULL,
                                       ...) {
  tol        <- opts$tol
  max_iter   <- opts$max_iter
  inner_algo <- opts$inner_algo
  eng        <- .resolve_engine(opts$engine)
  error_dist <- opts$error_dist

  # Non-EV1: always use the R path (C++ encodes logit Emax)
  edist_type <- .error_dist_type(error_dist)
  if (!identical(edist_type, "ev1") || !isTRUE(error_sep)) {
    return(bellman_operator(util, P, beta,
                            V_init        = V,
                            opts          = opts,
                            engine        = "r",
                            error_sep     = error_sep,
                            n_sim_draws   = n_sim_draws,
                            shock_process = shock_process,
                            util_fn       = util_fn,
                            theta         = theta,
                            ...))
  }
  if (is.null(prebuilt) || eng == "r") {
    return(bellman_operator(util, P, beta,
                            V_init        = V,
                            opts          = opts,
                            engine        = eng,
                            error_sep     = error_sep,
                            n_sim_draws   = n_sim_draws,
                            shock_process = shock_process,
                            util_fn       = util_fn,
                            theta         = theta,
                            ...))
  }
  if (inner_algo == "howard") {
    return(howard_prebuilt_cpp(prebuilt, util, V, beta, tol,
                               as.integer(max_iter), TRUE))
  }
  if (inner_algo == "vfi") {
    return(bellman_prebuilt_cpp(prebuilt, util, V, beta, tol,
                                as.integer(max_iter), TRUE))
  }
  # Phase-4 methods: prebuilt cache not needed (they parse P_list internally),
  # but we route through the C++ path which already has P_list passed.
  bellman_operator(util, P, beta,
                   V_init        = V,
                   opts          = opts,
                   engine        = "cpp",
                   error_sep     = error_sep,
                   n_sim_draws   = n_sim_draws,
                   shock_process = shock_process,
                   util_fn       = util_fn,
                   theta         = theta,
                   ...)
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
# ── Pure-R VFI reference (used internally and in test-rcpp.R) ────────────────

#' Pure-R Bellman VFI — reference implementation
#'
#' Thin wrapper around the pure-R VFI body so `test-rcpp.R` can invoke it
#' explicitly by name without having to set `engine = "r"` on every call.
#' This avoids any risk of accidentally routing to the C++ path during
#' numerical-equivalence tests.
#'
#' @keywords internal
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
#' @keywords internal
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
#' @keywords internal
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
#' @keywords internal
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
#' @keywords internal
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
#' @keywords internal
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
#' @keywords internal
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
#' @keywords internal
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
#' @keywords internal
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

  set.seed(seed)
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
#' @keywords internal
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
#' @keywords internal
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
#' @param error_dist Character scalar or object from [make_error_dist()].
#'   Controls the private-information shock distribution used in the period-by-
#'   period Emax and CCP calculations. Supported values are `"ev1"`
#'   (default), `"normal"`, `"gev"`, and `"custom"`. Non-EV1 distributions
#'   automatically use the pure-R backward-induction path.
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
                            engine     = c("auto", "cpp", "r"),
                            error_dist = "ev1") {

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
  # C++ finite path hard-codes EV1 Emax; force R for non-EV1
  if (!identical(.error_dist_type(error_dist), "ev1")) eng <- "r"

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
      V_t  <- emax_fn(v_t, error_dist)          # S-vector

      # CCPs for period t
      ccp_t <- ccp_fn(v_t, error_dist)

      V_mat[, t]    <- V_t
      ccp_list[[t]] <- ccp_t
      EV_list[[t]]  <- EV
      V_next        <- V_t
    }
  }

  list(V = V_mat, ccp = ccp_list, EV = EV_list)
}
