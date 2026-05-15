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
#' @noRd
.ddcm_rcpp_loaded <- function() {
  # Probe the registered C symbol first.  The unqualified fallback covers
  # pkgload::load_all(), where the DLL handle may not be registered under the
  # installed package name.
  isTRUE(tryCatch(
    !is.null(getNativeSymbolInfo("_ddcm_bellman_iterate_cpp",
                                 PACKAGE = "ddcm")),
    error = function(e) tryCatch(
      !is.null(getNativeSymbolInfo("_ddcm_bellman_iterate_cpp")),
      error = function(e2) FALSE
    )
  ))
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
#' @noRd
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
#' @noRd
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
#' @noRd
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
#' @noRd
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


# ── Fast Bellman using XPtr-cached sp_mat objects ───────────────────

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
  if (inner_algo == "auto") {
    S <- nrow(util)
    inner_algo <- if (S <= 50L) "howard"
                  else if (S <= 500L) "squarem"
                  else "anderson"
  }
  if (inner_algo == "howard") {
    return(howard_prebuilt_cpp(prebuilt, util, V, beta, tol,
                               as.integer(max_iter), TRUE))
  }
  if (inner_algo == "vfi") {
    return(bellman_prebuilt_cpp(prebuilt, util, V, beta, tol,
                                as.integer(max_iter), TRUE))
  }
  accel_algos <- c("aitken", "steffensen", "squarem", "anderson", "epsilon",
                   "newton_mpi", "sor", "randomized", "multigrid",
                   "concave_monotone")
  if (inner_algo %in% accel_algos) {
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
      anderson   = list(m        = as.integer(opts$m)),
      newton_mpi = list(k_eval   = as.integer(opts$k_eval)),
      sor        = list(omega    = as.double(opts$omega)),
      randomized = list(frac     = as.double(opts$frac),
                        seed     = as.integer(opts$seed)),
      multigrid  = {
        ex <- list()
        if (!is.null(opts$n_coarse))   ex$n_coarse   <- as.integer(opts$n_coarse)
        if (!is.null(opts$coarse_tol)) ex$coarse_tol <- as.double(opts$coarse_tol)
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
      list(prebuilt = prebuilt),
      list(...)
    )))
  }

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
