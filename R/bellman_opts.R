# Bellman solver options -- R0a
#
# Bundles all 12 Bellman-operator tuning parameters into a single validated
# S3 object so they can be passed as one argument through the call stack
# instead of being threaded individually through every function signature.


#' Create a Bellman solver options object
#'
#' Bundles the 12 Bellman-operator tuning parameters into a single validated
#' list.  Pass the returned object to any function that accepts an `opts`
#' argument (e.g. [ddcm()], [nfxp_solve()], [bellman_operator()]).
#'
#' When `opts` is supplied together with individual named arguments the
#' **individual argument takes precedence** over the corresponding field in
#' `opts`.  This lets callers override a single option while inheriting the
#' rest from a shared `bellman_opts()` object.
#'
#' @param tol        Convergence tolerance on the sup-norm \eqn{\|V^{(n+1)} -
#'   V^{(n)}\|_\infty}.  Default `1e-10`.
#' @param max_iter   Maximum number of Bellman iterations.  Default `10000L`.
#' @param inner_algo Inner-loop algorithm.  One of `"auto"` (default, picks
#'   the best method by state-space size), `"vfi"`, `"howard"`, `"aitken"`,
#'   `"steffensen"`, `"squarem"`, `"anderson"`, `"epsilon"`, `"newton_mpi"`,
#'   `"sor"`, `"randomized"`, `"multigrid"`, or `"concave_monotone"`.
#'   See [bellman_operator()] for details.
#' @param engine     Compute engine.  One of `"auto"` (default), `"cpp"`,
#'   or `"r"`.
#' @param error_dist Error distribution for the private-information shock.
#'   Supported character values: `"ev1"` (default), `"normal"`, `"gev"`,
#'   `"custom"`.  Can also be an object from [make_error_dist()].
#' @param m          Anderson-mixing window size (number of past iterates).
#'   Used when `inner_algo = "anderson"`.  Default `5L`.
#' @param k_eval     Policy-evaluation steps per Newton-MPI improvement sweep.
#'   Used when `inner_algo = "newton_mpi"`.  Default `20L`.
#' @param omega      Successive-over-relaxation parameter in \eqn{(0, 2)}.
#'   Used when `inner_algo = "sor"`.  Default `1.5`.
#' @param frac       Fraction of states updated per asynchronous sweep.
#'   Used when `inner_algo = "randomized"`.  Default `0.3`.
#' @param seed       Random seed for the randomized async sweep.  Used when
#'   `inner_algo = "randomized"`.  Default `42L`.
#' @param n_coarse   Number of coarse state groups for the multigrid warm
#'   start.  Used when `inner_algo = "multigrid"`.
#'   Default `NULL` (auto-sized to `max(2, min(S/5, 20))`).
#' @param coarse_tol Convergence tolerance for the coarse-grid sub-problem.
#'   Used when `inner_algo = "multigrid"`.
#'   Default `NULL` (auto-set to `tol * 100`).
#'
#' @return A list of class `"bellman_opts"` containing the validated
#'   parameters.
#'
#' @seealso [bellman_operator()], [ddcm()], [nfxp_solve()]
#'
#' @examples
#' # Default options
#' opts <- bellman_opts()
#' opts
#'
#' # Customise tolerance and algorithm
#' opts_tight <- bellman_opts(tol = 1e-12, inner_algo = "howard")
#'
#' @export
bellman_opts <- function(tol        = 1e-10,
                         max_iter   = 10000L,
                         inner_algo = c("auto", "vfi", "howard",
                                        "aitken", "steffensen",
                                        "squarem", "anderson",
                                        "epsilon", "newton_mpi",
                                        "sor", "randomized",
                                        "multigrid",
                                        "concave_monotone"),
                         engine     = c("auto", "cpp", "r"),
                         error_dist = "ev1",
                         m          = 5L,
                         k_eval     = 20L,
                         omega      = 1.5,
                         frac       = 0.3,
                         seed       = 42L,
                         n_coarse   = NULL,
                         coarse_tol = NULL) {

  inner_algo <- match.arg(inner_algo)
  engine     <- match.arg(engine)

  tol <- as.numeric(tol)
  if (length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop_ddcm("`tol` must be a single finite positive number.")
  }

  max_iter <- as.integer(max_iter)
  if (length(max_iter) != 1L || is.na(max_iter) || max_iter < 1L) {
    stop_ddcm("`max_iter` must be a single positive integer.")
  }

  m <- as.integer(m)
  if (length(m) != 1L || is.na(m) || m < 1L) {
    stop_ddcm("`m` must be a single positive integer.")
  }

  k_eval <- as.integer(k_eval)
  if (length(k_eval) != 1L || is.na(k_eval) || k_eval < 1L) {
    stop_ddcm("`k_eval` must be a single positive integer.")
  }

  omega <- as.numeric(omega)
  if (length(omega) != 1L || !is.finite(omega) || omega <= 0 || omega >= 2) {
    stop_ddcm("`omega` must be a single finite number in (0, 2).")
  }

  frac <- as.numeric(frac)
  if (length(frac) != 1L || !is.finite(frac) || frac <= 0 || frac > 1) {
    stop_ddcm("`frac` must be a single finite number in (0, 1].")
  }

  seed <- as.integer(seed)
  if (length(seed) != 1L || is.na(seed)) {
    stop_ddcm("`seed` must be a single integer.")
  }

  if (!is.null(n_coarse)) {
    n_coarse <- as.integer(n_coarse)
    if (length(n_coarse) != 1L || is.na(n_coarse) || n_coarse < 2L) {
      stop_ddcm("`n_coarse` must be a single integer >= 2.")
    }
  }

  if (!is.null(coarse_tol)) {
    coarse_tol <- as.numeric(coarse_tol)
    if (length(coarse_tol) != 1L || !is.finite(coarse_tol) || coarse_tol <= 0) {
      stop_ddcm("`coarse_tol` must be a single finite positive number.")
    }
  }

  # Validate error_dist (normalises character scalars; accepts list specs)
  if (is.character(error_dist)) {
    error_dist <- check_error_dist(error_dist)
  }

  structure(
    list(
      tol        = tol,
      max_iter   = max_iter,
      inner_algo = inner_algo,
      engine     = engine,
      error_dist = error_dist,
      m          = m,
      k_eval     = k_eval,
      omega      = omega,
      frac       = frac,
      seed       = seed,
      n_coarse   = n_coarse,
      coarse_tol = coarse_tol
    ),
    class = "bellman_opts"
  )
}

#' @export
print.bellman_opts <- function(x, ...) {
  cat("<bellman_opts>\n")
  cat(sprintf("  tol        : %.2g\n",  x$tol))
  cat(sprintf("  max_iter   : %d\n",    x$max_iter))
  cat(sprintf("  inner_algo : %s\n",    x$inner_algo))
  cat(sprintf("  engine     : %s\n",    x$engine))
  edist_str <- if (is.character(x$error_dist)) x$error_dist else
    paste0("<", x$error_dist[["type"]] %||% "custom", ">")
  cat(sprintf("  error_dist : %s\n",    edist_str))
  cat(sprintf("  m          : %d\n",    x$m))
  cat(sprintf("  k_eval     : %d\n",    x$k_eval))
  cat(sprintf("  omega      : %.4g\n",  x$omega))
  cat(sprintf("  frac       : %.4g\n",  x$frac))
  cat(sprintf("  seed       : %d\n",    x$seed))
  if (!is.null(x$n_coarse))   cat(sprintf("  n_coarse   : %d\n",    x$n_coarse))
  if (!is.null(x$coarse_tol)) cat(sprintf("  coarse_tol : %.2g\n",  x$coarse_tol))
  invisible(x)
}

#' Test whether an object is a \code{bellman_opts} configuration
#'
#' @param x Any R object.
#' @return Logical scalar.
#' @export
is_bellman_opts <- function(x) inherits(x, "bellman_opts")
