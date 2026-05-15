# Error distribution abstraction layer.
#
# Provides a unified dispatch interface for the Emax (social surplus) function
# and the conditional choice probabilities (CCPs) across four families:
#
#   "ev1"    — Type I Extreme Value (logit), analytic, the default.
#   "normal" — Probit (iid Normal errors), via Monte Carlo simulation.
#   "gev"    — Generalised Extreme Value / nested logit, closed-form.
#   "custom" — User-supplied emax_fn / ccp_fn closures.
#   "nonsep" — Non-separable / correlated errors via simulation draws.
#
# The two main entry points are emax_fn() and ccp_fn(), which dispatch on the
# error_dist argument.  Solvers that previously hard-coded EV1 Emax now call
# these instead so that swapping the error distribution requires only a single
# argument change at the ddcm() level.
#
# Helper make_error_dist() constructs a structured list for parameterised
# distributions (e.g. sigma != 1 for normal, lambda != 1 for GEV).


# ── Validator ─────────────────────────────────────────────────────────────────

#' Validate the \code{error_dist} argument
#'
#' Accepts either a plain character string (`"ev1"`, `"normal"`, `"gev"`, or
#' `"custom"`) or a structured list produced by [make_error_dist()].  Throws
#' an informative `"ddcm_error"` for anything else.
#'
#' @param error_dist A character scalar or a `"ddcm_error_dist"` list.
#'
#' @return Invisibly returns the validated `error_dist`.
#' @noRd
check_error_dist <- function(error_dist) {
  valid <- c("ev1", "normal", "gev", "custom", "nonsep")

  if (is.character(error_dist) && length(error_dist) == 1L) {
    ed <- tryCatch(
      match.arg(tolower(error_dist), valid),
      error = function(e) {
        stop_ddcm(
          '`error_dist` must be one of: "ev1", "normal", "gev", "custom". ',
          'Got: "', error_dist, '".'
        )
      }
    )
    return(invisible(ed))
  }

  if (is.list(error_dist)) {
    if (is.null(error_dist[["type"]])) {
      stop_ddcm(
        '`error_dist` list must contain a `type` field (one of: ',
        paste(paste0('"', valid, '"'), collapse = ", "), ")."
      )
    }
    tp <- tryCatch(
      match.arg(tolower(error_dist[["type"]]), valid),
      error = function(e) {
        stop_ddcm(
          '`error_dist$type` must be one of: ',
          paste(paste0('"', valid, '"'), collapse = ", "),
          '. Got: "', error_dist[["type"]], '".'
        )
      }
    )
    if (tp == "custom") {
      if (!is.function(error_dist[["emax_fn"]])) {
        stop_ddcm(
          '`error_dist$emax_fn` must be a function for custom error distributions.'
        )
      }
      if (!is.function(error_dist[["ccp_fn"]])) {
        stop_ddcm(
          '`error_dist$ccp_fn` must be a function for custom error distributions.'
        )
      }
    }
    if (tp == "nonsep") {
      check_shock_process(
        list(
          type         = error_dist[["process"]] %||% "iid",
          dist         = error_dist[["base_dist"]] %||% error_dist[["dist"]] %||% "normal",
          sigma        = error_dist[["sigma"]] %||% 1.0,
          rho          = error_dist[["rho"]] %||% 0.0,
          corr         = error_dist[["corr"]],
          type_weights = error_dist[["type_weights"]],
          type_means   = error_dist[["type_means"]],
          type_sds     = error_dist[["type_sds"]],
          antithetic   = error_dist[["antithetic"]] %||% TRUE,
          quasi        = error_dist[["quasi"]] %||% FALSE,
          seed         = error_dist[["seed"]],
          draws        = error_dist[["draws"]]
        )
      )
    }
    return(invisible(error_dist))
  }

  stop_ddcm(
    '`error_dist` must be a character string (e.g. "ev1", "normal") or a ',
    "list produced by make_error_dist()."
  )
}


# ── Internal helpers ──────────────────────────────────────────────────────────

# Extract the distribution type string from a string-or-list error_dist.
.error_dist_type <- function(error_dist) {
  if (is.character(error_dist)) return(error_dist)
  if (is.list(error_dist))      return(error_dist[["type"]])
  "ev1"   # defensive fallback
}

# NULL-coalescing operator (used in parameter extraction below)
`%||%` <- function(a, b) if (!is.null(a)) a else b


# ── EV1 helpers ───────────────────────────────────────────────────────────────

# Row-wise logit softmax (existing EV1 CCPs)
.ccp_ev1 <- function(v) .softmax_rows(v)


# ── Normal (probit) helpers ───────────────────────────────────────────────────

# Extract normal distribution parameters from error_dist list or use defaults.
.normal_params <- function(error_dist, R = 500L, sigma = 1.0, seed = 42L) {
  if (is.list(error_dist)) {
    R     <- error_dist[["R"]]     %||% R
    sigma <- error_dist[["sigma"]] %||% sigma
    seed  <- error_dist[["seed"]]  %||% seed
  }
  list(R = as.integer(R), sigma = as.double(sigma), seed = as.integer(seed))
}

#' Emax under Normal errors — Monte Carlo
#'
#' Called by [emax_fn()] when `error_dist = "normal"`.  Uses the compiled
#' [emax_normal_cpp()] when available, otherwise falls back to a pure-R loop.
#'
#' @param v          Numeric matrix, S × K.
#' @param error_dist Character `"normal"` or a list from [make_error_dist()].
#' @param ...        Ignored.
#'
#' @return Numeric vector of length S.
#' @noRd
.emax_normal <- function(v, error_dist = "normal", ...) {
  p <- .normal_params(error_dist)

  if (.ddcm_rcpp_loaded()) {
    .ddcm_restore_seed <- .ddcm_seed_guard(p$seed)
    on.exit(.ddcm_restore_seed(), add = TRUE)
    return(emax_normal_cpp(v, p$R, p$sigma, -1L))
  }
  # Pure-R fallback (slower but correct)
  S <- nrow(v); K <- ncol(v)
  .ddcm_restore_seed <- .ddcm_seed_guard(p$seed)
  on.exit(.ddcm_restore_seed(), add = TRUE)
  R_half <- p$R %/% 2L
  eps_b  <- matrix(stats::rnorm(R_half * K, sd = p$sigma), nrow = R_half)
  eps    <- rbind(eps_b, -eps_b)   # antithetic variates

  vapply(seq_len(S), function(s) {
    mean(apply(matrix(v[s, ], nrow = nrow(eps), ncol = K, byrow = TRUE) + eps,
               1L, max))
  }, numeric(1L))
}

#' Conditional choice probabilities under Normal errors — Monte Carlo
#'
#' Called by [ccp_fn()] when `error_dist = "normal"`.
#'
#' @param v          Numeric matrix, S × K.
#' @param error_dist Character `"normal"` or a list from [make_error_dist()].
#' @param ...        Ignored.
#'
#' @return Numeric matrix, S × K, row-stochastic.
#' @noRd
.ccp_normal <- function(v, error_dist = "normal", ...) {
  p <- .normal_params(error_dist)

  if (.ddcm_rcpp_loaded()) {
    .ddcm_restore_seed <- .ddcm_seed_guard(p$seed)
    on.exit(.ddcm_restore_seed(), add = TRUE)
    return(ccp_normal_cpp(v, p$R, p$sigma, -1L))
  }
  # Pure-R fallback
  S <- nrow(v); K <- ncol(v)
  .ddcm_restore_seed <- .ddcm_seed_guard(p$seed)
  on.exit(.ddcm_restore_seed(), add = TRUE)
  R_half <- p$R %/% 2L
  eps_b  <- matrix(stats::rnorm(R_half * K, sd = p$sigma), nrow = R_half)
  eps    <- rbind(eps_b, -eps_b)

  out <- matrix(0.0, nrow = S, ncol = K)
  for (s in seq_len(S)) {
    u_s  <- matrix(v[s, ], nrow = nrow(eps), ncol = K, byrow = TRUE) + eps
    best <- apply(u_s, 1L, which.max)
    for (k in seq_len(K)) out[s, k] <- mean(best == k)
  }
  out
}


# ── GEV (nested logit) helpers ────────────────────────────────────────────────
#
# Simplified single-nest GEV: all K alternatives belong to one nest with
# correlation parameter lambda ∈ (0, 1].
#
#   Generating function: G = (sum_k exp(v_k / lambda))^lambda
#   Emax = lambda * log(sum_k exp(v_k / lambda)) + gamma  (EV1 scale = lambda)
#   CCP  = exp(v_a / lambda) / sum_k exp(v_k / lambda)
#
# lambda = 1 recovers standard EV1 (logit).
# lambda → 0 makes errors perfectly correlated (all agents agree).

# Extract GEV parameters from error_dist list or use defaults.
.gev_params <- function(error_dist, lambda = 1.0) {
  if (is.list(error_dist)) {
    lambda <- error_dist[["lambda"]] %||% lambda
  }
  if (!is.numeric(lambda) || length(lambda) != 1L ||
      is.na(lambda) || lambda <= 0 || lambda > 1) {
    stop_ddcm("`lambda` for GEV errors must be a numeric scalar in (0, 1]. Got: ",
              lambda, ".")
  }
  list(lambda = as.double(lambda))
}



# -- Non-separable / correlated-error helpers ---------------------------------

.nonsep_params <- function(error_dist, R = 500L, seed = 42L) {
  if (is.list(error_dist)) {
    R    <- error_dist[["R"]]    %||% R
    seed <- error_dist[["seed"]] %||% seed
  }
  list(R = as.integer(R), seed = as.integer(seed))
}

.emax_nonsep <- function(v, error_dist = "nonsep", draws = NULL,
                         util_draws = NULL, ...) {
  if (!is.null(util_draws)) {
    if (!is.array(util_draws) || length(dim(util_draws)) != 3L) {
      stop_ddcm("`util_draws` must be an S x K x R array.")
    }
    S <- dim(util_draws)[1]
    R <- dim(util_draws)[3]
    out <- numeric(S)
    for (r in seq_len(R)) out <- out + apply(util_draws[, , r, drop = FALSE][, , 1L], 1L, max)
    return(out / R)
  }

  if (is.null(draws)) {
    p <- .nonsep_params(error_dist)
    draws <- .resolve_nonsep_draws(error_dist = error_dist,
                                   K = ncol(v),
                                   n_draws = p$R,
                                   seed = p$seed)
  }

  if (.ddcm_rcpp_loaded()) return(emax_mc_cpp(v, draws))

  S <- nrow(v)
  R <- nrow(draws)
  out <- numeric(S)
  for (s in seq_len(S)) {
    acc <- 0.0
    for (r in seq_len(R)) acc <- acc + max(v[s, ] + draws[r, ])
    out[s] <- acc / R
  }
  out
}

.ccp_nonsep <- function(v, error_dist = "nonsep", draws = NULL,
                        util_draws = NULL, ...) {
  if (!is.null(util_draws)) {
    if (!is.array(util_draws) || length(dim(util_draws)) != 3L) {
      stop_ddcm("`util_draws` must be an S x K x R array.")
    }
    S <- dim(util_draws)[1]
    K <- dim(util_draws)[2]
    R <- dim(util_draws)[3]
    out <- matrix(0.0, nrow = S, ncol = K)
    for (r in seq_len(R)) {
      best <- max.col(util_draws[, , r, drop = FALSE][, , 1L], ties.method = "first")
      out[cbind(seq_len(S), best)] <- out[cbind(seq_len(S), best)] + 1.0
    }
    return(out / R)
  }

  if (is.null(draws)) {
    p <- .nonsep_params(error_dist)
    draws <- .resolve_nonsep_draws(error_dist = error_dist,
                                   K = ncol(v),
                                   n_draws = p$R,
                                   seed = p$seed)
  }

  S <- nrow(v)
  K <- ncol(v)
  R <- nrow(draws)
  out <- matrix(0.0, nrow = S, ncol = K)
  for (s in seq_len(S)) {
    best <- max.col(v[s, , drop = FALSE][rep(1L, R), , drop = FALSE] + draws,
                    ties.method = "first")
    out[s, ] <- tabulate(best, nbins = K) / R
  }
  out
}
#' Emax under GEV errors — closed-form single-nest
#'
#' @param v          Numeric matrix, S × K.
#' @param error_dist Character `"gev"` or a list from [make_error_dist()].
#' @param ...        Ignored.
#'
#' @return Numeric vector of length S.
#' @noRd
.emax_gev <- function(v, error_dist = "gev", ...) {
  p  <- .gev_params(error_dist)
  lm <- p$lambda
  # Numerically stable: row-max of (v / lambda)
  rm  <- apply(v / lm, 1L, max)
  lm * (log(rowSums(exp(v / lm - rm))) + rm) + 0.5772156649015329
}

#' CCPs under GEV errors — closed-form single-nest
#'
#' @param v          Numeric matrix, S × K.
#' @param error_dist Character `"gev"` or a list from [make_error_dist()].
#' @param ...        Ignored.
#'
#' @return Numeric matrix, S × K, row-stochastic.
#' @noRd
.ccp_gev <- function(v, error_dist = "gev", ...) {
  p  <- .gev_params(error_dist)
  lm <- p$lambda
  rm  <- apply(v / lm, 1L, max)
  ev  <- exp(v / lm - rm)
  ev / rowSums(ev)
}


# ── Main dispatchers ──────────────────────────────────────────────────────────

#' Emax (social surplus) — dispatches on error distribution
#'
#' Computes the expected maximum utility \eqn{E\max_a [v(s,a) + \varepsilon_a]}
#' for each state row of `v`, using the specified error distribution.
#'
#' | `error_dist` | Formula |
#' |---|---|
#' | `"ev1"` | \eqn{\log \sum_a \exp v_a + \gamma} (analytic) |
#' | `"normal"` | \eqn{(1/R) \sum_r \max_a (v_a + \varepsilon_a^{(r)})} (MC) |
#' | `"gev"` | \eqn{\lambda \log \sum_a \exp(v_a/\lambda) + \gamma} (analytic) |
#' | `"custom"` | User-supplied function in `error_dist$emax_fn` |
#'
#' @param v          Numeric matrix, S rows × K columns.  Choice-specific
#'   values \eqn{v(s,a) = u(s,a) + \beta E[V(s') \mid s,a]}.
#' @param error_dist Character scalar or list from [make_error_dist()].
#'   Default `"ev1"`.
#' @param ...        Additional arguments forwarded to the active back-end.
#'
#' @return Numeric vector of length S.
#' @seealso [ccp_fn()], [make_error_dist()], [emax_logsum()]
#' @export
emax_fn <- function(v, error_dist = "ev1", ...) {
  type <- .error_dist_type(error_dist)
  switch(type,
    ev1 = emax_logsum(v),
    normal = .emax_normal(v, error_dist, ...),
    gev    = .emax_gev(v, error_dist, ...),
    nonsep = .emax_nonsep(v, error_dist, ...),
    custom = {
      fn <- if (is.list(error_dist)) error_dist[["emax_fn"]] else NULL
      if (!is.function(fn)) {
        stop_ddcm(
          "Custom error_dist must include an `emax_fn` function. ",
          "Use make_error_dist(type = 'custom', emax_fn = ..., ccp_fn = ...)."
        )
      }
      fn(v, ...)
    },
    stop_ddcm('Unknown error distribution type: "', type, '".')
  )
}


#' Conditional choice probabilities — dispatches on error distribution
#'
#' Computes \eqn{P(a \mid s; \theta)} for each state row of `v`, using the
#' specified error distribution.
#'
#' | `error_dist` | Formula |
#' |---|---|
#' | `"ev1"` | Logit softmax (analytic) |
#' | `"normal"` | Monte Carlo frequency estimator |
#' | `"gev"` | Single-nest nested-logit formula (analytic) |
#' | `"custom"` | User-supplied function in `error_dist$ccp_fn` |
#'
#' @param v          Numeric matrix, S × K.
#' @param error_dist Character scalar or list from [make_error_dist()].
#'   Default `"ev1"`.
#' @param ...        Additional arguments forwarded to the active back-end.
#'
#' @return Numeric matrix, S × K, with rows summing to 1.
#' @seealso [emax_fn()], [make_error_dist()]
#' @export
ccp_fn <- function(v, error_dist = "ev1", ...) {
  type <- .error_dist_type(error_dist)
  switch(type,
    ev1 = .ccp_ev1(v),
    normal = .ccp_normal(v, error_dist, ...),
    gev    = .ccp_gev(v, error_dist, ...),
    nonsep = .ccp_nonsep(v, error_dist, ...),
    custom = {
      fn <- if (is.list(error_dist)) error_dist[["ccp_fn"]] else NULL
      if (!is.function(fn)) {
        stop_ddcm(
          "Custom error_dist must include a `ccp_fn` function. ",
          "Use make_error_dist(type = 'custom', emax_fn = ..., ccp_fn = ...)."
        )
      }
      fn(v, ...)
    },
    stop_ddcm('Unknown error distribution type: "', type, '".')
  )
}


# ── Constructor ───────────────────────────────────────────────────────────────

#' Construct a parameterised error distribution object
#'
#' Returns a structured list understood by [emax_fn()] and [ccp_fn()], plus
#' all solver functions that accept an `error_dist` argument.  Prefer this
#' constructor over building the list by hand.
#'
#' @param type   Character.  One of `"ev1"` (default), `"normal"`, `"gev"`,
#'   `"custom"`, or `"nonsep"`.
#' @param sigma  Numeric.  Standard deviation of the normal shock.  Used when
#'   `type = "normal"`.  Default `1.0`.
#' @param R      Integer.  Monte Carlo draws for the normal estimator.  Used
#'   when `type = "normal"`.  Default `500L`.
#' @param seed   Integer.  Random seed for Monte Carlo draws.  Used when
#'   `type = "normal"`.  Default `42L`.
#' @param lambda Numeric in (0, 1].  GEV nest correlation parameter.  Used
#'   when `type = "gev"`.  `lambda = 1` recovers standard logit.  Default
#'   `1.0`.
#' @param emax_fn Function.  User-supplied Emax function `function(v, ...)`.
#'   Required when `type = "custom"`.
#' @param ccp_fn  Function.  User-supplied CCP function `function(v, ...)`.
#'   Required when `type = "custom"`.
#' @param process Character.  Shock process used when `type = "nonsep"`.
#'   One of `"iid"`, `"correlated"`, `"ar1"`, or `"latent_types"`.
#' @param base_dist Character.  Underlying innovation family for
#'   `type = "nonsep"`.  One of `"normal"` (default) or `"ev1"`.
#' @param draws Optional matrix or array of pre-supplied shock draws used when
#'   `type = "nonsep"`.
#' @param corr Optional action-correlation matrix used when
#'   `type = "nonsep"` and `process` is `"correlated"` or `"ar1"`.
#' @param rho Numeric scalar in (-1, 1).  AR(1) persistence parameter used
#'   when `type = "nonsep"` and `process = "ar1"`.
#' @param type_weights,type_means,type_sds Mixture parameters used when
#'   `type = "nonsep"` and `process = "latent_types"`.
#' @param antithetic,quasi Logical toggles controlling Monte Carlo draw
#'   construction for `type = "nonsep"`.
#'
#' @return A list of class `"ddcm_error_dist"` that can be passed directly to
#'   the `error_dist` argument of [ddcm()], [nfxp_solve()], [ccp_solve()], and
#'   [bellman_operator()].
#'
#' @examples
#' # Probit with sigma = 0.8 and 1000 MC draws
#' ed <- make_error_dist("normal", sigma = 0.8, R = 1000L)
#'
#' # GEV with correlation lambda = 0.7 (nested logit)
#' ed_gev <- make_error_dist("gev", lambda = 0.7)
#'
#' # Custom: supply both functions
#' my_emax <- function(v, ...) rowSums(v * exp(v) / rowSums(exp(v)))  # not real
#' my_ccp  <- function(v, ...) {
#'   e <- exp(v); e / rowSums(e)
#' }
#' ed_custom <- make_error_dist("custom", emax_fn = my_emax, ccp_fn = my_ccp)
#'
#' @export
make_error_dist <- function(type     = c("ev1", "normal", "gev", "custom", "nonsep"),
                             sigma    = 1.0,
                             R        = 500L,
                             seed     = 42L,
                             lambda   = 1.0,
                             emax_fn  = NULL,
                             ccp_fn   = NULL,
                             process  = "iid",
                             base_dist = "normal",
                             draws    = NULL,
                             corr     = NULL,
                             rho      = 0.0,
                             type_weights = NULL,
                             type_means   = NULL,
                             type_sds     = NULL,
                             antithetic   = TRUE,
                             quasi        = FALSE) {
  type <- match.arg(type)

  if (type == "custom") {
    if (!is.function(emax_fn)) {
      stop_ddcm(
        "`emax_fn` must be a function for custom error distributions. ",
        "Example: emax_fn = function(v, ...) rowMeans(apply(v, 1, max))"
      )
    }
    if (!is.function(ccp_fn)) {
      stop_ddcm(
        "`ccp_fn` must be a function for custom error distributions. ",
        "Example: ccp_fn = function(v, ...) { e <- exp(v); e / rowSums(e) }"
      )
    }
  }

  if (type == "nonsep") {
    check_shock_process(
      list(
        type         = process,
        dist         = base_dist,
        sigma        = sigma,
        rho          = rho,
        corr         = corr,
        type_weights = type_weights,
        type_means   = type_means,
        type_sds     = type_sds,
        antithetic   = antithetic,
        quasi        = quasi,
        seed         = seed,
        draws        = draws
      )
    )
  }

  obj <- list(
    type   = type,
    sigma  = as.double(sigma),
    R      = as.integer(R),
    seed   = as.integer(seed),
    lambda = as.double(lambda),
    emax_fn = emax_fn,
    ccp_fn  = ccp_fn,
    process = process,
    base_dist = base_dist,
    draws   = draws,
    corr    = corr,
    rho     = as.double(rho),
    type_weights = type_weights,
    type_means   = type_means,
    type_sds     = type_sds,
    antithetic   = antithetic,
    quasi        = quasi
  )
  class(obj) <- "ddcm_error_dist"
  obj
}


#' @export
print.ddcm_error_dist <- function(x, ...) {
  cat("<ddcm_error_dist>\n")
  cat(sprintf("  Type  : %s\n", x$type))
  if (x$type == "normal") {
    cat(sprintf("  Sigma : %.4f\n", x$sigma))
    cat(sprintf("  R     : %d\n",   x$R))
    cat(sprintf("  Seed  : %d\n",   x$seed))
  } else if (x$type == "gev") {
    cat(sprintf("  Lambda: %.4f\n", x$lambda))
  } else if (x$type == "nonsep") {
    cat(sprintf("  Process: %s\n", x$process))
    cat(sprintf("  Base   : %s\n", x$base_dist))
    cat(sprintf("  Draws  : %d\n", x$R))
    if (identical(x$process, "ar1")) {
      cat(sprintf("  Rho    : %.4f\n", x$rho))
    }
  }
  invisible(x)
}
