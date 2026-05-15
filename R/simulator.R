# Shock-drawing and non-separable simulation helpers.
#
# Provides:
#   draw_shocks()          -- iid, correlated, AR(1), and latent-type draws
#   simulate_path_nonsep() -- forward simulation with draw-specific utilities
#
# Internal helpers:
#   check_shock_process()      -- validate and normalise shock-process specs
#   .util_accepts_shocks()     -- does util_fn accept a shocks argument?
#   .evaluate_nonsep_utility() -- evaluate util_fn on a matrix of draws
#   .resolve_nonsep_draws()    -- obtain the draw matrix used by Bellman/MSL


# -- Shock-process validation --------------------------------------------------

#' Validate and normalise a shock-process specification
#'
#' Accepts either `NULL` (meaning iid current-period shocks), or a named list
#' describing how latent shocks should be generated.
#'
#' Supported process types are:
#' * `"iid"` -- independent draws per period and action
#' * `"correlated"` -- correlated multivariate normal draws across actions
#' * `"ar1"` -- serially correlated Normal innovations with AR(1) persistence
#' * `"latent_types"` -- finite mixture of persistent latent types
#'
#' @param shock_process Named list or `NULL`.
#' @param n_actions Optional integer.  When supplied, dimension checks are
#'   applied to any covariance/correlation or type-mean objects.
#'
#' @return A normalised list.
#' @noRd
check_shock_process <- function(shock_process, n_actions = NULL) {
  if (is.null(shock_process)) {
    return(list(
      type         = "iid",
      dist         = "normal",
      sigma        = 1.0,
      rho          = 0.0,
      corr         = NULL,
      type_weights = NULL,
      type_means   = NULL,
      type_sds     = NULL,
      antithetic   = TRUE,
      quasi        = FALSE,
      seed         = NULL,
      draws        = NULL
    ))
  }

  if (!is.list(shock_process)) {
    stop_ddcm("`shock_process` must be NULL or a named list.")
  }

  type <- tolower(shock_process[["type"]] %||% shock_process[["process"]] %||% "iid")
  type <- tryCatch(
    match.arg(type, c("iid", "correlated", "ar1", "latent_types")),
    error = function(e) {
      stop_ddcm(
        '`shock_process$type` must be one of: "iid", "correlated", ',
        '"ar1", or "latent_types". Got: "', type, '".'
      )
    }
  )

  dist <- tolower(shock_process[["dist"]] %||% shock_process[["base_dist"]] %||% "normal")
  dist <- tryCatch(
    match.arg(dist, c("normal", "ev1")),
    error = function(e) {
      stop_ddcm('`shock_process$dist` must be "normal" or "ev1".')
    }
  )

  sigma <- shock_process[["sigma"]] %||% 1.0
  if (!is.numeric(sigma) || length(sigma) != 1L || is.na(sigma) || sigma <= 0) {
    stop_ddcm("`shock_process$sigma` must be a positive numeric scalar.")
  }

  rho <- shock_process[["rho"]] %||% 0.0
  if (!is.numeric(rho) || length(rho) != 1L || is.na(rho) || abs(rho) >= 1) {
    stop_ddcm("`shock_process$rho` must be a numeric scalar in (-1, 1).")
  }

  corr <- shock_process[["corr"]]
  if (!is.null(corr)) {
    if (!is.matrix(corr) || !is.numeric(corr)) {
      stop_ddcm("`shock_process$corr` must be a numeric matrix or NULL.")
    }
    if (!is.null(n_actions) && !identical(dim(corr), c(n_actions, n_actions))) {
      stop_ddcm("`shock_process$corr` must be a ", n_actions, " x ", n_actions, " matrix.")
    }
    if (max(abs(corr - t(corr))) > 1e-8) {
      stop_ddcm("`shock_process$corr` must be symmetric.")
    }
  }

  type_weights <- shock_process[["type_weights"]]
  type_means   <- shock_process[["type_means"]]
  type_sds     <- shock_process[["type_sds"]]
  if (type == "latent_types") {
    if (is.null(type_weights) || is.null(type_means)) {
      stop_ddcm(
        "`shock_process` with type = \"latent_types\" requires `type_weights` ",
        "and `type_means`."
      )
    }
    if (!is.numeric(type_weights) || any(type_weights < 0) || sum(type_weights) <= 0) {
      stop_ddcm("`shock_process$type_weights` must be a non-negative numeric vector.")
    }
    type_weights <- as.numeric(type_weights) / sum(type_weights)

    if (is.vector(type_means)) type_means <- matrix(type_means, nrow = 1L)
    if (!is.matrix(type_means) || !is.numeric(type_means)) {
      stop_ddcm("`shock_process$type_means` must be a numeric matrix or vector.")
    }
    if (!is.null(n_actions) && ncol(type_means) != n_actions) {
      stop_ddcm("`shock_process$type_means` must have ", n_actions, " columns.")
    }
    if (nrow(type_means) != length(type_weights)) {
      stop_ddcm(
        "`shock_process$type_means` rows must match length(type_weights)."
      )
    }

    if (is.null(type_sds)) {
      type_sds <- rep(sigma, length(type_weights))
    }
    if (!is.numeric(type_sds) || !(length(type_sds) %in% c(1L, length(type_weights)))) {
      stop_ddcm(
        "`shock_process$type_sds` must be length 1 or length(type_weights)."
      )
    }
    if (length(type_sds) == 1L) type_sds <- rep(type_sds, length(type_weights))
    if (any(type_sds <= 0)) {
      stop_ddcm("`shock_process$type_sds` must contain strictly positive values.")
    }
  }

  if (type %in% c("correlated", "ar1") && !identical(dist, "normal")) {
    stop_ddcm(
      "Correlated and AR(1) shock processes currently require `dist = \"normal\"`."
    )
  }

  list(
    type         = type,
    dist         = dist,
    sigma        = as.double(sigma),
    rho          = as.double(rho),
    corr         = corr,
    type_weights = type_weights,
    type_means   = type_means,
    type_sds     = type_sds,
    antithetic   = isTRUE(shock_process[["antithetic"]] %||% TRUE),
    quasi        = isTRUE(shock_process[["quasi"]] %||% FALSE),
    seed         = shock_process[["seed"]] %||% NULL,
    draws        = shock_process[["draws"]] %||% NULL
  )
}

.make_quasi_uniform <- function(n, k = 0L) {
  u <- ((seq_len(n) - 0.5) / n + k / (n + 1.0)) %% 1.0
  pmin(pmax(u, 1e-8), 1 - 1e-8)
}

.draw_iid_base <- function(n, K, dist = "normal", sigma = 1.0,
                           antithetic = TRUE, quasi = FALSE) {
  if (dist == "normal") {
    if (antithetic && n >= 2L) {
      n_half <- max(1L, n %/% 2L)
      if (quasi) {
        base <- vapply(seq_len(K), function(j) {
          stats::qnorm(.make_quasi_uniform(n_half, j - 1L))
        }, numeric(n_half))
      } else {
        base <- matrix(stats::rnorm(n_half * K), nrow = n_half, ncol = K)
      }
      out <- rbind(base, -base)
      out <- out[seq_len(n), , drop = FALSE]
    } else {
      out <- if (quasi) {
        vapply(seq_len(K), function(j) {
          stats::qnorm(.make_quasi_uniform(n, j - 1L))
        }, numeric(n))
      } else {
        matrix(stats::rnorm(n * K), nrow = n, ncol = K)
      }
    }
    return(sigma * out)
  }

  if (antithetic && n >= 2L) {
    n_half <- max(1L, n %/% 2L)
    if (quasi) {
      u <- vapply(seq_len(K), function(j) .make_quasi_uniform(n_half, j - 1L), numeric(n_half))
    } else {
      u <- matrix(stats::runif(n_half * K), nrow = n_half, ncol = K)
    }
    u <- pmin(pmax(u, 1e-8), 1 - 1e-8)
    out <- rbind(-log(-log(u)), -log(-log(1 - u)))
    out <- out[seq_len(n), , drop = FALSE]
  } else {
    u <- if (quasi) {
      vapply(seq_len(K), function(j) .make_quasi_uniform(n, j - 1L), numeric(n))
    } else {
      matrix(stats::runif(n * K), nrow = n, ncol = K)
    }
    u <- pmin(pmax(u, 1e-8), 1 - 1e-8)
    out <- -log(-log(u))
  }
  sigma * out
}

#' Draw latent shocks for non-separable and correlated-error models
#'
#' Generates latent shock draws for four common processes: iid shocks,
#' correlated multivariate Normal shocks, serially correlated AR(1) shocks,
#' and persistent finite-mixture latent types.
#'
#' @param n_draws Positive integer.  Number of independent draw paths.
#' @param n_actions Positive integer.  Number of actions / shock dimensions.
#' @param n_periods Positive integer.  Number of time periods per draw path.
#'   Default `1L` returns current-period draws only.
#' @param process Character.  One of `"iid"`, `"correlated"`, `"ar1"`,
#'   or `"latent_types"`.
#' @param dist Character.  Base innovation family: `"normal"` (default) or
#'   `"ev1"`.  Correlated and AR(1) processes currently require `"normal"`.
#' @param sigma Positive numeric scale parameter.  Default `1.0`.
#' @param rho Numeric scalar in (-1, 1).  AR(1) persistence parameter.
#'   Used when `process = "ar1"`.
#' @param corr Optional `n_actions x n_actions` correlation matrix.  Used when
#'   `process = "correlated"` or `"ar1"`.
#' @param type_weights Numeric vector of mixture weights.  Used when
#'   `process = "latent_types"`.
#' @param type_means Numeric matrix with one row per latent type and one
#'   column per action.  Used when `process = "latent_types"`.
#' @param type_sds Numeric vector of type-specific standard deviations.
#'   Length 1 or number of types.  Used when `process = "latent_types"`.
#' @param antithetic Logical.  Use antithetic variates when possible.
#'   Default `TRUE`.
#' @param quasi Logical.  Use a simple quasi-Monte Carlo quantile grid instead
#'   of pseudo-random draws.  Default `FALSE`.
#' @param seed Optional integer seed for reproducibility.
#' @param return_types Logical.  When `TRUE`, latent-type draws attach the
#'   sampled type id vector as an attribute.
#'
#' @return
#' * If `n_periods = 1L`, a numeric matrix with `n_draws` rows and
#'   `n_actions` columns.
#' * Otherwise, a numeric array with dimensions
#'   `c(n_draws, n_periods, n_actions)`.
#'
#' The return value carries attributes `shock_process` and, for latent-type
#' draws when `return_types = TRUE`, `type_id`.
#'
#' @export
draw_shocks <- function(n_draws,
                        n_actions,
                        n_periods     = 1L,
                        process       = c("iid", "correlated", "ar1", "latent_types"),
                        dist          = c("normal", "ev1"),
                        sigma         = 1.0,
                        rho           = 0.0,
                        corr          = NULL,
                        type_weights  = NULL,
                        type_means    = NULL,
                        type_sds      = NULL,
                        antithetic    = TRUE,
                        quasi         = FALSE,
                        seed          = NULL,
                        return_types  = FALSE) {
  n_draws   <- check_positive_integer(n_draws, "n_draws")
  n_actions <- check_positive_integer(n_actions, "n_actions")
  n_periods <- check_positive_integer(n_periods, "n_periods")

  .ddcm_restore_seed <- .ddcm_seed_guard(seed)
  on.exit(.ddcm_restore_seed(), add = TRUE)

  sp <- check_shock_process(
    list(
      type         = match.arg(process),
      dist         = match.arg(dist),
      sigma        = sigma,
      rho          = rho,
      corr         = corr,
      type_weights = type_weights,
      type_means   = type_means,
      type_sds     = type_sds,
      antithetic   = antithetic,
      quasi        = quasi,
      seed         = seed
    ),
    n_actions = n_actions
  )

  if (!is.null(sp$draws)) {
    dr <- sp$draws
    if (is.matrix(dr)) {
      if (!identical(dim(dr), c(n_draws, n_actions))) {
        stop_ddcm("Pre-supplied `shock_process$draws` must be an n_draws x n_actions matrix.")
      }
      attr(dr, "shock_process") <- sp
      return(dr)
    }
    if (is.array(dr) && identical(dim(dr), c(n_draws, n_periods, n_actions))) {
      attr(dr, "shock_process") <- sp
      return(dr)
    }
    stop_ddcm(
      "Pre-supplied `shock_process$draws` must be either an n_draws x n_actions ",
      "matrix or an array with dimensions c(n_draws, n_periods, n_actions)."
    )
  }

  if (sp$type == "iid") {
    out <- .draw_iid_base(n_draws * n_periods, n_actions,
                          dist = sp$dist, sigma = sp$sigma,
                          antithetic = sp$antithetic, quasi = sp$quasi)
    if (n_periods == 1L) {
      attr(out, "shock_process") <- sp
      return(out)
    }
    arr <- array(out, dim = c(n_draws, n_periods, n_actions))
    attr(arr, "shock_process") <- sp
    return(arr)
  }

  if (sp$type == "correlated") {
    C <- sp$corr %||% diag(n_actions)
    chol_C <- tryCatch(chol(C), error = function(e) NULL)
    if (is.null(chol_C)) {
      stop_ddcm("`shock_process$corr` must be positive definite for correlated draws.")
    }
    base <- .draw_iid_base(n_draws * n_periods, n_actions,
                           dist = "normal", sigma = sp$sigma,
                           antithetic = sp$antithetic, quasi = sp$quasi)
    out <- base %*% chol_C
    if (n_periods == 1L) {
      attr(out, "shock_process") <- sp
      return(out)
    }
    arr <- array(out, dim = c(n_draws, n_periods, n_actions))
    attr(arr, "shock_process") <- sp
    return(arr)
  }

  if (sp$type == "ar1") {
    C <- sp$corr %||% diag(n_actions)
    chol_C <- tryCatch(chol(C), error = function(e) NULL)
    if (is.null(chol_C)) {
      stop_ddcm("`shock_process$corr` must be positive definite for AR(1) draws.")
    }
    innov <- .draw_iid_base(n_draws * n_periods, n_actions,
                            dist = "normal", sigma = sp$sigma,
                            antithetic = FALSE, quasi = sp$quasi)
    innov <- array(innov %*% chol_C, dim = c(n_draws, n_periods, n_actions))

    out <- array(0.0, dim = c(n_draws, n_periods, n_actions))
    sd0 <- sp$sigma / sqrt(1 - sp$rho^2)
    init <- .draw_iid_base(n_draws, n_actions, dist = "normal", sigma = sd0,
                           antithetic = FALSE, quasi = sp$quasi) %*% chol_C
    out[, 1L, ] <- init
    if (n_periods >= 2L) {
      for (tt in 2:n_periods) {
        out[, tt, ] <- sp$rho * out[, tt - 1L, ] + innov[, tt, ]
      }
    }
    attr(out, "shock_process") <- sp
    return(out)
  }

  G <- length(sp$type_weights)
  type_id <- sample.int(G, n_draws, replace = TRUE, prob = sp$type_weights)
  out <- array(0.0, dim = c(n_draws, n_periods, n_actions))
  for (g in seq_len(G)) {
    idx <- which(type_id == g)
    if (length(idx) == 0L) next
    base <- .draw_iid_base(length(idx) * n_periods, n_actions,
                           dist = sp$dist,
                           sigma = sp$type_sds[g],
                           antithetic = FALSE,
                           quasi = sp$quasi)
    arr  <- array(base, dim = c(length(idx), n_periods, n_actions))
    for (k in seq_len(n_actions)) {
      arr[, , k] <- arr[, , k] + sp$type_means[g, k]
    }
    out[idx, , ] <- arr
  }
  if (n_periods == 1L) out <- out[, 1L, , drop = FALSE]
  attr(out, "shock_process") <- sp
  if (isTRUE(return_types)) attr(out, "type_id") <- type_id
  out
}

# -- Utility helpers -----------------------------------------------------------

.util_accepts_shocks <- function(util_fn) {
  is.function(util_fn) && length(formals(util_fn)) >= 4L
}

.base_util_from_fn <- function(util_fn, theta, S, K) {
  if (.util_accepts_shocks(util_fn)) {
    out <- util_fn(theta, S, K, matrix(0.0, nrow = 1L, ncol = K))
    if (is.array(out) && length(dim(out)) == 3L && identical(dim(out)[1:2], c(S, K))) {
      return(out[, , 1L])
    }
    if (is.matrix(out) && identical(dim(out), c(S, K))) {
      return(out)
    }
    stop_ddcm("Shock-aware `util_fn` must return an S x K matrix or S x K x R array.")
  }
  util_fn(theta, S, K)
}

.evaluate_nonsep_utility <- function(util_fn, theta, S, K, shocks) {
  if (!is.matrix(shocks) || ncol(shocks) != K) {
    stop_ddcm("`shocks` must be an R x K numeric matrix.")
  }
  R <- nrow(shocks)

  raw <- if (.util_accepts_shocks(util_fn)) {
    util_fn(theta, S, K, shocks)
  } else {
    util_fn(theta, S, K)
  }

  if (is.matrix(raw) && identical(dim(raw), c(S, K))) {
    arr <- array(rep(raw, R), dim = c(S, K, R))
    return(arr)
  }

  if (is.array(raw) && length(dim(raw)) == 3L &&
      identical(dim(raw)[1:2], c(S, K)) && dim(raw)[3] == R) {
    return(raw)
  }

  stop_ddcm(
    "For non-separable estimation, `util_fn` must return either an S x K matrix ",
    "or an S x K x R array when called with shocks."
  )
}

.resolve_nonsep_draws <- function(error_dist = NULL,
                                  shock_process = NULL,
                                  K,
                                  n_draws = 500L,
                                  seed = NULL) {
  sp <- if (!is.null(shock_process)) {
    check_shock_process(shock_process, n_actions = K)
  } else if (is.list(error_dist) && identical(.error_dist_type(error_dist), "nonsep")) {
    check_shock_process(error_dist, n_actions = K)
  } else if (is.list(error_dist) && identical(.error_dist_type(error_dist), "normal")) {
    check_shock_process(list(
      type       = "iid",
      dist       = "normal",
      sigma      = error_dist[["sigma"]] %||% 1.0,
      antithetic = TRUE,
      quasi      = FALSE,
      seed       = error_dist[["seed"]] %||% seed
    ), n_actions = K)
  } else if (is.character(error_dist) && identical(.error_dist_type(error_dist), "normal")) {
    check_shock_process(list(type = "iid", dist = "normal", sigma = 1.0,
                             antithetic = TRUE, seed = seed), n_actions = K)
  } else if (is.list(error_dist) && identical(.error_dist_type(error_dist), "ev1")) {
    check_shock_process(list(type = "iid", dist = "ev1", sigma = 1.0,
                             antithetic = TRUE, seed = seed), n_actions = K)
  } else if (is.character(error_dist) && identical(.error_dist_type(error_dist), "ev1")) {
    check_shock_process(list(type = "iid", dist = "ev1", sigma = 1.0,
                             antithetic = TRUE, seed = seed), n_actions = K)
  } else {
    check_shock_process(list(type = "iid", dist = "normal", sigma = 1.0,
                             antithetic = TRUE, seed = seed), n_actions = K)
  }

  seed_use <- seed %||% sp$seed
  dr <- draw_shocks(
    n_draws   = n_draws,
    n_actions = K,
    n_periods = 1L,
    process   = sp$type,
    dist      = sp$dist,
    sigma     = sp$sigma,
    rho       = sp$rho,
    corr      = sp$corr,
    type_weights = sp$type_weights,
    type_means   = sp$type_means,
    type_sds     = sp$type_sds,
    antithetic   = sp$antithetic,
    quasi        = sp$quasi,
    seed         = seed_use,
    return_types = TRUE
  )
  if (is.array(dr) && length(dim(dr)) == 3L) dr <- dr[, 1L, , drop = FALSE][, 1L, ]
  dr
}

#' Simulate panel paths under draw-specific non-separable utilities
#'
#' Forward-simulates agent paths by drawing a latent shock vector in each
#' period, evaluating the utility for every action at that shock realisation,
#' and selecting the utility-maximising action.
#'
#' @param P A `ddcm_transitions` object.
#' @param util_fn Utility function.  Either the standard
#'   `function(theta, S, K)` deterministic utility, or a non-separable closure
#'   `function(theta, S, K, shocks)` returning an `S x K x R` array.
#' @param theta Structural parameter vector.
#' @param beta Discount factor.
#' @param V Value function used to form continuation values.
#' @param nsim Positive integer.  Number of agents to simulate.
#' @param n_periods Positive integer.  Number of periods.
#' @param start_state Optional integer vector of starting states.
#' @param shock_process Optional shock-process specification.  When `NULL`, a
#'   default iid Normal process is used.
#' @param seed Optional integer seed.
#' @param action_levels Optional action labels.
#' @param return_shocks Logical.  If `TRUE`, the returned table includes one
#'   `shock_<k>` column per action dimension.
#'
#' @return A `data.table` with columns `sim_id`, `period`, `state_id`, and
#'   `action`, plus `shock_<k>` columns when `return_shocks = TRUE`.
#' @export
simulate_path_nonsep <- function(P,
                                 util_fn,
                                 theta,
                                 beta,
                                 V,
                                 nsim = 100L,
                                 n_periods = 50L,
                                 start_state = NULL,
                                 shock_process = NULL,
                                 seed = NULL,
                                 action_levels = NULL,
                                 return_shocks = FALSE) {
  nsim      <- check_positive_integer(nsim, "nsim")
  n_periods <- check_positive_integer(n_periods, "n_periods")
  if (!inherits(P, "ddcm_transitions")) {
    stop_ddcm("`P` must be a `ddcm_transitions` object.")
  }

  S <- attr(P, "n_states")
  K <- attr(P, "n_actions")
  if (is.null(action_levels)) action_levels <- attr(P, "action_levels")
  if (length(V) != S) stop_ddcm("`V` must be a numeric vector of length S.")

  .ddcm_restore_seed <- .ddcm_seed_guard(seed)
  on.exit(.ddcm_restore_seed(), add = TRUE)

  if (is.null(start_state)) {
    start_state <- sample.int(S, nsim, replace = TRUE)
  } else {
    start_state <- as.integer(start_state)
    if (length(start_state) != nsim) {
      stop_ddcm("`start_state` must have length equal to `nsim`.")
    }
  }

  sp <- check_shock_process(shock_process, n_actions = K)
  shock_array <- draw_shocks(
    n_draws      = nsim,
    n_actions    = K,
    n_periods    = n_periods,
    process      = sp$type,
    dist         = sp$dist,
    sigma        = sp$sigma,
    rho          = sp$rho,
    corr         = sp$corr,
    type_weights = sp$type_weights,
    type_means   = sp$type_means,
    type_sds     = sp$type_sds,
    antithetic   = sp$antithetic,
    quasi        = sp$quasi,
    seed         = seed,
    return_types = TRUE
  )
  if (is.matrix(shock_array)) shock_array <- array(shock_array, dim = c(nsim, 1L, K))

  base_util <- if (.util_accepts_shocks(util_fn)) NULL else .base_util_from_fn(util_fn, theta, S, K)
  EV_full   <- compute_ev(P, as.numeric(V))

  P_dense <- lapply(P, function(mat) {
    m  <- as.matrix(mat)
    rs <- rowSums(m)
    if (any(rs == 0)) m[rs == 0, ] <- 1.0 / S
    m / rowSums(m)
  })

  n_rows  <- nsim * n_periods
  sim_ids <- integer(n_rows)
  periods <- integer(n_rows)
  states  <- integer(n_rows)
  actions <- integer(n_rows)
  shocks_out <- matrix(NA_real_, nrow = n_rows, ncol = K)

  pos <- 1L
  for (i in seq_len(nsim)) {
    s <- start_state[i]
    for (tt in seq_len(n_periods)) {
      eps_it <- matrix(shock_array[i, tt, ], nrow = 1L)
      util_t <- if (.util_accepts_shocks(util_fn)) {
        .evaluate_nonsep_utility(util_fn, theta, S, K, eps_it)[, , 1L]
      } else {
        base_util + matrix(eps_it[1, ], nrow = S, ncol = K, byrow = TRUE)
      }
      v_t <- util_t + beta * EV_full
      a   <- max.col(v_t[s, , drop = FALSE], ties.method = "first")

      sim_ids[pos]    <- i
      periods[pos]    <- tt
      states[pos]     <- s
      actions[pos]    <- a
      shocks_out[pos, ] <- eps_it[1, ]

      s <- sample.int(S, 1L, prob = P_dense[[a]][s, ])
      pos <- pos + 1L
    }
  }

  out <- data.table::data.table(
    sim_id   = sim_ids,
    period   = periods,
    state_id = states,
    action   = action_levels[actions]
  )
  if (isTRUE(return_shocks)) {
    for (k in seq_len(K)) {
      out[[paste0("shock_", k)]] <- shocks_out[, k]
    }
  }
  data.table::setattr(out, "shock_process", attr(shock_array, "shock_process"))
  data.table::setattr(out, "class", c("ddcm_sim", "data.table", "data.frame"))
  out
}
