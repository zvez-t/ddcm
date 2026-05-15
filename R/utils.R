# Input validation and shared helper functions.
# Every exported function in the package should call these early, before any
# computation, so that errors are thrown with informative messages.


# ── Error formatting ──────────────────────────────────────────────────────────

#' Throw a formatted ddcm error
#'
#' Wraps `stop()` with a consistent class and call-site suppression so that the
#' error message shown to the user starts at the top-level function (e.g.
#' `ddcm()`) rather than deep inside a helper.
#'
#' @param ...  Message pieces pasted together, followed by optional named fields
#'   attached to the condition object.
#' @param call The call object to attach.  Defaults to the grandparent call so
#'   the message points at the user-facing function, not this helper.
#' @param class Optional additional condition class(es), prepended before
#'   `"ddcm_error"`.
#'
#' @noRd
stop_ddcm <- function(..., call = sys.call(-1L), class = NULL) {
  dots <- list(...)
  dot_names <- names(dots)
  if (is.null(dot_names)) dot_names <- rep("", length(dots))
  named <- nzchar(dot_names)
  msg_parts <- dots[!named]
  fields <- dots[named]
  msg <- paste0(unlist(msg_parts, use.names = FALSE), collapse = "")
  cond <- structure(
    class = c(class, "ddcm_error", "error", "condition"),
    c(list(message = msg, call = call), fields)
  )
  stop(cond)
}


# ── Formula validation ────────────────────────────────────────────────────────

#' Validate a DDC model formula
#'
#' A valid DDC formula has the form:
#' `choice ~ state_var1 + state_var2 | time_var` (optional `| time_var` part)
#' or simply `choice ~ state_var1 + state_var2`.
#'
#' @param formula An R formula object.
#'
#' @return Invisibly returns a named list with elements:
#'   \describe{
#'     \item{`choice`}{Character scalar — the LHS variable name.}
#'     \item{`state_vars`}{Character vector — RHS state variable names.}
#'     \item{`time_var`}{Character scalar or `NULL` — optional time variable.}
#'   }
#' @noRd
check_formula <- function(formula) {
  if (!inherits(formula, "formula")) {
    stop_ddcm("`formula` must be an R formula object (e.g. choice ~ x1 + x2).")
  }

  if (length(formula) != 3L) {
    stop_ddcm(
      "`formula` must have a left-hand side specifying the choice variable ",
      "(e.g. choice ~ x1 + x2)."
    )
  }

  # Split on `|` to detect an optional time variable
  rhs <- formula[[3L]]
  time_var <- NULL

  if (is.call(rhs) && identical(as.character(rhs[[1L]]), "|")) {
    time_var  <- as.character(rhs[[3L]])
    state_rhs <- rhs[[2L]]
  } else {
    state_rhs <- rhs
  }

  state_vars <- all.vars(state_rhs)
  if (length(state_vars) == 0L) {
    stop_ddcm(
      "`formula` must include at least one state variable on the right-hand side."
    )
  }

  choice <- as.character(formula[[2L]])
  if (length(choice) != 1L || nchar(choice) == 0L) {
    stop_ddcm("`formula` left-hand side must be a single variable name.")
  }

  invisible(list(choice = choice, state_vars = state_vars, time_var = time_var))
}


# ── Data validation ───────────────────────────────────────────────────────────

#' Validate the input data for a DDC model
#'
#' @param data      A `data.frame` or `data.table`.
#' @param required  Character vector of column names that must be present.
#'
#' @return Invisibly returns a copy of `data` coerced to a `data.table`.
#' @noRd
check_data <- function(data, required = character()) {
  if (!is.data.frame(data)) {
    stop_ddcm("`data` must be a data.frame or data.table.")
  }

  missing_cols <- setdiff(required, names(data))
  if (length(missing_cols) > 0L) {
    stop_ddcm(
      "The following columns are required but missing from `data`: ",
      paste(missing_cols, collapse = ", "), "."
    )
  }

  if (nrow(data) == 0L) {
    stop_ddcm("`data` has zero rows.")
  }

  invisible(.as_dt_copy(data))
}

# Copy-safe coercion for exported user-data entry points.  `as.data.table()`
# returns data.table inputs by reference; taking a copy here prevents later
# `:=`, `set*()`, or keyed joins from mutating caller-owned objects.
.as_dt_copy <- function(data) {
  data.table::copy(data.table::as.data.table(data))
}


# ── Discount factor validation ────────────────────────────────────────────────

#' Validate the discount factor beta
#'
#' @param beta Numeric scalar. Must satisfy `0 <= beta < 1`.
#'
#' @return Invisibly returns `beta`.
#' @noRd
check_discount <- function(beta) {
  if (!is.numeric(beta) || length(beta) != 1L) {
    stop_ddcm("`beta` must be a single numeric value.")
  }
  if (is.na(beta) || beta < 0 || beta >= 1) {
    stop_ddcm("`beta` must satisfy 0 <= beta < 1. Got: ", beta, ".")
  }
  invisible(beta)
}


# ── Horizon validation ────────────────────────────────────────────────────────

#' Validate the planning horizon
#'
#' @param horizon Either the character string `"infinite"` or a positive
#'   integer specifying the number of periods.
#'
#' @return Invisibly returns the validated `horizon`.
#' @noRd
check_horizon <- function(horizon) {
  if (identical(horizon, "infinite")) {
    return(invisible(horizon))
  }

  if (!is.numeric(horizon) || length(horizon) != 1L) {
    stop_ddcm(
      '`horizon` must be a positive integer or the string "infinite". ',
      'Got: ', deparse(horizon), "."
    )
  }

  horizon <- as.integer(horizon)
  if (is.na(horizon) || horizon < 1L) {
    stop_ddcm('`horizon` must be a positive integer. Got: ', horizon, ".")
  }

  invisible(horizon)
}


# ── Positive integer helper ───────────────────────────────────────────────────

#' Assert that `x` is a single positive integer
#'
#' @param x     The value to check.
#' @param name  The argument name to include in the error message.
#'
#' @return Invisibly returns `as.integer(x)`.
#' @noRd
check_positive_integer <- function(x, name = deparse(substitute(x))) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 1L || x != round(x)) {
    stop_ddcm("`", name, "` must be a single positive integer. Got: ", deparse(x), ".")
  }
  invisible(as.integer(x))
}


# ── Algorithm name validation ─────────────────────────────────────────────────

#' Validate a utility function or specification
#'
#' Thin wrapper around [check_util_spec()] that accepts all three utility
#' specification styles — function, formula, or named list of formulas — and
#' throws a descriptive `"ddcm_error"` for anything else.  The actual
#' conversion to a standard function is deferred to [make_util_fn()], which
#' requires the state space and action levels that are not yet available at
#' early validation time.
#'
#' @param util_fn Object to validate.  Passed unchanged to [check_util_spec()].
#'
#' @return Invisibly returns the spec type string (`"function"`, `"formula"`,
#'   or `"list"`).
#' @noRd
check_util_fn <- function(util_fn) {
  invisible(check_util_spec(util_fn))
}


# ── Algorithm name validation ─────────────────────────────────────────────────

#' Validate the solver algorithm name
#'
#' @param algorithm Character scalar.  One of `"auto"`, `"nfxp"`, `"ccp"`,
#'   `"mpec"`, `"smm"`, `"gmm"`, or `"msl"`.
#'
#' @return Invisibly returns the lower-cased `algorithm` string.
#' @noRd
check_algorithm <- function(algorithm) {
  valid <- c("auto", "nfxp", "ccp", "mpec", "smm", "gmm", "msl",
             "npl_game", "bbl")
  algorithm <- tryCatch(
    match.arg(tolower(algorithm), valid),
    error = function(e) {
      stop_ddcm(
        '`algorithm` must be one of: ',
        paste(paste0('"', valid, '"'), collapse = ", "),
        '. Got: "', algorithm, '".'
      )
    }
  )
  invisible(algorithm)
}

# ── Robust Hessian inversion ──────────────────────────────────────────────────

# Invert a symmetric matrix that is expected to be positive-definite (e.g.,
# the Hessian of a negative log-likelihood at an optimum).
#
# Strategy:
#   1. Fast path:  exact  solve().  Returned when the result is finite.
#   2. Fallback:   eigendecomposition pseudoinverse.
#      - Eigenvalues below  tol_rel * max(|d|)  are treated as zero.
#      - The corresponding parameter directions receive NA in the returned
#        matrix and trigger a targeted warning naming those directions.
#   3. If *no* positive eigenvalue exists, returns NULL (caller falls back
#      to an all-NA matrix).
#
# par_names : character vector of length nrow(H) used in the warning message.
# tol_rel   : relative tolerance for eigenvalue truncation.
#
# Returns the (possibly pseudoinverse) variance-covariance matrix, or NULL.
.invert_hessian_robust <- function(H, par_names = NULL,
                                   tol_rel = sqrt(.Machine$double.eps)) {
  n <- nrow(H)
  if (is.null(par_names)) par_names <- paste0("par[", seq_len(n), "]")

  # -- Fast path -----------------------------------------------------------
  vc <- tryCatch(solve(H), error = function(e) NULL)
  if (!is.null(vc) && all(is.finite(vc))) return(vc)

  # -- Eigendecomposition pseudoinverse ------------------------------------
  eig <- tryCatch(eigen(H, symmetric = TRUE), error = function(e) NULL)
  if (is.null(eig)) return(NULL)

  d   <- eig$values
  tol <- max(abs(d)) * tol_rel

  if (!any(d > tol)) return(NULL)   # completely degenerate

  bad   <- d <= tol
  inv_d <- ifelse(bad, 0, 1 / d)
  vc    <- eig$vectors %*% diag(inv_d, n) %*% t(eig$vectors)

  if (any(bad)) {
    # For each degenerate eigenvector, identify which parameters load
    # heavily on it (|loading|^2 > 0.25 means |loading| > 0.5).
    null_vecs  <- eig$vectors[, bad, drop = FALSE]
    degenerate <- apply(null_vecs^2, 1L, max) > 0.25
    nms_bad    <- paste(par_names[degenerate], collapse = ", ")
    warning(
      "[ddcm] Information matrix is near-singular; standard errors for ",
      nms_bad, " are set to NA. ",
      "The model may be weakly identified in those directions. ",
      "Consider re-fitting with different starting values or tighter convergence."
    )
    vc[degenerate, ] <- NA_real_
    vc[, degenerate] <- NA_real_
  }

  vc
}

# ── Micro-pattern helpers (R0h) ───────────────────────────────────────────────

# Convert a ddcm_transitions list to a list of dense base-R matrices with
# row-normalisation.  Used by Bellman accelerators that need per-row indexing
# (SOR, randomised async, multigrid) and anywhere dense P is required.
#
# Rows that sum to zero (absorbing / padded states) are replaced with uniform
# 1/K weights so that downstream code never divides by zero.
.as_dense_P <- function(P, normalize = TRUE,
                        zero = c("uniform", "error", "keep")) {
  zero <- match.arg(zero)
  lapply(unclass(P), function(m) {
    d <- as.matrix(m)
    if (!isTRUE(normalize)) return(d)

    rs <- rowSums(d)
    zero_rows <- rs == 0
    if (any(zero_rows)) {
      if (identical(zero, "error")) {
        stop_ddcm("Transition matrix contains zero-probability rows.")
      }
      if (identical(zero, "uniform")) {
        d[zero_rows, ] <- 1.0 / ncol(d)
        rs <- rowSums(d)
      }
    }

    if (identical(zero, "keep")) {
      nz <- rs != 0
      d[nz, ] <- d[nz, , drop = FALSE] / rs[nz]
      d
    } else {
      d / rowSums(d)
    }
  })
}

# Dense transition matrices in cumulative-probability form for inverse-CDF
# simulation.  Zero rows inherit the same explicit policy as `.as_dense_P()`.
.as_cum_P <- function(P, normalize = TRUE,
                      zero = c("uniform", "error", "keep")) {
  lapply(.as_dense_P(P, normalize = normalize, zero = zero), function(m) {
    t(apply(m, 1L, cumsum))
  })
}

# Dense log-transition matrices for filtering/decoding code.  Exact zeros map
# to `zero_log` rather than `-Inf` by default so downstream sums stay finite.
.as_log_dense_P <- function(P, zero_log = -1e300, normalize = TRUE,
                            zero = c("uniform", "error", "keep")) {
  lapply(.as_dense_P(P, normalize = normalize, zero = zero), function(m) {
    out <- m
    out[] <- ifelse(out > 0, log(out), zero_log)
    out
  })
}

# Preserve and restore the caller's RNG state around seeded package code.
.ddcm_seed_guard <- function(seed) {
  if (is.null(seed)) return(function() invisible(NULL))

  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv,
                                inherits = FALSE) else NULL
  set.seed(seed)

  function() {
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
    invisible(NULL)
  }
}

.validate_solver_result <- function(x, required = c("theta", "loglik",
                                                    "converged", "V", "ccp")) {
  missing <- setdiff(required, names(x))
  if (length(missing) > 0L) {
    stop_ddcm(
      "Solver result is missing required field(s): ",
      paste(missing, collapse = ", "), "."
    )
  }
  invisible(x)
}

.validate_ddcm_fit <- function(x) {
  .validate_solver_result(
    x,
    required = c("theta", "loglik", "converged", "V", "ccp", "P",
                 "state_space", "inner")
  )
  if (!inherits(x$P, "ddcm_transitions")) {
    stop_ddcm("`P` must be a `ddcm_transitions` object.")
  }
  invisible(x)
}

# Numerically stable row-wise softmax for an S x K value matrix v.
# Returns an S x K matrix of non-negative rows that sum to 1.
.softmax_rows <- function(v) {
  rm <- apply(v, 1L, max)
  ev <- exp(v - rm)
  ev / rowSums(ev)
}

# Element-wise safe log: floors values at machine epsilon before taking log,
# preventing -Inf from exact zeros in probability vectors / CCP matrices.
.safe_log <- function(x) log(pmax(x, .Machine$double.eps))

# Extract the nlminb 'scale' argument and strip it from the control list.
# nlminb() takes 'scale' as a *separate* argument, not via 'control'.  Users
# may supply it in control for convenience; this helper moves it out.
# Falls back to pmax(abs(theta), 1e-4) when not supplied, so all parameters
# are optimised on their natural scale (avoids false-convergence code 8 when
# parameters span very different orders of magnitude).
.extract_nlminb_scale <- function(theta, control) {
  scale          <- control$scale
  control$scale  <- NULL
  if (is.null(scale)) scale <- pmax(abs(theta), 1e-4)
  list(scale = scale, control = control)
}
