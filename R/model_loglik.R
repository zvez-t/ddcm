# Shared model-likelihood core helpers (Refactoring R0b)
#
# These three internal functions are the canonical implementation of the
# util -> Bellman -> CCP -> log-lik pipeline that was previously duplicated
# across nfxp_solve(), nfxp_solve_joint(), vcov.ddcm(), mixture.R, and others.
#
# .as_dense_P(P)      -- sparse/S4 → dense transition list
# .solve_model(...)   -- theta → util → Bellman → {ccp, V, EV, P_used}
# .obs_loglik(...)    -- ccp + obs indices → per-observation log-probs


# ── .as_dense_P ───────────────────────────────────────────────────────────────

#' Convert a \code{ddcm_transitions} object to a list of dense matrices
#'
#' Replaces the repeated \code{lapply(P, as.matrix)} /
#' \code{lapply(unclass(P), as.matrix)} pattern throughout the codebase.
#' Strips the S3 class wrapper before coercion so both \code{dgCMatrix}
#' (sparse) and plain \code{matrix} inputs are handled correctly and without
#' spurious S4 method overhead.
#'
#' @param P A \code{"ddcm_transitions"} object, or any list of matrices.
#' @return A plain (unclassed) list of dense \code{matrix} objects, one per
#'   action.
#' @keywords internal
.as_dense_P <- function(P) {
  lapply(unclass(P), as.matrix)
}


# ── .solve_model ──────────────────────────────────────────────────────────────

#' Solve the Bellman equation for a given parameter vector
#'
#' Implements the canonical \emph{util → Bellman → CCP} pipeline shared by
#' all NFXP-family solvers and their vcov/Hessian re-evaluations.  Returns
#' \code{NULL} (rather than throwing) on any evaluation error so callers can
#' safely return a large penalty value.
#'
#' For joint models (\code{gamma} and \code{transition_model} are both
#' non-\code{NULL}), the transition matrix is first rebuilt via
#' [build_P_from_gamma()] before the Bellman solve.
#'
#' @param theta       Numeric parameter vector.
#' @param util_fn     Utility closure \code{function(theta, S, K)}.
#' @param P           A \code{"ddcm_transitions"} object.
#' @param beta        Discount factor.
#' @param S,K         State and action counts (integers).
#' @param opts        A [bellman_opts()] object controlling the inner loop.
#' @param gamma       Optional numeric vector of transition parameters.
#'   Ignored when \code{transition_model} is \code{NULL}.
#' @param transition_model Optional \code{"ddcm_transition_model"} from
#'   [new_transition_model()].
#' @param action_levels Optional character vector of action labels.  Required
#'   when \code{gamma} is non-\code{NULL}.
#' @param error_sep   Logical.  \code{TRUE} (default) for additive-separable
#'   utility; \code{FALSE} activates the non-separable MSL path.
#' @param n_sim_draws Positive integer.  Monte-Carlo draws for the MSL path.
#'   Ignored when \code{error_sep = TRUE}.
#' @param shock_process Optional shock-process specification for the MSL path.
#'
#' @return A named list with elements \code{ccp} (S × K CCP matrix),
#'   \code{V} (length-S value function), \code{EV} (S × K expected
#'   continuation values), \code{bel} (full [bellman_operator()] output), and
#'   \code{P_used} (the transition object actually used — after any
#'   gamma-based rebuild).  Returns \code{NULL} on any failure (bad
#'   \code{util_fn}, Bellman non-convergence, or failed
#'   [build_P_from_gamma()] call).
#' @param V_init   Optional numeric vector of length S used to warm-start the
#'   Bellman solver.  `NULL` (default) cold-starts from zero.
#' @keywords internal
.solve_model <- function(theta, util_fn, P, beta, S, K, opts,
                         gamma = NULL, transition_model = NULL,
                         action_levels = NULL,
                         error_sep = TRUE, n_sim_draws = 500L,
                         shock_process = NULL,
                         V_init = NULL) {
  # Optionally rebuild transitions from a parametric model
  P_used <- if (!is.null(transition_model) && !is.null(gamma)) {
    tryCatch(
      build_P_from_gamma(transition_model, gamma, S, K, action_levels),
      error = function(e) NULL
    )
  } else {
    P
  }
  if (is.null(P_used)) return(NULL)

  # Evaluate utility matrix
  util <- tryCatch(
    .base_util_from_fn(util_fn, theta, S, K),
    error = function(e) NULL
  )
  if (is.null(util)) return(NULL)

  # Build the C++ prebuilt transition cache once per call so the S4 slot
  # parsing of the dgCMatrix happens exactly once per NLL evaluation rather
  # than once per Bellman iteration per NLL evaluation.
  P_prebuilt <- .ddcm_prebuilt_transitions(P_used)
  V_start    <- if (!is.null(V_init)) V_init else rep(0.0, S)

  # Solve Bellman equation
  bel <- tryCatch(
    .bellman_operator_prebuilt(
      prebuilt      = P_prebuilt,
      util          = util,
      P             = P_used,
      beta          = beta,
      V             = V_start,
      opts          = opts,
      error_sep     = error_sep,
      n_sim_draws   = n_sim_draws,
      shock_process = shock_process,
      util_fn       = util_fn,
      theta         = theta),
    error = function(e) NULL
  )
  if (is.null(bel)) return(NULL)

  list(ccp = bel$ccp, V = bel$V, EV = bel$EV, bel = bel, P_used = P_used)
}


# ── vcov helpers ─────────────────────────────────────────────────────────────
#
# These three helpers eliminate the repeated optimHess + solve / na_mat
# pattern that previously appeared independently in vcov.ddcm(),
# vcov.ddcm_ccp(), and vcov.ddcm_mixture().

# Return an n×n NA matrix with dimnames set to par_names.
.na_vcov <- function(n, par_names = NULL) {
  if (is.null(par_names)) par_names <- paste0("par[", seq_len(n), "]")
  m <- matrix(NA_real_, n, n)
  dimnames(m) <- list(par_names, par_names)
  m
}

# Numerically invert the observed information matrix at theta.
# Returns a named p×p covariance matrix, or .na_vcov() if the Hessian
# cannot be computed or inverted.
.compute_vcov <- function(theta, nll_fn, par_names = NULL) {
  n <- length(theta)
  if (is.null(par_names)) par_names <- names(theta)
  if (is.null(par_names)) par_names <- paste0("par[", seq_len(n), "]")
  H <- tryCatch(
    stats::optimHess(theta, nll_fn),
    error = function(e) {
      warning("[ddcm] Hessian computation failed: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(H)) return(.na_vcov(n, par_names))
  vc <- .invert_hessian_robust(H, par_names = par_names)
  if (is.null(vc)) return(.na_vcov(n, par_names))
  dimnames(vc) <- list(par_names, par_names)
  vc
}

# Build a coefficient table (data.frame) with Estimate, and optionally
# Std. Error, z value, and Pr(>|z|) columns when vc is non-NULL and
# has non-negative diagonal entries.
.format_coef_table <- function(theta, vc, par_names = NULL) {
  if (is.null(par_names)) par_names <- names(theta)
  if (is.null(par_names)) par_names <- paste0("par[", seq_along(theta), "]")
  tbl <- data.frame(Estimate = theta, row.names = par_names,
                    stringsAsFactors = FALSE)
  if (!is.null(vc) && !anyNA(diag(vc)) && all(diag(vc) >= 0)) {
    se <- sqrt(diag(vc))
    z  <- theta / se
    p  <- 2 * stats::pnorm(-abs(z))
    tbl$`Std. Error` <- se
    tbl$`z value`    <- z
    tbl$`Pr(>|z|)`   <- p
  }
  tbl
}


# ── .obs_loglik ───────────────────────────────────────────────────────────────

#' Per-observation choice log-likelihoods
#'
#' Extracts the log conditional choice probability for each observed
#' (state, action) pair.  This is the innermost kernel of every NLL closure
#' in the DDC solvers — the one-liner that was previously written out
#' independently in six places.
#'
#' @param ccp   S × K matrix of conditional choice probabilities, as returned
#'   by [bellman_operator()] or [ccp_policy_value()].
#' @param obs_s Integer vector of observed state indices (1-indexed, length N).
#' @param obs_a Integer vector of observed action indices (1-indexed, length N).
#' @return Numeric vector of length \code{N}.  Element \code{i} equals
#'   \code{log(max(ccp[obs_s[i], obs_a[i]], .Machine$double.eps))}.
#' @keywords internal
.obs_loglik <- function(ccp, obs_s, obs_a) {
  .safe_log(ccp[cbind(obs_s, obs_a)])
}
