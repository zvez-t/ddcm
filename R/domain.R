# Domain-specific DDC methods.
#
# These methods extend the "ddcm" class with econometric functionality beyond
# standard R generics: extracting the value function and policy rule from a
# fitted model, and re-estimating the model with modified settings.


# ── value_function ─────────────────────────────────────────────────────────────

#' Extract the value function from a fitted DDC model
#'
#' Returns the ex-ante value function \eqn{V(s)} or the choice-specific
#' (conditional) value functions \eqn{V_k(s)} stored in or derived from the
#' fitted model.
#'
#' @param object A `"ddcm"` object.
#' @param ...    Additional arguments passed to methods.
#'
#' @return See [value_function.ddcm()].
#' @export
value_function <- function(object, ...) UseMethod("value_function")

#' @rdname value_function
#'
#' @param which Character. `"ex_ante"` (default) returns the ex-ante value
#'   function \eqn{V(s) = E_\varepsilon[\max_a v_a(s) + \varepsilon_a]},
#'   which is the value stored directly in `object$V`.
#'   `"conditional"` returns the choice-specific value functions
#'   \eqn{V_k(s) = u_k(s) + \beta \sum_{s'} P_k(s,s')\,V(s')}.
#'
#' @return
#' * `which = "ex_ante"` — numeric vector of length S (infinite horizon) or
#'   S \eqn{\times} T matrix (finite horizon).
#' * `which = "conditional"` — S \eqn{\times} K matrix with action labels as
#'   column names (infinite horizon) or a list of T such matrices (finite
#'   horizon).
#'
#' @export
value_function.ddcm <- function(object,
                                which = c("ex_ante", "conditional"), ...) {
  which       <- match.arg(which)
  is_infinite <- identical(object$horizon, "infinite")

  if (which == "ex_ante") return(object$V)

  # Conditional value functions: V_k(s) = u_k(s) + beta * P_k %*% V
  S    <- object$state_space$n_states
  K    <- attr(object$P, "n_actions")
  al   <- as.character(attr(object$P, "action_levels"))
  util <- object$util_fn(object$theta, S, K)

  make_cond <- function(V_vec) {
    Vc <- matrix(0.0, S, K)
    for (k in seq_len(K)) {
      Vc[, k] <- util[, k] + object$beta * as.numeric(object$P[[k]] %*% V_vec)
    }
    colnames(Vc) <- al
    Vc
  }

  if (is_infinite) return(make_cond(object$V))

  # Finite horizon: one S x K matrix per period
  # Terminal period: no continuation value
  lapply(seq_len(object$horizon), function(t) {
    V_next <- if (t < object$horizon) object$V[, t + 1L] else numeric(S)
    make_cond(V_next)
  })
}


# ── policy_function ────────────────────────────────────────────────────────────

#' Extract the policy function from a fitted DDC model
#'
#' Returns either the full stochastic policy (conditional choice probabilities)
#' or the deterministic argmax policy for all states.
#'
#' @param object A `"ddcm"` object.
#' @param ...    Additional arguments passed to methods.
#'
#' @return See [policy_function.ddcm()].
#' @export
policy_function <- function(object, ...) UseMethod("policy_function")

#' @rdname policy_function
#'
#' @param type Character.
#'   * `"stochastic"` (default) — returns the S \eqn{\times} K CCP matrix
#'     (or a list of T matrices for finite horizon).
#'   * `"deterministic"` — returns a named character vector of length S giving
#'     the highest-probability action label for each state (or a list of T
#'     such vectors for finite horizon).
#'
#' @return
#' * `type = "stochastic"`: S \eqn{\times} K matrix or list of T matrices.
#' * `type = "deterministic"`: Named character vector or list of T vectors.
#'
#' @export
policy_function.ddcm <- function(object,
                                 type = c("stochastic", "deterministic"), ...) {
  type        <- match.arg(type)
  is_infinite <- identical(object$horizon, "infinite")
  al          <- as.character(attr(object$P, "action_levels"))

  label_ccp <- function(m) { colnames(m) <- al; m }
  label_det <- function(m) {
    idx <- max.col(m, ties.method = "first")
    structure(al[idx], names = paste0("s", seq_along(idx)))
  }

  if (type == "stochastic") {
    if (is_infinite) return(label_ccp(object$ccp))
    return(lapply(object$ccp, label_ccp))
  }

  # deterministic
  if (is_infinite) return(label_det(object$ccp))
  lapply(object$ccp, label_det)
}


# ── update ─────────────────────────────────────────────────────────────────────

#' Re-estimate a DDC model with modified arguments
#'
#' Re-evaluates the original `ddcm()` call with any supplied arguments
#' substituted. Requires that the data object named in the original call is
#' still available in the calling environment (standard R behaviour, identical
#' to [update.lm()]).
#'
#' By default, the current estimates are used as starting values
#' (`theta_init`) so the optimiser warm-starts from a good point.
#'
#' @param object   A `"ddcm"` object.
#' @param ...      Named arguments to override in the original `ddcm()` call.
#'   Common uses: `algorithm`, `beta`, `horizon`, `npl_iter`, `breaks`,
#'   `control`.
#' @param evaluate Logical. If `TRUE` (default) the updated call is evaluated
#'   and the new `"ddcm"` object returned. If `FALSE`, the updated (unevaluated)
#'   [call] is returned invisibly.
#'
#' @return A new `"ddcm"` object, or an unevaluated `call` if
#'   `evaluate = FALSE`.
#'
#' @examples
#' \dontrun{
#' fit_nfxp <- ddcm(choice ~ mileage_bin | t, data = dt, ...)
#' # Switch algorithm without rebuilding state space data
#' fit_ccp  <- update(fit_nfxp, algorithm = "ccp")
#' # Change discount factor
#' fit_b95  <- update(fit_nfxp, beta = 0.95)
#' }
#'
#' @importFrom stats update
#' @export
update.ddcm <- function(object, ..., evaluate = TRUE) {
  cl   <- object$call
  dots <- list(...)
  dots$evaluate <- NULL          # strip meta-argument from substitution list

  for (nm in names(dots)) cl[[nm]] <- dots[[nm]]

  # Warm-start from current estimates unless the user overrides theta_init
  if (is.null(dots$theta_init)) cl$theta_init <- object$theta

  if (!evaluate) return(invisible(cl))
  eval(cl, parent.frame())
}
