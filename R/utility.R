# Utility function specification helpers.
#
# Implements three styles for specifying per-period flow utilities in DDC models:
#
#   1. Function  — function(theta, S, K) -> matrix(S, K)          (existing)
#   2. Formula   — ~ term1 + term2 applied to the state-action table (new)
#   3. List      — named list of per-action formulas               (new)
#
# The main user-facing function is make_util_fn().  It accepts any of the three
# styles and always returns a standard function(theta, S, K) closure ready to
# plug into nfxp_solve(), ccp_solve(), or bellman_operator().


# ── Spec type detection ───────────────────────────────────────────────────────

#' Validate a utility specification
#'
#' Checks whether `util_spec` is one of the three recognised utility
#' specification styles and returns a character label.  Throws a
#' `"ddcm_error"` for anything else.
#'
#' @param util_spec Object to classify.  Must be one of:
#'   \describe{
#'     \item{Function}{`function(theta, S, K)` returning an S × K matrix.}
#'     \item{Formula}{A single `formula` object whose RHS describes a linear
#'       utility in terms of state features and action indicators.}
#'     \item{Named list}{A named list of formulas, one per action, applied
#'       to the state-feature table only.}
#'   }
#' @return Character scalar: `"function"`, `"formula"`, or `"list"`.
#' @keywords internal
check_util_spec <- function(util_spec) {
  if (is.function(util_spec)) return("function")

  if (inherits(util_spec, "formula")) return("formula")

  if (is.list(util_spec) &&
      length(util_spec) > 0L &&
      !is.null(names(util_spec)) &&
      all(vapply(util_spec, inherits, logical(1L), "formula"))) {
    return("list")
  }

  stop_ddcm(
    "`util_fn` must be one of:\n",
    "  (1) a function:              function(theta, S, K) -> matrix(S, K)\n",
    "  (2) a formula:               ~ term1 + term2  (applied to the ",
    "state-action table)\n",
    "  (3) a named list of formulas: list(action1 = ~ ..., action2 = ~ ...)"
  )
}


# ── Internal helpers ──────────────────────────────────────────────────────────

#' Build the expanded state-action data frame
#'
#' Produces a `data.frame` with `S * K` rows: `S` rows per action, ordered
#' action-first (rows 1:S = action 1, rows (S+1):(2S) = action 2, …).
#'
#' State feature columns are taken from `state_space$states`, excluding the
#' internal `n_obs` and `state_id` bookkeeping columns.  One integer
#' indicator column (0/1) is appended for each action, named by the
#' corresponding `action_levels` entry.
#'
#' @param state_space  List returned by [build_state_space()].
#' @param action_levels Character vector of action labels.
#'
#' @return A `data.frame` with `S * K` rows.
#' @keywords internal
.make_state_action_df <- function(state_space, action_levels) {
  states     <- state_space$states
  drop_cols  <- intersect(names(states), c("n_obs", "state_id"))
  state_cols <- setdiff(names(states), drop_cols)

  if (length(state_cols) == 0L) {
    stop_ddcm(
      "The state space has no feature columns to use in a utility formula. ",
      "Ensure your model has at least one state variable."
    )
  }

  S <- nrow(states)
  K <- length(action_levels)

  # Repeat state rows K times (one block per action)
  feat_df <- as.data.frame(states[rep(seq_len(S), times = K), state_cols,
                                   with = FALSE])

  # Append action indicator columns (named by action level)
  for (k in seq_along(action_levels)) {
    ak_name <- as.character(action_levels[k])
    indicator <- integer(S * K)
    indicator[((k - 1L) * S + 1L):(k * S)] <- 1L
    feat_df[[ak_name]] <- indicator
  }

  feat_df
}


#' Clean model-matrix column names
#'
#' Renames `(Intercept)` → `intercept` so users can refer to the constant
#' term via a simple unquoted name in `theta_init`.
#'
#' @param X A numeric matrix (output of [stats::model.matrix()]).
#' @return `X` with possibly renamed columns.
#' @keywords internal
.clean_model_colnames <- function(X) {
  colnames(X) <- sub("^\\(Intercept\\)$", "intercept", colnames(X))
  X
}


#' Verify that all model-matrix columns are present in theta
#'
#' @param col_names  Character vector of model-matrix column names.
#' @param theta_names Character vector of names from `theta_init`.
#' @param spec_type   Character scalar for the error message context.
#' @return Invisibly `TRUE`.
#' @keywords internal
.check_util_colnames <- function(col_names, theta_names, spec_type) {
  if (is.null(theta_names)) {
    stop_ddcm(
      "Formula and list utility specifications require a *named* `theta_init` ",
      "vector.  Provide names matching the design-matrix columns, e.g. ",
      '`theta_init = c(mileage_bin = -0.5, intercept = -5.5)`.'
    )
  }

  unknown <- setdiff(col_names, theta_names)
  if (length(unknown) > 0L) {
    stop_ddcm(
      "Utility formula produces design-matrix column(s) not found in ",
      "`names(theta_init)`: ",
      paste(unknown, collapse = ", "), ".\n",
      "Either rename the corresponding element(s) in `theta_init` to match, ",
      "or adjust the formula.\n",
      "Column names produced by the formula: ",
      paste(col_names, collapse = ", "), "."
    )
  }

  invisible(TRUE)
}


# ── Main exported function ────────────────────────────────────────────────────

#' Convert a utility specification to a standard function closure
#'
#' @description
#' Accepts any of the three utility specification styles supported by `ddcm()`
#' and always returns a plain `function(theta, S, K)` closure that returns an
#' \eqn{S \times K} numeric matrix of per-period utilities.
#'
#' **Specification styles:**
#'
#' 1. **Function** — `function(theta, S, K)` returning an `S × K` matrix.
#'    Returned as-is; no transformation is applied.
#'
#' 2. **Linear formula** — a single `formula` object such as
#'    `~ 0 + miles_bin:maintain + replace`.
#'    * `make_util_fn()` constructs an *expanded state-action table* with
#'      `S * K` rows by stacking `S` copies of the state-space feature table
#'      (one per action) and appending one integer 0/1 indicator column per
#'      action, named by the action level.
#'    * [stats::model.matrix()] is called on this table with the supplied
#'      formula to produce a design matrix \eqn{X} of size `S * K × p`.
#'    * The `(Intercept)` column is renamed to `intercept`.
#'    * Utility is \eqn{U = \text{matrix}(X \theta, S, K)}, where \eqn{\theta}
#'      is indexed by `colnames(X)`.
#'
#' 3. **Named list of per-action formulas** — a named list such as
#'    `list(maintain = ~ 0 + miles_bin, replace = ~ 1)`.
#'    * Names must exactly match `action_levels`.
#'    * Each formula is applied to the `S`-row state-feature table.
#'    * `(Intercept)` columns are renamed to `intercept`.
#'    * Utility for action `k` is \eqn{X_k \theta}, where \eqn{\theta} is
#'      indexed by `colnames(X_k)`.
#'
#' @section Naming convention for theta:
#' For formula and list specs, `theta_init` **must** be a named numeric
#' vector.  The names must match the column names produced by
#' [stats::model.matrix()] after the `(Intercept)` → `intercept` renaming.
#' Typical column names: raw variable names (e.g. `miles_bin`), interaction
#' names separated by `:` (e.g. `miles_bin:maintain`), and `intercept` for a
#' constant term.
#'
#' @param util_spec     Utility specification: a function, formula, or named
#'   list of formulas.
#' @param state_space   The list returned by [build_state_space()].  Contains
#'   the `states` data.table used to extract feature columns.
#' @param theta_names   Character vector of parameter names, typically
#'   `names(theta_init)`.  Required for formula and list specs.
#' @param action_levels Character vector of action level labels, typically
#'   `attr(P, "action_levels")` from the transitions object.
#'
#' @return A function with signature `function(theta, S, K)` returning an
#'   `S × K` numeric matrix.  The function has an attribute
#'   `"util_spec_type"` (one of `"function"`, `"formula"`, `"list"`) so the
#'   original style can be identified later.
#'
#' @examples
#' \dontrun{
#' # Per-action list spec for the bus example
#' ss <- build_state_space(dt, state_vars = "miles_bin")
#'
#' util_list <- list(
#'   maintain = ~ 0 + miles_bin,   # theta["miles_bin"] * state_index
#'   replace  = ~ 1                 # theta["intercept"] (constant)
#' )
#' theta_init <- c(miles_bin = -0.5, intercept = -5.5)
#'
#' util_fn <- make_util_fn(util_list, ss,
#'                         theta_names = names(theta_init),
#'                         action_levels = c("maintain", "replace"))
#' util_fn(theta_init, S = ss$n_states, K = 2L)
#' }
#'
#' @seealso [ddcm()], [bellman_operator()]
#' @export
make_util_fn <- function(util_spec, state_space, theta_names, action_levels) {
  spec_type <- check_util_spec(util_spec)

  # ── (1) Function: return as-is ─────────────────────────────────────────────
  if (spec_type == "function") {
    attr(util_spec, "util_spec_type") <- "function"
    return(util_spec)
  }

  # ── Shared setup for formula / list specs ──────────────────────────────────
  if (is.null(theta_names)) {
    stop_ddcm(
      "Formula and list utility specifications require a *named* `theta_init` ",
      "vector.  Provide names matching the design-matrix columns."
    )
  }

  states    <- state_space$states
  drop_cols <- intersect(names(states), c("n_obs", "state_id"))
  S_cols    <- setdiff(names(states), drop_cols)
  K         <- length(action_levels)
  state_df  <- as.data.frame(states[, S_cols, with = FALSE])

  # ── (2) Single formula: applied to the state-action table ─────────────────
  if (spec_type == "formula") {
    # Check that action level names don't shadow state feature names
    ak_chars <- as.character(action_levels)
    clashes  <- intersect(ak_chars, S_cols)
    if (length(clashes) > 0L) {
      stop_ddcm(
        "Action level name(s) clash with state feature column name(s): ",
        paste(clashes, collapse = ", "), ". ",
        "Rename the conflicting state variable(s) or action level(s)."
      )
    }

    sa_df <- .make_state_action_df(state_space, action_levels)
    X     <- .clean_model_colnames(
      stats::model.matrix(util_spec, data = sa_df)
    )
    .check_util_colnames(colnames(X), theta_names, spec_type)

    # Capture by value for the closure
    col_names <- colnames(X)
    # Note: matrix() fills column-major, so rows 1:S become column 1,
    # rows (S+1):(2S) become column 2, which matches our action ordering.
    fn <- function(theta, S, K) {
      matrix(as.numeric(X %*% theta[col_names]), nrow = S, ncol = K)
    }
    attr(fn, "util_spec_type") <- "formula"
    return(fn)
  }

  # ── (3) Named list of per-action formulas ──────────────────────────────────
  if (spec_type == "list") {
    ak_chars  <- as.character(action_levels)
    spec_names <- names(util_spec)

    if (!setequal(spec_names, ak_chars)) {
      stop_ddcm(
        "Names of the `util_fn` list must exactly match the action levels ",
        "in the data: ", paste(ak_chars, collapse = ", "), ".\n",
        "Got: ", paste(spec_names, collapse = ", "), "."
      )
    }

    # Build one model matrix per action (S rows each)
    X_list         <- vector("list", K)
    col_names_list <- vector("list", K)

    for (k in seq_len(K)) {
      ak  <- ak_chars[k]
      X_k <- .clean_model_colnames(
        stats::model.matrix(util_spec[[ak]], data = state_df)
      )
      .check_util_colnames(colnames(X_k), theta_names, spec_type)
      X_list[[k]]         <- X_k
      col_names_list[[k]] <- colnames(X_k)
    }

    fn <- function(theta, S, K) {
      U <- matrix(0.0, nrow = S, ncol = K)
      for (k in seq_len(K)) {
        U[, k] <- as.numeric(X_list[[k]] %*% theta[col_names_list[[k]]])
      }
      U
    }
    attr(fn, "util_spec_type") <- "list"
    return(fn)
  }

  # Should never reach here
  stop_ddcm("Unrecognised util_spec type (internal error).")  # nocov
}
