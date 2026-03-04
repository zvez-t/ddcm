# Estimation of empirical Markov transition matrices.
#
# estimate_transitions() counts observed (s, a, s') triples from consecutive
# panel observations and normalises them to conditional probabilities
# P(s' | s, a), returning one sparse dgCMatrix per action level.


#' Estimate empirical transition matrices from panel data
#'
#' @description
#' Counts state-to-state transitions conditional on each action level and
#' normalises to conditional probabilities:
#' \deqn{\hat{P}(s' \mid s, a) =
#'       \frac{\#(s,\, a,\, s')}{\#(s,\, a)}}
#'
#' The result is a named list of sparse [`Matrix::dgCMatrix`] objects, one per
#' unique action level, ready for use in Bellman iterations.
#'
#' @param dt         A `data.frame` or `data.table` containing at least
#'   `state_var` and `action_var` columns, plus optionally `id_var` /
#'   `time_var` for panel data.
#' @param state_var  Character scalar: integer state-index column (e.g. the
#'   `"state_id"` column produced by [build_state_space()]).
#'   Defaults to `"state_id"`.
#' @param action_var Character scalar: column of the discrete action taken.
#' @param id_var     Character scalar or `NULL`.  Panel unit identifier.
#'   When `NULL` the entire dataset is treated as a single time series.
#' @param time_var   Character scalar or `NULL`.  Integer time-index column.
#'   When non-`NULL`, only transitions between *consecutive* periods
#'   (gap `== 1`) are counted, preventing spurious cross-unit transitions.
#' @param n_states   Positive integer or `NULL`.  Dimension S of the returned
#'   matrices.  Defaults to `max(dt[[state_var]])`.
#'
#' @return A named list of S x S [`Matrix::sparseMatrix`] objects in
#'   `dgCMatrix` (compressed-column) format.  Names are the original action
#'   values coerced to character strings in sorted order.  The list carries
#'   three attributes:
#'   \describe{
#'     \item{`n_states`}{Integer scalar — S.}
#'     \item{`n_actions`}{Integer scalar — K.}
#'     \item{`action_levels`}{Original action values in sorted order.}
#'   }
#'
#' @seealso [build_state_space()], [discretize()], [impute_panel()]
#'
#' @examples
#' \dontrun{
#' library(data.table)
#' set.seed(1L)
#' dt <- data.table(
#'   id       = rep(1:20, each = 10),
#'   t        = rep(1:10, times = 20),
#'   state_id = sample(1:5, 200, replace = TRUE),
#'   action   = sample(0:1, 200, replace = TRUE)
#' )
#' P <- estimate_transitions(dt, action_var = "action",
#'                            id_var = "id", time_var = "t")
#' P[["0"]]   # 5x5 sparse transition matrix for action = 0
#' rowSums(P[["1"]])  # each observed row sums to 1
#' }
#'
#' @export
estimate_transitions <- function(dt,
                                  state_var  = "state_id",
                                  action_var,
                                  id_var     = NULL,
                                  time_var   = NULL,
                                  n_states   = NULL) {

  required <- c(state_var, action_var, id_var, time_var)  # NULLs dropped by c()
  dt <- check_data(dt, required = required)
  dt <- data.table::copy(dt)

  # Coerce state index to integer
  if (!is.integer(dt[[state_var]])) {
    dt[, (state_var) := as.integer(get(state_var))]
  }

  # Auto-detect S from data when not supplied
  if (is.null(n_states)) {
    n_states <- max(dt[[state_var]], na.rm = TRUE)
  } else {
    check_positive_integer(n_states, "n_states")
    n_states <- as.integer(n_states)
  }

  # ── Sort to establish temporal order ────────────────────────────────────────
  sort_cols <- c(id_var, time_var)           # c(NULL, ...) drops NULLs
  if (length(sort_cols) > 0L) data.table::setorderv(dt, sort_cols)

  # ── Lead (next-period) state ─────────────────────────────────────────────────
  # Group by id_var so the lead does not bleed across panel units.
  # When id_var is NULL, c(NULL) evaluates to NULL ⇒ no grouping.
  dt[, to_state   := data.table::shift(get(state_var), n = 1L, type = "lead"),
     by = c(id_var)]
  dt[, from_state := get(state_var)]

  # ── Guard against non-adjacent observations ──────────────────────────────────
  # Only count transitions where the next row is exactly one period ahead.
  # This safely handles unbalanced panels even after impute_panel().
  if (!is.null(time_var)) {
    dt[, time_diff := data.table::shift(get(time_var), n = 1L, type = "lead") -
                      get(time_var),
       by = c(id_var)]
    dt <- dt[time_diff == 1L]
    dt[, time_diff := NULL]
  }

  # Drop terminal observations (lead is NA at the end of each panel unit)
  dt <- dt[!is.na(to_state)]

  if (nrow(dt) == 0L) {
    stop_ddcm(
      "No valid (s, a, s') transitions found after filtering. ",
      "Verify that `id_var` and `time_var` are correct and that the panel ",
      "contains at least two consecutive time periods."
    )
  }

  # ── Map actions to sorted 1-indexed integer codes ────────────────────────────
  action_levels <- sort(unique(dt[[action_var]]))
  n_actions     <- length(action_levels)
  dt[, action_id := match(get(action_var), action_levels)]

  # ── Count (from, action, to) triples ─────────────────────────────────────────
  counts <- dt[, .(count = .N), by = .(from_state, action_id, to_state)]

  # ── Normalise to P(s' | s, a) ────────────────────────────────────────────────
  counts[, prob := count / sum(count), by = .(from_state, action_id)]

  # ── Build one sparse S x S matrix per action ─────────────────────────────────
  P <- vector("list", n_actions)
  names(P) <- as.character(action_levels)

  for (k in seq_len(n_actions)) {
    sub <- counts[action_id == k]

    if (nrow(sub) == 0L) {
      # Action present in action_var but no transitions recorded;
      # return an explicit zero matrix so downstream code can detect it.
      P[[k]] <- Matrix::sparseMatrix(
        i = integer(0L), j = integer(0L), x = numeric(0L),
        dims = c(n_states, n_states)
      )
    } else {
      P[[k]] <- Matrix::sparseMatrix(
        i    = sub$from_state,
        j    = sub$to_state,
        x    = sub$prob,
        dims = c(n_states, n_states)
      )
    }
  }

  structure(
    P,
    class         = c("ddcm_transition", "ddcm_transitions", "list"),
    n_states      = n_states,
    n_actions     = n_actions,
    action_levels = action_levels
  )
}


# ── S3 print method ───────────────────────────────────────────────────────────

#' Print a `ddcm_transition` object
#'
#' @param x   A `"ddcm_transition"` object returned by [estimate_transitions()].
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.ddcm_transition <- function(x, ...) {
  ns <- attr(x, "n_states")
  na <- attr(x, "n_actions")
  al <- attr(x, "action_levels")
  cat(sprintf(
    "<ddcm_transition>  S = %d states,  K = %d action(s): %s\n",
    ns, na, paste(al, collapse = ", ")
  ))
  for (k in seq_along(x)) {
    nnz      <- Matrix::nnzero(x[[k]])
    sparsity <- 1 - nnz / (ns^2)
    cat(sprintf(
      "  P[[%s]]  %dx%d dgCMatrix  nnz = %d  (%.1f%% sparse)\n",
      names(x)[[k]], ns, ns, nnz, 100 * sparsity
    ))
  }
  invisible(x)
}

#' @export
print.ddcm_transitions <- function(x, ...) {
  ns <- attr(x, "n_states")
  na <- attr(x, "n_actions")
  al <- attr(x, "action_levels")
  cat(sprintf(
    "<ddcm_transitions>  S = %d states,  K = %d action(s): %s\n",
    ns, na, paste(al, collapse = ", ")
  ))
  for (k in seq_along(x)) {
    nnz    <- Matrix::nnzero(x[[k]])
    sparsity <- 1 - nnz / (ns^2)
    cat(sprintf(
      "  P[[%s]]  %dx%d dgCMatrix  nnz = %d  (%.1f%% sparse)\n",
      names(x)[[k]], ns, ns, nnz, 100 * sparsity
    ))
  }
  invisible(x)
}
