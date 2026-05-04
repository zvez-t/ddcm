# State space construction and panel imputation.
#
# Pipeline:
#   1. discretize()        – bin continuous variables onto a finite grid.
#   2. build_state_space() – assign a stable integer state_id to every unique
#                            combination of discrete state variables.
#   3. impute_panel()      – fill gaps in an unbalanced panel by linear
#                            interpolation.


# ── 1. Discretisation ─────────────────────────────────────────────────────────

#' Bin continuous state variables onto a finite grid
#'
#' @description
#' Adds an integer column `\{col\}_bin` to `dt` for each element of `cols`.
#' Breakpoints may be specified as an explicit cut-vector **or** as a single
#' positive integer requesting that many equal-frequency (quantile) bins.
#'
#' @param dt             A `data.frame` or `data.table`.
#' @param cols           Character vector of column names to discretise.
#' @param breaks         Named list.  Each element must match a name in `cols`
#'   and be one of:
#'   \describe{
#'     \item{integer `>= 2`}{Number of quantile-based bins. Breakpoints are
#'       computed via [stats::quantile()] on the non-missing values.}
#'     \item{numeric vector of length `>= 2`}{Explicit boundary cutpoints
#'       passed directly to [base::cut()].}
#'   }
#' @param include_lowest Logical. Passed to [base::cut()]. Defaults to `TRUE`.
#' @param right          Logical. Passed to [base::cut()]. Defaults to `TRUE`.
#'
#' @return A copy of `dt` (as a `data.table`) with additional `\{col\}_bin`
#'   integer columns.  Bin codes are 1-indexed; `NA` indicates a value that
#'   falls outside the supplied breakpoints.
#'
#' @examples
#' \dontrun{
#' library(data.table)
#' dt <- data.table(mileage = c(0, 50, 100, 150, 200))
#' discretize(dt, cols = "mileage", breaks = list(mileage = 5L))
#' }
#'
#' @export
discretize <- function(dt, cols, breaks, include_lowest = TRUE, right = TRUE) {
  dt <- check_data(dt, required = cols)

  for (col in cols) {
    brk  <- breaks[[col]]
    vals <- dt[[col]]

    if (is.null(brk)) {
      stop_ddcm(
        "No break specification found for column '", col, "' in `breaks`. ",
        "Every element of `cols` must have a matching entry in `breaks`."
      )
    }
    if (!is.numeric(vals)) {
      stop_ddcm("Column '", col, "' must be numeric to discretize.")
    }

    # Single integer → quantile-based equal-frequency bins
    if (is.numeric(brk) && length(brk) == 1L &&
        !is.na(brk) && brk == round(brk) && brk >= 2L) {

      n_bins <- as.integer(brk)
      probs  <- seq(0, 1, length.out = n_bins + 1L)
      brk    <- unique(stats::quantile(vals, probs = probs, na.rm = TRUE))

      if (length(brk) < 2L) {
        stop_ddcm(
          "Column '", col, "' has too few unique values to form ",
          n_bins, " bins. Consider using fewer bins or explicit cutpoints."
        )
      }

    } else if (!is.numeric(brk) || length(brk) < 2L) {
      stop_ddcm(
        "breaks[['", col, "']] must be an integer >= 2 (number of quantile bins) ",
        "or a numeric vector of at least 2 cutpoints."
      )
    }

    bin_col <- paste0(col, "_bin")
    dt[, (bin_col) := as.integer(
      cut(vals, breaks = brk, labels = FALSE,
          include.lowest = include_lowest, right = right)
    )]
  }

  dt[]  # Materialise for print method
}


# ── 2. State Space ─────────────────────────────────────────────────────────────

#' Build a discrete state space index
#'
#' @description
#' Enumerates all unique combinations of the specified state variables in `dt`,
#' assigns each a stable 1-indexed `state_id`, and merges that key back into
#' the data.  States are ordered lexicographically by `state_vars` so the
#' mapping is reproducible across runs.
#'
#' @param dt          A `data.frame` or `data.table`.
#' @param state_vars  Character vector of column names that define the state.
#' @param min_obs     Non-negative integer.  State cells with fewer than
#'   `min_obs` observations are excluded from the index; their rows receive
#'   `state_id = NA` in the returned data.  Defaults to `0L` (keep all).
#'
#' @return A named list with three elements:
#' \describe{
#'   \item{`states`}{`data.table` with one row per unique (included) state.
#'     Columns: `state_vars`, `n_obs` (observation count), `state_id`.}
#'   \item{`data`}{`data.table` — original data with `state_id` and `n_obs`
#'     merged in.  Rows in excluded states have `state_id = NA`.}
#'   \item{`n_states`}{Integer scalar: total number of states in the index.}
#' }
#'
#' @examples
#' \dontrun{
#' library(data.table)
#' dt <- data.table(
#'   x_bin = c(1L, 1L, 2L, 2L, 3L),
#'   y_bin = c(1L, 2L, 1L, 2L, 1L)
#' )
#' ss <- build_state_space(dt, state_vars = c("x_bin", "y_bin"))
#' ss$states
#' ss$n_states
#' }
#'
#' @export
build_state_space <- function(dt, state_vars, min_obs = 0L) {
  dt <- check_data(dt, required = state_vars)

  if (!is.numeric(min_obs) || length(min_obs) != 1L ||
      is.na(min_obs) || min_obs < 0L || min_obs != round(min_obs)) {
    stop_ddcm("`min_obs` must be a non-negative integer.")
  }
  min_obs <- as.integer(min_obs)

  # Count observations per unique state combination
  states <- dt[, .(n_obs = .N), by = c(state_vars)]

  # Lexicographic ordering → stable, human-readable state_id
  data.table::setorderv(states, state_vars)

  # Optionally filter sparse states
  if (min_obs > 0L) {
    n_dropped <- sum(states$n_obs < min_obs)
    if (n_dropped > 0L) {
      message(
        "build_state_space: dropping ", n_dropped, " state(s) with fewer than ",
        min_obs, " observation(s)."
      )
      states <- states[n_obs >= min_obs]
    }
  }

  # Assign contiguous 1-indexed identifiers after any filtering.
  # Use a temporary name to avoid a collision when one of the state_vars is
  # already called "state_id" (the standard output column of this function).
  # Without this, states[, state_id := .I] overwrites the original state_id
  # values before the join, causing from/to indices in estimate_transitions()
  # to exceed n_states and triggering a sparseMatrix dims error.
  states[, .new_state_id. := .I]

  # Right-join: keep every original row; unmatched rows (excluded states)
  # receive .new_state_id. = NA and n_obs = NA.
  state_lookup <- states[, c(state_vars, ".new_state_id.", "n_obs"), with = FALSE]
  dt <- state_lookup[dt, on = state_vars]   # right-join: all dt rows preserved

  # Promote the new compact index to the canonical "state_id" column.
  # Remove any pre-existing state_id: either the original state variable column
  # (when state_vars includes "state_id") or the "i.state_id" suffix that
  # data.table adds when the right table has a same-named non-key column.
  if ("i.state_id" %in% names(dt)) dt[, i.state_id   := NULL]
  if ("state_id"   %in% names(dt)) dt[, state_id     := NULL]
  data.table::setnames(dt,     ".new_state_id.", "state_id")
  data.table::setnames(states, ".new_state_id.", "state_id")

  structure(
    list(
      states   = states,
      data     = dt,
      n_states = nrow(states)
    ),
    class = "ddcm_space"
  )
}


# ── ddcm_space S3 method ───────────────────────────────────────────────────────

#' Print a discretised state space
#'
#' @param x   A `"ddcm_space"` object returned by [build_state_space()].
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.ddcm_space <- function(x, ...) {
  sv <- setdiff(names(x$states), c("n_obs", "state_id"))
  cat(sprintf("<ddcm_space>  %d state(s)  |  variables: %s\n",
              x$n_states, paste(sv, collapse = ", ")))
  cat(sprintf("  Obs per state: min = %d,  max = %d\n",
              min(x$states$n_obs), max(x$states$n_obs)))
  invisible(x)
}


# ── 3. Panel Imputation ───────────────────────────────────────────────────────

#' Impute missing time periods in an unbalanced panel
#'
#' @description
#' Detects gaps in the integer time sequence within each panel unit, inserts
#' the missing rows, and linearly interpolates all numeric columns across the
#' gaps using [stats::approx()] with `rule = 2` (constant extrapolation beyond
#' the observed time range of each unit).
#'
#' Non-numeric columns receive `NA` for imputed rows and are not interpolated.
#'
#' @section Limitations:
#' Only integer-valued, unit-step (`step = 1`) time sequences are supported.
#' Rescale other time variables to integers before calling this function.
#'
#' @param dt       A `data.frame` or `data.table`.
#' @param id_var   Character scalar: column name identifying panel units.
#' @param time_var Character scalar: column name of the integer time index.
#' @param method   Interpolation method passed to [stats::approx()].
#'   Currently only `"linear"` is supported.
#'
#' @return A balanced `data.table` with all (id, time) combinations present.
#'   Newly inserted rows have `NA` for non-numeric columns and interpolated
#'   values for numeric columns.
#'
#' @examples
#' \dontrun{
#' library(data.table)
#' dt <- data.table(id = c(1, 1, 1), t = c(1L, 3L, 5L), x = c(10, 30, 50))
#' impute_panel(dt, id_var = "id", time_var = "t")
#' # t = 2 and t = 4 are inserted with x = 20 and x = 40
#' }
#'
#' @export
impute_panel <- function(dt, id_var, time_var, method = "linear") {
  dt     <- check_data(dt, required = c(id_var, time_var))
  method <- match.arg(method, "linear")

  t_raw <- dt[[time_var]]
  if (!is.numeric(t_raw)) {
    stop_ddcm("`time_var` ('", time_var, "') must be a numeric column.")
  }
  if (any(t_raw != round(t_raw), na.rm = TRUE)) {
    stop_ddcm(
      "`time_var` ('", time_var, "') must contain integer values. ",
      "Rescale to integers before calling impute_panel()."
    )
  }

  # Coerce to integer in-place so CJ and seq.int work correctly
  dt[, (time_var) := as.integer(get(time_var))]

  # Build the fully balanced id × time grid
  all_ids   <- unique(dt[[id_var]])
  t_min     <- min(dt[[time_var]], na.rm = TRUE)
  t_max     <- max(dt[[time_var]], na.rm = TRUE)
  all_times <- seq.int(t_min, t_max)
  t_min <- dt[,.(t_min = min(get(time_var))),by = .(id = get(id_var))]
  t_max <- dt[,.(t_max = max(get(time_var))),by = .(id = get(id_var))]
  t <- merge(t_min,t_max,by = "id")
  full_grid <- t[, .(time = seq.int(t_min,t_max)), by = id]
  #full_grid <- data.table::CJ(id = all_ids, time = all_times)
  data.table::setnames(full_grid, c("id", "time"), c(id_var, time_var))

  # Right-join: every (id, time) in full_grid is present in the result;
  # columns from dt are NA for inserted rows.
  n_original <- nrow(dt)
  data.table::setkeyv(dt,        c(id_var, time_var))
  data.table::setkeyv(full_grid, c(id_var, time_var))
  dt_full <- dt[full_grid]   # right-join via keyed merge

  n_new <- nrow(dt_full) - n_original
  if (n_new > 0L) {
    message(
      "impute_panel: inserted ", n_new, " missing row(s) across ",
      length(all_times), " time period(s); interpolating numeric columns."
    )
  }

  # Linearly interpolate numeric columns within each panel unit
  num_cols <- names(dt_full)[
    vapply(dt_full, is.numeric, logical(1L)) &
      !names(dt_full) %in% c(id_var, time_var)
  ]

  for (col in num_cols) {
    dt_full[, (col) := {
      x  <- get(col)
      tv <- get(time_var)
      if (anyNA(x) && sum(!is.na(x)) >= 1L) {
        ok <- !is.na(x)
        stats::approx(tv[ok], x[ok], xout = tv, method = "linear", rule = 2L)$y
      } else {
        x
      }
    }, by = c(id_var)]
  }

  dt_full[]
}


# ── 4. Joint State Space (Extension 10) ────────────────────────────────────────

#' Build a Cartesian-product joint state space for N agents
#'
#' @description
#' Takes a named list of per-agent `ddcm_space` objects (typically produced by
#' [build_state_space()]) and returns the Cartesian product of all per-agent
#' state spaces as a single `ddcm_space`.  The resulting `state_id` column
#' indexes the joint states in row-by-row order (agent 1 varies fastest).
#'
#' @param agent_spaces A named list of `ddcm_space` objects, one per agent.
#'   Names are used to prefix per-agent `state_id` columns in the output (e.g.
#'   for two agents named `"firm1"` and `"firm2"`, the joint state table
#'   contains columns `"firm1_state_id"` and `"firm2_state_id"`).
#'
#' @return A `ddcm_space` object whose `$states` table has one row per joint
#'   state, one column per agent named `<agent>_state_id`, a `state_id` column
#'   (joint integer index), and an `n_obs` column set to `NA` (not computable
#'   without data).  `$n_states` equals the product of per-agent state counts.
#'   `$data` is `NULL` (no panel data is aggregated here).
#'
#' @examples
#' \dontrun{
#' library(data.table)
#' dt1 <- data.table(x_bin = 1:3)
#' dt2 <- data.table(y_bin = 1:2)
#' ss1 <- build_state_space(dt1, state_vars = "x_bin")
#' ss2 <- build_state_space(dt2, state_vars = "y_bin")
#' jss <- build_joint_state_space(list(firm1 = ss1, firm2 = ss2))
#' jss$n_states  # 6
#' }
#'
#' @export
build_joint_state_space <- function(agent_spaces) {
  if (!is.list(agent_spaces) || length(agent_spaces) < 1L) {
    stop_ddcm("`agent_spaces` must be a non-empty list of ddcm_space objects.")
  }
  if (is.null(names(agent_spaces)) || any(nchar(names(agent_spaces)) == 0L)) {
    stop_ddcm("`agent_spaces` must be a *named* list (one name per agent).")
  }
  for (nm in names(agent_spaces)) {
    if (!inherits(agent_spaces[[nm]], "ddcm_space")) {
      stop_ddcm(
        "Every element of `agent_spaces` must be a `ddcm_space` object. ",
        "Element '", nm, "' is not."
      )
    }
  }

  agent_names <- names(agent_spaces)
  n_agents    <- length(agent_names)

  # Build a list of per-agent integer state_id vectors for CJ
  id_lists <- lapply(seq_len(n_agents), function(i) {
    seq_len(agent_spaces[[agent_names[i]]]$n_states)
  })
  names(id_lists) <- paste0(agent_names, "_state_id")

  # Cartesian product: agent 1 varies slowest (CJ is column-major by default)
  joint <- do.call(data.table::CJ, id_lists)
  joint[, state_id := .I]
  joint[, n_obs    := NA_integer_]

  structure(
    list(
      states   = joint,
      data     = NULL,
      n_states = nrow(joint)
    ),
    class = "ddcm_space"
  )
}
