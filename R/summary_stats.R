# Summary statistics for simulation-based inference (Extension 9).
#
# Provides compute_summary_stats(), which maps a raw panel dataset to a
# fixed-length numeric feature vector suitable for use as conditioning input
# to a neural posterior estimator in ddcm_sbi().
#
# Feature vector structure (length = 3*K + S + 2):
#   af_<k>   (K)   — action frequencies
#   so_<s>   (S)   — state occupation proportions
#   ams_<k>  (K)   — action-specific mean state
#   avs_<k>  (K)   — action-specific state variance
#   mean_state (1) — overall mean state
#   var_state  (1) — overall state variance
#
# Total dimension: 3*K + S + 2


#' Compute summary statistics from a panel dataset
#'
#' Converts a panel dataset into a fixed-length numeric feature vector for use
#' as conditioning summary statistics in [ddcm_sbi()].  The vector captures
#' action frequencies, state occupation proportions, and action-conditional
#' state moments.
#'
#' @param dt A `data.frame` or `data.table` with at least columns `state_var`
#'   and `action_var`.
#' @param n_states Positive integer.  Total number of discrete states.
#' @param action_var Character scalar.  Name of the action column.
#'   Default `"action"`.
#' @param state_var Character scalar.  Name of the state column.
#'   Default `"state_id"`.
#' @param action_levels Optional character vector of action level labels.
#'   If `NULL`, levels are derived from `dt[[action_var]]` in sorted order.
#'
#' @return A named numeric vector of length `3 * K + S + 2`, where `K` is
#'   the number of distinct actions and `S = n_states`.  Element names follow
#'   the pattern `af_<action>`, `so_<state>`, `ams_<action>`, `avs_<action>`,
#'   `mean_state`, `var_state`.
#'
#' @examples
#' set.seed(1L)
#' dt <- data.frame(
#'   state_id = sample(1:5, 200, replace = TRUE),
#'   action   = sample(c("1", "2"), 200, replace = TRUE)
#' )
#' compute_summary_stats(dt, n_states = 5L)
#'
#' @seealso [ddcm_sbi()], [sbi_simulate()], [sbi_predict()]
#' @export
compute_summary_stats <- function(dt,
                                  n_states,
                                  action_var    = "action",
                                  state_var     = "state_id",
                                  action_levels = NULL) {
  if (!is.data.frame(dt)) {
    stop_ddcm("`dt` must be a data.frame or data.table.")
  }
  if (!state_var  %in% names(dt)) {
    stop_ddcm("Column '", state_var,  "' not found in `dt`.")
  }
  if (!action_var %in% names(dt)) {
    stop_ddcm("Column '", action_var, "' not found in `dt`.")
  }
  n_states <- check_positive_integer(n_states, "n_states")

  s_vec <- dt[[state_var]]
  a_vec <- dt[[action_var]]
  n     <- length(s_vec)

  if (n == 0L) {
    stop_ddcm("`dt` must have at least one row.")
  }

  if (is.null(action_levels)) {
    action_levels <- sort(unique(as.character(a_vec)))
  }
  K     <- length(action_levels)
  a_chr <- as.character(a_vec)
  a_idx <- match(a_chr, action_levels)

  # 1. Action frequencies (K)
  action_freq <- tabulate(a_idx, nbins = K) / n

  # 2. State occupation proportions (S)
  s_int   <- as.integer(s_vec)
  state_occ <- tabulate(s_int, nbins = n_states) / n

  # 3. Action-specific mean state (K)
  mid_state <- (n_states + 1.0) / 2.0
  action_mean_state <- vapply(seq_len(K), function(k) {
    mask <- !is.na(a_idx) & a_idx == k
    if (!any(mask)) return(mid_state)
    mean(s_int[mask])
  }, numeric(1L))

  # 4. Action-specific state variance (K)
  action_var_state <- vapply(seq_len(K), function(k) {
    mask <- !is.na(a_idx) & a_idx == k
    if (sum(mask) < 2L) return(0.0)
    stats::var(s_int[mask])
  }, numeric(1L))

  # 5. Overall mean and variance of state (2)
  mean_state <- mean(s_int)
  var_state  <- if (n >= 2L) stats::var(s_int) else 0.0

  c(
    stats::setNames(action_freq,        paste0("af_",  action_levels)),
    stats::setNames(state_occ,          paste0("so_",  seq_len(n_states))),
    stats::setNames(action_mean_state,  paste0("ams_", action_levels)),
    stats::setNames(action_var_state,   paste0("avs_", action_levels)),
    mean_state = mean_state,
    var_state  = var_state
  )
}
