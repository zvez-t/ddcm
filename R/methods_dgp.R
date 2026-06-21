# S3 methods for ddcm_sim, ddcm_dgp, and ddcm_dgp_sim classes.

# -- ddcm_sim methods ------------------------------------------------------------

#' Print a `ddcm_sim` simulation result
#'
#' @param x A `"ddcm_sim"` object returned by [simulate.ddcm()].
#' @param n Number of rows to show from the underlying path table. Default `6L`.
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.ddcm_sim <- function(x, n = 6L, ...) {
  n_agents  <- attr(x, "n_agents")
  n_periods <- attr(x, "n_periods")
  algorithm <- attr(x, "algorithm")
  theta     <- attr(x, "theta")

  cat(sprintf("<ddcm_sim>  %d agent(s) x %d period(s)  [%s]\n",
              n_agents, n_periods, toupper(algorithm)))
  if (!is.null(theta)) {
    nms <- names(theta)
    if (is.null(nms)) nms <- paste0("theta[", seq_along(theta), "]")
    cat("  theta:", paste(sprintf("%s = %.4f", nms, theta),
                          collapse = ",  "), "\n")
  }
  # Show first n rows of the underlying data.table
  tmp <- x
  class(tmp) <- c("data.table", "data.frame")
  cat("\n")
  print(utils::head(tmp, n))
  invisible(x)
}

#' Summarise a `ddcm_sim` simulation result
#'
#' @param object A `"ddcm_sim"` object.
#' @param ...    Ignored.
#' @return Invisibly returns a list with `$freq` and `$mean_state`.
#' @export
summary.ddcm_sim <- function(object, ...) {
  freq <- object[, .N, by = action][, prop := N / sum(N)]
  data.table::setorderv(freq, "action")

  mean_state <- object[, .(mean_state = mean(state_id)), by = period]
  data.table::setorderv(mean_state, "period")

  cat("<ddcm_sim> Summary\n")
  cat(sprintf("  Agents   : %d\n",   attr(object, "n_agents")))
  cat(sprintf("  Periods  : %d\n",   attr(object, "n_periods")))
  cat(sprintf("  Algorithm: %s\n\n", toupper(attr(object, "algorithm"))))
  cat("Action frequencies:\n")
  print(freq)
  cat("\nMean state index by period (first 10):\n")
  print(utils::head(mean_state, 10L))
  invisible(list(freq = freq, mean_state = mean_state))
}

#' Plot a `ddcm_sim` simulation result
#'
#' Plots the mean simulated state index over time with a horizontal reference
#' line at the overall mean state.
#'
#' @param x   A `"ddcm_sim"` object.
#' @param ... Additional graphical parameters.
#' @return Invisibly returns `x`.
#' @export
plot.ddcm_sim <- function(x, ...) {
  mean_state <- x[, .(mean_state = mean(state_id)), by = period]
  data.table::setorderv(mean_state, "period")
  col <- .ddcm_col()
  old_par <- .ddcm_par_bump()
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::plot(
    mean_state$period, mean_state$mean_state,
    type = "l", lwd = 2.2, col = col$primary,
    xlab = "Period", ylab = "Mean state index",
    main = "Simulated state distribution over time", ...
  )
  .ddcm_panel_grid()
  graphics::abline(h = mean(x$state_id), col = col$secondary, lty = 2, lwd = 1.5)
  graphics::legend("topright", legend = "Overall mean", lty = 2,
                   col = col$secondary, bty = "n", cex = 0.85)
  invisible(x)
}


# -- ddcm_dgp methods -----------------------------------------------------------

#' Print a structural DGP specification
#'
#' @param x   A `"ddcm_dgp"` object returned by [new_dgp()] or [solve_dgp()].
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.ddcm_dgp <- function(x, ...) {
  solved_str <- if (x$solved) "solved" else "unsolved"
  cat(sprintf("<ddcm_dgp>  [%s]  S = %d,  K = %d,  \u03b2 = %.4f\n",
              solved_str, x$n_states, x$n_actions, x$beta))
  cat(sprintf("  Error dist  : %s\n", .error_dist_type(x$error_dist)))
  cat(sprintf("  Initial dist: %s\n",
              if (is.character(x$initial_dist)) x$initial_dist else "custom"))
  if (!is.null(x$obs_design)) {
    flds <- names(x$obs_design)
    cat(sprintf("  Perturbations: %s\n", paste(flds, collapse = ", ")))
  }
  cat("  Actions     :", paste(x$action_levels, collapse = ", "), "\n")
  cat("  True theta  :\n")
  nms <- names(x$theta)
  if (is.null(nms)) nms <- paste0("theta[", seq_along(x$theta), "]")
  for (i in seq_along(x$theta)) {
    cat(sprintf("    %-20s %10.6f\n", nms[i], x$theta[i]))
  }
  if (x$solved) {
    cat(sprintf("  Bellman iter: %s  |  converged: %s\n",
                if (is.na(x$iter)) "(from fitted model)" else x$iter,
                x$converged))
    cat(sprintf("  Stationary distribution range: [%.4f, %.4f]\n",
                min(x$stationary_dist), max(x$stationary_dist)))
  }
  invisible(x)
}

#' Summarise a structural DGP specification
#'
#' @param object A `"ddcm_dgp"` object.
#' @param ...    Ignored.
#' @return Invisibly returns a list with `$policy_summary`, `$stationary_dist`.
#' @importFrom utils head
#' @export
summary.ddcm_dgp <- function(object, ...) {
  cat("<ddcm_dgp> Summary\n")
  cat(strrep("-", 50), "\n", sep = "")
  print(object)
  if (object$solved) {
    cat("\nPolicy (CCP) -- mean P(a | s) across all states:\n")
    mean_ccp <- colMeans(object$ccp)
    names(mean_ccp) <- as.character(object$action_levels)
    print(round(mean_ccp, 4))
    cat("\nTop-5 states by stationary probability:\n")
    ord <- order(object$stationary_dist, decreasing = TRUE)
    top5 <- head(ord, 5L)
    cat(sprintf("  State %d: %.4f\n", top5, object$stationary_dist[top5]),
        sep = "")
  }
  invisible(list(
    policy_summary  = if (object$solved) colMeans(object$ccp) else NULL,
    stationary_dist = object$stationary_dist
  ))
}


# -- ddcm_dgp_sim methods -------------------------------------------------------

#' Print a DGP simulation result
#'
#' @param x A `"ddcm_dgp_sim"` object returned by [simulate_dgp()].
#' @param n Number of rows to display.  Default `6L`.
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.ddcm_dgp_sim <- function(x, n = 6L, ...) {
  n_agents  <- attr(x, "n_agents")
  n_periods <- attr(x, "n_periods")
  ods       <- attr(x, "obs_design")

  perturb_str <- if (!is.null(ods) && length(ods) > 0L) {
    paste("perturbed:", paste(names(ods), collapse = ", "))
  } else {
    "clean"
  }

  cat(sprintf("<ddcm_dgp_sim>  %d agents \u00d7 %d periods  [%s]\n",
              n_agents, n_periods, perturb_str))

  theta <- attr(x, "theta")
  if (!is.null(theta)) {
    nms <- names(theta)
    if (is.null(nms)) nms <- paste0("theta[", seq_along(theta), "]")
    cat("  true theta:", paste(sprintf("%s = %.4f", nms, theta),
                               collapse = ",  "), "\n")
  }
  tmp <- x
  class(tmp) <- c("data.table", "data.frame")
  cat("\n")
  print(utils::head(tmp, n))
  invisible(x)
}


