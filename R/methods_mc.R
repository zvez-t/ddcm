# S3 methods for the ddcm_mc_study class.

# -- ddcm_mc_study methods ------------------------------------------------------

#' Print a Monte Carlo study result
#'
#' @param x   A `"ddcm_mc_study"` object returned by [monte_carlo_study()].
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.ddcm_mc_study <- function(x, ...) {
  cat(sprintf(
    "<ddcm_mc_study>  %d reps \u00d7 %d estimators  |  %d agents, %d periods\n",
    x$n_reps, length(x$estimators), x$n_agents, x$n_periods
  ))
  cat("  Estimators:", paste(names(x$estimators), collapse = ", "), "\n")
  cat("  Parameters:", paste(unique(x$results$param), collapse = ", "), "\n")
  invisible(x)
}

#' Summarise a Monte Carlo study result
#'
#' Computes and prints bias, root-mean-squared error (RMSE), mean absolute
#' deviation (MAD), and convergence rate for every (estimator, parameter)
#' pair.
#'
#' @param object A `"ddcm_mc_study"` object.
#' @param ...    Ignored.
#' @return Invisibly returns a `data.table` with the summary statistics.
#' @importFrom stats median sd
#' @export
summary.ddcm_mc_study <- function(object, ...) {
  res <- object$results

  # Per-(estimator, param) summary
  smry <- res[, .(
    n_reps      = .N,
    conv_rate   = mean(converged, na.rm = TRUE),
    true_value  = mean(true_value, na.rm = TRUE),
    mean_est    = mean(estimate, na.rm = TRUE),
    bias        = mean(bias, na.rm = TRUE),
    rmse        = sqrt(mean(bias^2, na.rm = TRUE)),
    mad         = stats::median(abs(bias), na.rm = TRUE),
    sd_est      = stats::sd(estimate, na.rm = TRUE)
  ), by = .(estimator, param)]
  data.table::setorderv(smry, c("param", "estimator"))

  cat("\n<ddcm_mc_study> Summary\n")
  cat(strrep("-", 70), "\n", sep = "")
  cat(sprintf("  Replications : %d\n", object$n_reps))
  cat(sprintf("  Agents       : %d   Periods: %d\n",
              object$n_agents, object$n_periods))
  cat(sprintf("  Estimators   : %s\n", paste(names(object$estimators), collapse = ", ")))
  cat(strrep("-", 70), "\n", sep = "")
  cat("\nParameter recovery (bias / RMSE / MAD  |  convergence rate):\n\n")

  params <- unique(smry$param)
  for (p in params) {
    cat(sprintf("  %s  [true = %.4f]\n",
                p, smry[param == p, true_value[1L]]))
    sub <- smry[param == p]
    for (i in seq_len(nrow(sub))) {
      cat(sprintf(
        "    %-20s  bias = %+.5f  RMSE = %.5f  MAD = %.5f  conv = %.0f%%\n",
        sub$estimator[i], sub$bias[i], sub$rmse[i],
        sub$mad[i], 100 * sub$conv_rate[i]
      ))
    }
    cat("\n")
  }
  invisible(smry)
}

#' Plot Monte Carlo study results
#'
#' Produces a panel of violin/box plots showing the sampling distribution
#' of estimates from each estimator relative to the true parameter value.
#'
#' @param x   A `"ddcm_mc_study"` object.
#' @param param Character vector.  Which parameters to plot.  Default: all.
#' @param ...   Additional graphical parameters forwarded to [graphics::boxplot()].
#' @return Invisibly returns `x`.
#' @export
plot.ddcm_mc_study <- function(x, param = NULL, ...) {
  res <- x$results[converged == TRUE | !is.na(estimate)]
  if (!is.null(param)) res <- res[param %in% ..1, .SD, env = list(..1 = param)]
  params     <- unique(res$param)
  estimators <- unique(res$estimator)
  np         <- length(params)

  col <- .ddcm_col()
  old_par <- .ddcm_par_bump(mfrow = c(1L, np), mar = c(4.5, 4.2, 3.2, 1))
  on.exit(graphics::par(old_par))

  for (p in params) {
    sub   <- res[res$param == p, ]
    sub$estimator <- as.character(sub$estimator)
    tv    <- sub$true_value[1L]
    grps  <- lapply(estimators, function(e) sub$estimate[sub$estimator == e])
    names(grps) <- estimators

    cols <- col$actions[seq_along(estimators)]

    graphics::boxplot(
      grps,
      col    = grDevices::adjustcolor(cols, 0.65),
      border = cols,
      main   = p,
      ylab   = "Estimate",
      xaxt   = "n",
      ...
    )
    graphics::axis(1L, at = seq_along(estimators),
                   labels = estimators, las = 2L, cex.axis = 0.85)
    graphics::abline(h = tv, col = col$secondary, lty = 2, lwd = 2)
    graphics::legend("topright",
                     legend = sprintf("true = %.4f", tv),
                     lty = 2L, col = col$secondary, bty = "n", cex = 0.8)
    .ddcm_panel_grid()
  }

  invisible(x)
}
