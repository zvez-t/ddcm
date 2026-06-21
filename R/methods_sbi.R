# S3 methods for "ddcm_sbi" and "ddcm_sbi_samples" objects.
#
# Provides: print, summary, coef, vcov, plot for "ddcm_sbi" fits.
#           print for "ddcm_sbi_simdata" simulation results.
#           print for "ddcm_sbi_samples" posterior draw matrices.


# ── ddcm_sbi: print ───────────────────────────────────────────────────────────

#' Print a trained SBI model
#'
#' @param x   A `"ddcm_sbi"` object.
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.ddcm_sbi <- function(x, ...) {
  cat(sprintf("<ddcm_sbi> Neural Posterior Estimator (SBI)\n"))
  cat(sprintf("  Flow type     : %s\n",   x$flow[["type"]]))
  cat(sprintf("  Parameters    : %s\n",   paste(x$param_names, collapse = ", ")))
  n_agents <- if (!is.null(x$n_agents)) x$n_agents else NA_integer_
  cat(sprintf("  Simulations   : %d  (n_agents = %d, n_periods varies)\n",
              x$n_simulations, n_agents))
  cat(sprintf("  States / acts : %d / %d\n", x$n_states, x$n_actions))
  if (!is.na(x$train_loss))
    cat(sprintf("  Training NLL  : %.4f\n", x$train_loss))
  cat("  Use sbi_predict() to draw posterior samples.\n")
  invisible(x)
}


# ── ddcm_sbi: summary ─────────────────────────────────────────────────────────

#' Summarise a trained SBI model
#'
#' @param object A `"ddcm_sbi"` object.
#' @param dt     Optional observed dataset.  When supplied, posterior samples
#'               are drawn and a credible-interval table is printed.
#' @param n_samples Positive integer.  Posterior draws when `dt` is given.
#'   Default `2000L`.
#' @param probs  Quantile probabilities for the credible interval table.
#'   Default `c(0.025, 0.25, 0.5, 0.75, 0.975)`.
#' @param ...    Ignored.
#' @return Invisibly returns a named list with `$tbl` (data frame of posterior
#'   quantiles) when `dt` is supplied; otherwise returns a metadata list.
#' @export
summary.ddcm_sbi <- function(object, dt = NULL,
                              n_samples = 2000L,
                              probs = c(0.025, 0.25, 0.5, 0.75, 0.975),
                              ...) {
  cat(sprintf("<ddcm_sbi summary>\n"))
  cat(sprintf("  Flow type   : %s\n", object$flow[["type"]]))
  cat(sprintf("  Parameters  : %s\n", paste(object$param_names, collapse = ", ")))
  cat(sprintf("  Simulations : %d\n",  object$n_simulations))
  if (!is.na(object$train_loss))
    cat(sprintf("  Training NLL: %.4f\n", object$train_loss))

  if (is.null(dt)) {
    cat("  Supply `dt` to summary() to get a posterior credible-interval table.\n")
    return(invisible(list(object = object)))
  }

  draws <- sbi_predict(object, dt, n_samples = n_samples)
  tbl   <- as.data.frame(t(apply(draws, 2L, stats::quantile, probs = probs)))
  tbl   <- cbind(Mean = colMeans(draws), SD = apply(draws, 2L, stats::sd), tbl)
  colnames(tbl)[-(1:2)] <- paste0(probs * 100, "%")

  cat("\nPosterior summary (", n_samples, " draws):\n", sep = "")
  print(round(tbl, 4L))

  invisible(list(tbl = tbl, object = object))
}


# ── ddcm_sbi: coef ────────────────────────────────────────────────────────────

#' Extract the posterior mean from a trained SBI model
#'
#' Draws 2000 posterior samples for the observed dataset and returns their
#' column means.
#'
#' @param object A `"ddcm_sbi"` object.
#' @param dt     The observed dataset.
#' @param n_samples Number of posterior draws used to estimate the mean.
#'   Default `2000L`.
#' @param ... Ignored.
#' @return Named numeric vector of posterior means.
#' @export
coef.ddcm_sbi <- function(object, dt, n_samples = 2000L, ...) {
  if (missing(dt)) {
    stop_ddcm(
      "Supply the observed dataset as `dt` to extract posterior means. ",
      "Example: coef(fit, dt = observed_data)"
    )
  }
  draws <- sbi_predict(object, dt, n_samples = n_samples)
  colMeans(draws)
}


# ── ddcm_sbi: vcov ────────────────────────────────────────────────────────────

#' Posterior covariance matrix from a trained SBI model
#'
#' @param object A `"ddcm_sbi"` object.
#' @param dt     The observed dataset.
#' @param n_samples Number of posterior draws.  Default `2000L`.
#' @param ... Ignored.
#' @return Symmetric covariance matrix (parameters × parameters).
#' @export
vcov.ddcm_sbi <- function(object, dt, n_samples = 2000L, ...) {
  if (missing(dt)) {
    stop_ddcm("Supply the observed dataset as `dt`.")
  }
  draws <- sbi_predict(object, dt, n_samples = n_samples)
  stats::cov(draws)
}


# ── ddcm_sbi: plot ────────────────────────────────────────────────────────────

#' Plot posterior marginals from a trained SBI model
#'
#' Produces a grid of density plots (one per parameter) of the amortised
#' posterior evaluated at the observed dataset.
#'
#' @param x          A `"ddcm_sbi"` object.
#' @param dt         The observed dataset.
#' @param n_samples  Number of posterior draws.  Default `2000L`.
#' @param true_theta Optional named numeric vector of true parameter values
#'   (e.g. from a DGP); plotted as vertical red lines.
#' @param ...        Ignored.
#' @return Invisibly returns the posterior draw matrix.
#' @export
plot.ddcm_sbi <- function(x, dt, n_samples = 2000L, true_theta = NULL, ...) {
  if (missing(dt)) {
    stop_ddcm("Supply the observed dataset as `dt`.")
  }

  draws <- sbi_predict(x, dt, n_samples = n_samples)
  p     <- ncol(draws)
  nms   <- colnames(draws)

  col <- .ddcm_col()
  old_par <- .ddcm_par_bump(
    mfrow = c(ceiling(p / 2L), min(p, 2L)),
    mar   = c(3.5, 3.5, 2.5, 1)
  )
  on.exit(graphics::par(old_par), add = TRUE)

  for (j in seq_len(p)) {
    d <- stats::density(draws[, j])
    fill <- grDevices::adjustcolor(col$primary, 0.25)
    graphics::plot(d,
                   main = nms[[j]],
                   xlab = nms[[j]],
                   ylab = "Density",
                   col  = col$primary,
                   lwd  = 2L)
    graphics::polygon(d, col = fill, border = NA)
    graphics::lines(d, col = col$primary, lwd = 2L)
    graphics::abline(v = stats::median(draws[, j]), col = col$primary,
                     lty = 2L, lwd = 1.5)
    if (!is.null(true_theta) && nms[[j]] %in% names(true_theta)) {
      graphics::abline(v = true_theta[[nms[[j]]]], col = col$secondary,
                       lty = 1L, lwd = 2L)
    }
  }
  if (!is.null(true_theta)) {
    graphics::legend(
      "bottom", x = "center", inset = 0,
      legend = c("Posterior median", "True value"),
      col = c(col$primary, col$secondary),
      lty = c(2L, 1L), lwd = c(1.5, 2), bty = "n", cex = 0.85,
      xpd = NA, horiz = TRUE, ncol = 2L
    )
  }

  invisible(draws)
}


# ── ddcm_sbi_simdata: print ───────────────────────────────────────────────────

#' Print an SBI simulation dataset
#'
#' @param x   A `"ddcm_sbi_simdata"` object from [sbi_simulate()].
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.ddcm_sbi_simdata <- function(x, ...) {
  cat(sprintf("<ddcm_sbi_simdata>\n"))
  cat(sprintf("  Simulations  : %d\n",  nrow(x$thetas)))
  cat(sprintf("  Parameters   : %s\n",  paste(x$param_names, collapse = ", ")))
  cat(sprintf("  Summary dim  : %d\n",  ncol(x$stats)))
  cat(sprintf("  States / acts: %d / %d\n", x$n_states, x$n_actions))
  invisible(x)
}


# ── ddcm_sbi_samples: print ───────────────────────────────────────────────────

#' Print posterior draw matrix
#'
#' @param x   A `"ddcm_sbi_samples"` matrix from [sbi_predict()].
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.ddcm_sbi_samples <- function(x, ...) {
  n <- nrow(x)
  p <- ncol(x)

  cat(sprintf("<ddcm_sbi_samples>  %d draws  |  %d parameters\n", n, p))
  cat("Posterior summary:\n")

  tbl <- t(apply(x, 2L, function(d) {
    c(Mean   = mean(d),
      SD     = stats::sd(d),
      `5%`   = stats::quantile(d, 0.05),
      `50%`  = stats::quantile(d, 0.50),
      `95%`  = stats::quantile(d, 0.95))
  }))
  print(round(tbl, 4L))
  invisible(x)
}
