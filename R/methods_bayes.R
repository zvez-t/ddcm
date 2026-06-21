# S3 methods for "ddcm_bayes" objects.
#
# Provides: print, summary, coef, vcov, plot for Bayesian DDC fits.
# All methods work for method = "ijc".


# ── print ─────────────────────────────────────────────────────────────────────

#' Print a Bayesian DDC fit
#'
#' @param x   A `"ddcm_bayes"` object from [ddcm_bayes()].
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.ddcm_bayes <- function(x, ...) {
  draws <- x$draws_theta
  p     <- ncol(draws)
  nms   <- colnames(draws)
  n_tot <- nrow(draws)

  cat(sprintf("<ddcm_bayes> Bayesian Dynamic Discrete Choice Model\n"))
  cat(sprintf("  Method    : %s\n", toupper(x$method)))
  cat(sprintf("  Chains    : %d  |  Warmup : %d  |  Draws per chain : %d\n",
              x$n_chains, x$n_warmup, x$n_iter))
  cat(sprintf("  Total draws: %d\n", n_tot))

  if (x$method == "ijc") {
    rates <- x$accept_rates
    if (!is.null(rates) && !all(is.na(rates))) {
      cat(sprintf("  Accept rates: %s\n",
                  paste(sprintf("%.1f%%", rates * 100), collapse = ", ")))
    }
  } else {
    rates <- x$accept_rates
    if (!is.null(rates) && !all(is.na(rates))) {
      cat(sprintf("  E[accept_stat]: %s\n",
                  paste(sprintf("%.3f", rates), collapse = ", ")))
    }
  }

  if (!is.na(x$loglik_mle)) {
    cat(sprintf("  MLE log-lik : %.4f  (warm-start NFXP reference)\n",
                x$loglik_mle))
  }

  cat("  Posterior (median, 90% HDI):\n")
  for (j in seq_len(p)) {
    d    <- draws[, j]
    med  <- stats::median(d)
    lo   <- stats::quantile(d, 0.05)
    hi   <- stats::quantile(d, 0.95)
    mle_val <- if (!is.null(x$theta_mle)) x$theta_mle[[j]] else NA_real_
    cat(sprintf("    %-20s  median=%10.5f  [%10.5f, %10.5f]",
                nms[[j]], med, lo, hi))
    if (!is.na(mle_val))
      cat(sprintf("  (MLE: %8.5f)", mle_val))
    cat("\n")
  }

  invisible(x)
}


# ── summary ───────────────────────────────────────────────────────────────────

#' Summarise a Bayesian DDC fit
#'
#' Computes and formats a credible interval table for all parameters.
#'
#' @param object A `"ddcm_bayes"` object.
#' @param probs  Numeric vector of quantile probabilities to report.
#'   Default `c(0.025, 0.25, 0.5, 0.75, 0.975)`.
#' @param ...    Ignored.
#' @return An object of class `"summary.ddcm_bayes"` (invisibly), auto-printed
#'   as a formatted table.
#' @export
summary.ddcm_bayes <- function(object, probs = c(0.025, 0.25, 0.5, 0.75, 0.975), ...) {
  draws <- object$draws_theta
  nms   <- colnames(draws)

  qtls  <- t(apply(draws, 2L, stats::quantile, probs = probs))
  means <- colMeans(draws)
  sds   <- apply(draws, 2L, stats::sd)

  tbl <- data.frame(
    Mean = means,
    SD   = sds,
    qtls,
    check.names = FALSE,
    row.names   = nms
  )

  # Rename quantile columns to percentages
  pct_names <- paste0(probs * 100, "%")
  names(tbl)[names(tbl) %in% colnames(qtls)] <- pct_names

  # Rhat-like diagnostic using between/within chain variance (IJC)
  rhat <- rep(NA_real_, length(nms))
  if (object$n_chains > 1L && object$method == "ijc") {
    chain_size <- object$n_iter
    for (j in seq_along(nms)) {
      d    <- draws[, j]
      # Split total draws back into chains
      ch_list <- lapply(seq_len(object$n_chains), function(ch) {
        d[((ch - 1L) * chain_size + 1L):(ch * chain_size)]
      })
      W <- mean(vapply(ch_list, stats::var, numeric(1L)))     # within
      B <- chain_size * stats::var(vapply(ch_list, mean, numeric(1L))) # between
      if (W > 0) {
        var_hat <- ((chain_size - 1) * W + B) / chain_size
        rhat[[j]] <- sqrt(var_hat / W)
      }
    }
    tbl$Rhat <- rhat
  }

  if (!is.null(object$theta_mle)) {
    tbl$MLE <- object$theta_mle[nms]
  }

  out <- structure(
    list(tbl = tbl, object = object, probs = probs),
    class = "summary.ddcm_bayes"
  )
  print(out)
  invisible(out)
}

#' @export
print.summary.ddcm_bayes <- function(x, digits = 4L, ...) {
  obj <- x$object
  cat(sprintf(
    "<ddcm_bayes summary>  method = %s  |  chains = %d  |  draws/chain = %d\n",
    obj$method, obj$n_chains, obj$n_iter
  ))
  if (!is.na(obj$loglik_mle))
    cat(sprintf("  MLE log-lik (reference): %.4f\n", obj$loglik_mle))
  cat("\nPosterior summary:\n")
  print(round(x$tbl, digits))
  invisible(x)
}


# ── coef ──────────────────────────────────────────────────────────────────────

#' Extract posterior mean parameter estimates
#'
#' @param object A `"ddcm_bayes"` object.
#' @param ...    Ignored.
#' @return Named numeric vector of posterior means for all parameters.
#' @export
coef.ddcm_bayes <- function(object, ...) {
  m <- colMeans(object$draws_theta)
  setNames(m, colnames(object$draws_theta))
}


# ── vcov ──────────────────────────────────────────────────────────────────────

#' Posterior covariance matrix of parameters
#'
#' Returns the sample covariance matrix of the posterior draws, which serves
#' as the Bayesian analogue of the frequentist variance-covariance matrix.
#'
#' @param object A `"ddcm_bayes"` object.
#' @param ...    Ignored.
#' @return A \eqn{p \times p} numeric matrix.
#' @export
vcov.ddcm_bayes <- function(object, ...) {
  stats::cov(object$draws_theta)
}


# ── plot ──────────────────────────────────────────────────────────────────────

#' Trace plots and posterior density plots for a Bayesian DDC fit
#'
#' Produces a two-panel figure per parameter: the MCMC trace plot on the left
#' and the marginal posterior density on the right.  If \pkg{bayesplot} is
#' installed it is used; otherwise base R graphics are used as a fallback.
#'
#' @param x    A `"ddcm_bayes"` object.
#' @param pars Character vector of parameter names to plot.  Default: all.
#' @param type Character.  `"both"` (default), `"trace"`, or `"density"`.
#' @param ...  Ignored.
#' @return Invisibly returns `x`.
#' @export
plot.ddcm_bayes <- function(x, pars = NULL, type = "both", ...) {
  draws <- x$draws_theta
  all_pars <- colnames(draws)
  pars  <- if (is.null(pars)) all_pars else
    intersect(pars, all_pars)
  if (length(pars) == 0L)
    stop_ddcm("No matching parameters found in `pars`.")

  type <- match.arg(type, c("both", "trace", "density"))

  if (requireNamespace("bayesplot", quietly = TRUE)) {
    # bayesplot path: reshape to (iter, chain, par) array
    chain_size <- x$n_iter
    nc         <- x$n_chains
    arr <- array(NA_real_,
                 dim      = c(chain_size, nc, length(pars)),
                 dimnames = list(NULL, paste0("chain:", seq_len(nc)), pars))
    for (ch in seq_len(nc)) {
      rows <- ((ch - 1L) * chain_size + 1L):(ch * chain_size)
      arr[, ch, ] <- draws[rows, pars, drop = FALSE]
    }
    if (type %in% c("both", "trace")) {
      p1 <- bayesplot::mcmc_trace(arr, pars = pars)
      print(p1)
    }
    if (type %in% c("both", "density")) {
      p2 <- if (nc > 1L) bayesplot::mcmc_dens_overlay(arr, pars = pars)
             else         bayesplot::mcmc_dens(arr, pars = pars)
      print(p2)
    }
  } else {
    # Base R fallback
    np    <- length(pars)
    ncols <- if (type == "both") 2L else 1L
    col <- .ddcm_col()
    old_par <- .ddcm_par_bump(mfrow = c(np, ncols), mar = c(3.5, 3.5, 2.5, 1))
    on.exit(graphics::par(old_par))
    for (nm in pars) {
      d <- draws[, nm]
      if (type %in% c("both", "trace")) {
        graphics::plot(d, type = "l", lwd = 1.2,
                       main = paste("Trace:", nm), ylab = nm, xlab = "Draw",
                       col = col$primary)
        .ddcm_panel_grid()
        if (!is.null(x$theta_mle) && !is.na(x$theta_mle[[nm]])) {
          graphics::abline(h = x$theta_mle[[nm]], col = col$secondary, lty = 2, lwd = 1.5)
        }
      }
      if (type %in% c("both", "density")) {
        den <- stats::density(d)
        fill <- grDevices::adjustcolor(col$primary, 0.25)
        graphics::plot(den, main = paste("Posterior:", nm),
                       xlab = nm, ylab = "Density", col = col$primary,
                       lwd = 2)
        graphics::polygon(den, col = fill, border = NA)
        graphics::lines(den, col = col$primary, lwd = 2)
        if (!is.null(x$theta_mle) && !is.na(x$theta_mle[[nm]])) {
          graphics::abline(v = x$theta_mle[[nm]], col = col$secondary, lty = 2, lwd = 1.5)
          graphics::legend("topright", legend = "MLE", lty = 2,
                           col = col$secondary, bty = "n", cex = 0.85)
        }
      }
    }
  }
  invisible(x)
}
