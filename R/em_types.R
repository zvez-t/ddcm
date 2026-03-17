# Finite-mixture EM helpers -- Extension 5.

#' Fit finite-mixture weights by the EM algorithm
#'
#' Runs the Expectation-Maximisation (EM) update for a finite mixture with a
#' fixed matrix of per-observation log-likelihood contributions by latent type.
#' This is the core building block for latent-type DDC extensions where the
#' type-specific component likelihood has already been evaluated.
#'
#' @param loglik_mat Numeric matrix with `n_obs` rows and `n_types` columns.
#'   Entry `(i, g)` is the log-likelihood contribution of observation `i`
#'   under latent type `g`.
#' @param weights_init Optional numeric vector of initial mixture weights.
#'   Default `NULL` uses the uniform distribution.
#' @param max_iter Positive integer.  Maximum EM iterations.  Default `200L`.
#' @param tol Numeric convergence tolerance on the sup-norm of the weight
#'   update.  Default `1e-8`.
#' @param min_weight Numeric floor applied to every weight before
#'   re-normalisation.  Default `1e-8`.
#'
#' @return An object of class `"ddcm_em_types"` with elements:
#'   
#'   * `weights` -- fitted mixture weights
#'   * `posterior` -- `n_obs x n_types` posterior responsibility matrix
#'   * `loglik` -- observed-data log-likelihood at the solution
#'   * `path` -- log-likelihood sequence across iterations
#'   * `iter` -- number of EM iterations
#'   * `converged` -- logical flag
#'
#' @export
em_iterate <- function(loglik_mat,
                       weights_init = NULL,
                       max_iter = 200L,
                       tol = 1e-8,
                       min_weight = 1e-8) {
  if (!is.matrix(loglik_mat) || !is.numeric(loglik_mat)) {
    stop_ddcm("`loglik_mat` must be a numeric matrix.")
  }
  n_obs   <- nrow(loglik_mat)
  n_types <- ncol(loglik_mat)
  if (n_obs < 1L || n_types < 2L) {
    stop_ddcm("`loglik_mat` must have at least one row and two columns.")
  }
  max_iter <- check_positive_integer(max_iter, "max_iter")
  if (!is.numeric(tol) || length(tol) != 1L || is.na(tol) || tol <= 0) {
    stop_ddcm("`tol` must be a positive numeric scalar.")
  }
  if (!is.numeric(min_weight) || length(min_weight) != 1L || is.na(min_weight) || min_weight < 0) {
    stop_ddcm("`min_weight` must be a non-negative numeric scalar.")
  }

  w <- if (is.null(weights_init)) {
    rep(1.0 / n_types, n_types)
  } else {
    if (!is.numeric(weights_init) || length(weights_init) != n_types) {
      stop_ddcm("`weights_init` must be a numeric vector of length ncol(loglik_mat).")
    }
    if (any(weights_init < 0) || sum(weights_init) <= 0) {
      stop_ddcm("`weights_init` must be non-negative and sum to a positive value.")
    }
    weights_init / sum(weights_init)
  }

  ll_path <- numeric(max_iter)
  converged <- FALSE
  post <- matrix(NA_real_, n_obs, n_types)

  for (iter in seq_len(max_iter)) {
    log_joint <- sweep(loglik_mat, 2L, log(pmax(w, .Machine$double.eps)), "+")
    row_max   <- apply(log_joint, 1L, max)
    post      <- exp(log_joint - row_max)
    post      <- post / rowSums(post)

    ll_path[iter] <- sum(row_max + log(rowSums(exp(log_joint - row_max))))

    w_new <- pmax(colMeans(post), min_weight)
    w_new <- w_new / sum(w_new)

    if (max(abs(w_new - w)) < tol) {
      w <- w_new
      converged <- TRUE
      ll_path <- ll_path[seq_len(iter)]
      break
    }
    w <- w_new
  }

  if (!converged) ll_path <- ll_path[seq_len(max_iter)]

  structure(
    list(
      weights   = w,
      posterior = post,
      loglik    = ll_path[length(ll_path)],
      path      = ll_path,
      iter      = length(ll_path),
      converged = converged
    ),
    class = "ddcm_em_types"
  )
}

#' @export
print.ddcm_em_types <- function(x, ...) {
  cat("<ddcm_em_types>\n")
  cat(sprintf("  Converged : %s\n", x$converged))
  cat(sprintf("  Iter      : %d\n", x$iter))
  cat(sprintf("  Log-lik   : %.6f\n", x$loglik))
  cat("  Weights   : ", paste(sprintf("%.4f", x$weights), collapse = ", "), "\n", sep = "")
  invisible(x)
}
