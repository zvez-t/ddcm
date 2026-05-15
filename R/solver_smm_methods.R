# S3 methods for SMM and GMM result objects.


# ── S3 methods — ddcm_smm ─────────────────────────────────────────────────────

#' @export
print.ddcm_smm <- function(x, ...) {
  cat("<ddcm_smm>\n")
  cat(sprintf("  Converged        : %s\n",   x$converged))
  cat(sprintf("  SMM objective    : %.6g\n", x$obj_value))
  cat(sprintf("  Agents simulated : %d\n",   x$n_sim_smm))
  cat(sprintf("  optim status     : %d\n",   x$optimizer$convergence))
  cat(sprintf("  optim iterations : %d\n",   x$optimizer$counts["function"]))
  nms <- names(x$theta)
  if (is.null(nms)) nms <- paste0("theta[", seq_along(x$theta), "]")
  cat(sprintf("  Parameters       : %s\n",
              paste(nms, sprintf("%.4f", x$theta), sep = " = ", collapse = ",  ")))
  invisible(x)
}

#' @export
coef.ddcm_smm <- function(object, ...) object$theta

#' @export
logLik.ddcm_smm <- function(object, ...) {
  stop_ddcm(
    "SMM has no log-likelihood. ",
    "Use `object$obj_value` for the minimised SMM objective, or ",
    "`vcov()` for parameter uncertainty via the delta method.")
}


# ── S3 methods — ddcm_gmm ─────────────────────────────────────────────────────

#' @export
print.ddcm_gmm <- function(x, ...) {
  cat("<ddcm_gmm>\n")
  cat(sprintf("  Converged        : %s\n",   x$converged))
  cat(sprintf("  GMM objective    : %.6g\n", x$obj_value))
  cat(sprintf("  optim status     : %d\n",   x$optimizer$convergence))
  cat(sprintf("  optim iterations : %d\n",   x$optimizer$counts["function"]))
  nms <- names(x$theta)
  if (is.null(nms)) nms <- paste0("theta[", seq_along(x$theta), "]")
  cat(sprintf("  Parameters       : %s\n",
              paste(nms, sprintf("%.4f", x$theta), sep = " = ", collapse = ",  ")))
  invisible(x)
}

#' @export
coef.ddcm_gmm <- function(object, ...) object$theta

#' @export
logLik.ddcm_gmm <- function(object, ...) {
  stop_ddcm(
    "GMM has no log-likelihood. ",
    "Use `object$obj_value` for the minimised GMM objective, or ",
    "`vcov()` for parameter uncertainty via the delta method.")
}