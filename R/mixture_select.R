# Finite-Mixture type-count selection: select_n_types(), print.ddcm_type_selection()

# -- Type-count selection ------------------------------------------------------

#' Select the number of types in a finite-mixture model via BIC
#'
#' Fits [ddcm_mixture()] for \eqn{K = 1, 2, \ldots,} `max_types` types and
#' selects the number with the lowest BIC.  The fitted models for all K are
#' returned for inspection.
#'
#' @param data            Panel data.  Passed to [ddcm_mixture()].
#' @param formula         Model formula.  Passed to [ddcm_mixture()].
#' @param util_fn         Utility function.  Passed to [ddcm_mixture()].
#' @param theta_init_1type Numeric vector of starting utility values for a
#'   **single type**.  Replicated (with small Gaussian noise) for each
#'   additional type.
#' @param beta            Discount factor.  Passed to [ddcm_mixture()].
#' @param id_var          Panel unit identifier column.  Default `NULL`.
#' @param P               Optional `ddcm_transitions` object.  Default `NULL`.
#' @param gamma_init_1type Optional numeric vector of starting transition
#'   values for a single type, or `NULL`.
#' @param transition_model Optional `"ddcm_transition_model"`.  Default `NULL`.
#' @param shared          Named list of shared parameter names.  Default
#'   `list()`.
#' @param lower           Lower bounds on theta.  Default `-Inf`.
#' @param upper           Upper bounds on theta.  Default `Inf`.
#' @param lower_gamma     Lower bounds on gamma.  Default `-Inf`.
#' @param upper_gamma     Upper bounds on gamma.  Default `Inf`.
#' @param control         `nlminb` control list.  Default `list()`.
#' @param em_control      EM control list.  Default `list()`.
#' @param bellman_tol     Bellman convergence tolerance.  Default `1e-10`.
#' @param bellman_iter    Maximum Bellman iterations.  Default `10000L`.
#' @param inner_algo      Inner-loop algorithm.  Default `"auto"`.
#' @param engine          Compute engine.  Default `"auto"`.
#' @param error_dist      Error distribution.  Default `"ev1"`.
#' @param max_types  Maximum number of types to consider.  Default `4L`.
#' @param method     `"mle"` or `"em"`.  Passed to [ddcm_mixture()].
#' @param perturb_sd Standard deviation of Gaussian noise added to
#'   `theta_init_1type` when replicating starting values across types.
#'   Default `0.1`.
#' @param seed       Random seed for the perturbation.  Default `42L`.
#' @param verbose    Logical.  Print progress.  Default `TRUE`.
#' @param ...        Additional arguments passed to [ddcm_mixture()].
#'
#' @return An object of class `"ddcm_type_selection"` with elements:
#'   \describe{
#'     \item{`fits`}{Named list of `"ddcm_mixture"` objects for K = 1 to
#'       `max_types`.}
#'     \item{`bic_table`}{`data.frame` with columns `n_types`, `loglik`,
#'       `n_par`, `bic`, `aic`.}
#'     \item{`best_n_types`}{The K minimising BIC.}
#'     \item{`best_fit`}{The best-BIC `"ddcm_mixture"` object.}
#'   }
#'
#' @seealso [ddcm_mixture()]
#' @export
select_n_types <- function(data,
                           formula,
                           util_fn,
                           theta_init_1type,
                           beta,
                           id_var           = NULL,
                           P                = NULL,
                           gamma_init_1type = NULL,
                           transition_model = NULL,
                           shared           = list(),
                           lower            = -Inf,
                           upper            =  Inf,
                           lower_gamma      = -Inf,
                           upper_gamma      =  Inf,
                           control          = list(),
                           em_control       = list(),
                           bellman_tol      = 1e-10,
                           bellman_iter     = 10000L,
                           inner_algo       = "auto",
                           engine           = "auto",
                           error_dist       = "ev1",
                           max_types        = 4L,
                           method           = c("mle", "em"),
                           perturb_sd       = 0.1,
                           seed             = 42L,
                           verbose          = TRUE,
                           ...) {
  method    <- match.arg(method)
  max_types <- check_positive_integer(max_types, "max_types")

  if (!is.numeric(theta_init_1type)) {
    stop_ddcm("`theta_init_1type` must be a numeric vector (one type).")
  }

  .ddcm_restore_seed <- .ddcm_seed_guard(seed)
  on.exit(.ddcm_restore_seed(), add = TRUE)

  n_workers <- getOption("ddcm.workers", 1L)
  use_par   <- n_workers > 1L && max_types >= 3L &&
               requireNamespace("future.apply", quietly = TRUE)

  # Pre-generate all perturbation noise on the main thread so results are
  # reproducible regardless of the parallel/sequential execution path.
  noise_list <- lapply(seq_len(max_types), function(k) {
    lapply(seq_len(k), function(kk) {
      if (kk == 1L) rep(0.0, length(theta_init_1type))
      else stats::rnorm(length(theta_init_1type), sd = perturb_sd)
    })
  })
  if (!is.null(gamma_init_1type)) {
    gamma_noise_list <- lapply(seq_len(max_types), function(k) {
      lapply(seq_len(k), function(kk) {
        if (kk == 1L) rep(0.0, length(gamma_init_1type))
        else stats::rnorm(length(gamma_init_1type), sd = perturb_sd)
      })
    })
  } else {
    gamma_noise_list <- vector("list", max_types)
  }

  .fit_one_k <- function(k) {
    if (verbose) message(sprintf("[ddcm] select_n_types: fitting K = %d", k))

    theta_init_k <- lapply(seq_len(k), function(kk) {
      th <- theta_init_1type + noise_list[[k]][[kk]]
      names(th) <- names(theta_init_1type)
      th
    })
    gamma_init_k <- if (!is.null(gamma_init_1type)) {
      lapply(seq_len(k), function(kk) {
        g <- gamma_init_1type + gamma_noise_list[[k]][[kk]]
        names(g) <- names(gamma_init_1type)
        g
      })
    } else {
      NULL
    }
    names(theta_init_k) <- paste0("type", seq_len(k))
    if (!is.null(gamma_init_k)) names(gamma_init_k) <- paste0("type", seq_len(k))

    tryCatch(
      ddcm_mixture(
        data             = data,
        formula          = formula,
        util_fn          = util_fn,
        theta_init       = theta_init_k,
        beta             = beta,
        n_types          = k,
        id_var           = id_var,
        P                = P,
        gamma_init       = gamma_init_k,
        transition_model = transition_model,
        shared           = shared,
        method           = method,
        lower            = lower,
        upper            = upper,
        lower_gamma      = lower_gamma,
        upper_gamma      = upper_gamma,
        control          = control,
        em_control       = em_control,
        bellman_tol      = bellman_tol,
        bellman_iter     = bellman_iter,
        inner_algo       = inner_algo,
        engine           = engine,
        error_dist       = error_dist,
        ...
      ),
      error = function(e) {
        if (verbose) message(sprintf("[ddcm] select_n_types: K=%d failed: %s",
                                     k, conditionMessage(e)))
        NULL
      }
    )
  }

  if (use_par) {
    fits_list <- future.apply::future_lapply(
      seq_len(max_types), .fit_one_k,
      future.seed = TRUE
    )
  } else {
    fits_list <- lapply(seq_len(max_types), .fit_one_k)
  }
  names(fits_list) <- paste0("K", seq_len(max_types))

  bic_vals <- vapply(fits_list, function(f) if (is.null(f)) NA_real_ else f$bic, numeric(1L))
  aic_vals <- vapply(fits_list, function(f) if (is.null(f)) NA_real_ else f$aic, numeric(1L))
  ll_vals  <- vapply(fits_list, function(f) if (is.null(f)) NA_real_ else f$loglik, numeric(1L))
  np_vals  <- vapply(fits_list, function(f) if (is.null(f)) NA_integer_ else f$n_par, integer(1L))

  bic_tbl <- data.frame(
    n_types = seq_len(max_types),
    loglik  = ll_vals,
    n_par   = np_vals,
    bic     = bic_vals,
    aic     = aic_vals,
    row.names = NULL,
    stringsAsFactors = FALSE
  )

  finite_bic <- bic_vals[is.finite(bic_vals)]
  best_k <- if (length(finite_bic) == 0L) {
    NA_integer_
  } else {
    unname(which.min(bic_vals))
  }
  best_fit <- if (is.na(best_k)) NULL else fits_list[[best_k]]

  structure(
    list(
      fits         = fits_list,
      bic_table    = bic_tbl,
      best_n_types = best_k,
      best_fit     = best_fit
    ),
    class = "ddcm_type_selection"
  )
}

#' @export
print.ddcm_type_selection <- function(x, ...) {
  cat("<ddcm_type_selection>\n")
  if (!is.na(x$best_n_types)) {
    cat(sprintf("  Best K : %d types (lowest BIC)\n", x$best_n_types))
  } else {
    cat("  Best K : NA (all fits failed)\n")
  }
  cat("\nBIC table:\n")
  print(x$bic_table, row.names = FALSE)
  invisible(x)
}

