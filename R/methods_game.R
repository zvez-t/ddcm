# S3 methods for "ddcm_game" objects.
#
# Provides: print, summary, coef, logLik, plot for fitted dynamic game models.
# equilibrium_ccps() is defined in equilibrium.R.


# ── print ─────────────────────────────────────────────────────────────────────

#' Print a fitted dynamic game model
#'
#' @param x   A `"ddcm_game"` object from [ddcm_game()].
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.ddcm_game <- function(x, ...) {
  K <- length(x$game$action_sets[[1L]])
  N <- x$n_agents

  cat(sprintf("<ddcm_game>  %d-player Dynamic Game\n", N))
  cat(sprintf("  Algorithm  : %s\n", toupper(x$algorithm)))
  cat(sprintf("  Agents     : %s\n", paste(x$agent_names, collapse = ", ")))
  cat(sprintf("  Actions    : %d per agent\n", K))
  cat(sprintf("  Beta       : %.4f\n", x$game$beta))
  cat(sprintf("  Joint states: %d\n", x$joint_state_space$n_states))
  cat(sprintf("  Converged  : %s\n", x$converged))
  if (!is.na(x$loglik)) {
    cat(sprintf("  Log-lik    : %.4f\n", x$loglik))
  }

  for (nm in x$agent_names) {
    th <- x$theta[[nm]]
    nms_th <- names(th)
    if (is.null(nms_th)) nms_th <- paste0(nm, "_theta[", seq_along(th), "]")
    cat(sprintf("  Agent '%s' parameters:\n", nm))
    for (i in seq_along(th)) {
      cat(sprintf("    %-24s %10.6f\n", nms_th[i], th[i]))
    }
  }

  invisible(x)
}


# ── summary ───────────────────────────────────────────────────────────────────

#' Summarise a fitted dynamic game model
#'
#' @param object A `"ddcm_game"` object.
#' @param ...    Ignored.
#' @return An object of class `"summary.ddcm_game"`, auto-printed as a table.
#' @export
summary.ddcm_game <- function(object, ...) {
  agent_names <- object$agent_names
  N <- object$n_agents

  # Per-agent coefficient tables (point estimates only; SE not available
  # from NPL/BBL without a bootstrap or sandwich estimator)
  coef_list <- lapply(agent_names, function(nm) {
    th  <- object$theta[[nm]]
    nms <- names(th)
    if (is.null(nms)) nms <- paste0(nm, "_theta[", seq_along(th), "]")
    data.frame(
      agent    = nm,
      param    = nms,
      estimate = as.numeric(th),
      stringsAsFactors = FALSE
    )
  })
  coef_tbl <- do.call(rbind, coef_list)

  # Equilibrium check
  eq_check <- tryCatch(
    check_equilibrium(object),
    error = function(e) NULL
  )

  out <- structure(
    list(
      coef_tbl    = coef_tbl,
      loglik      = object$loglik,
      converged   = object$converged,
      n_agents    = N,
      agent_names = agent_names,
      algorithm   = object$algorithm,
      eq_check    = eq_check
    ),
    class = "summary.ddcm_game"
  )
  print(out)
  invisible(out)
}


#' @export
print.summary.ddcm_game <- function(x, ...) {
  cat(sprintf("<summary.ddcm_game>  %d-player game  |  algorithm: %s\n",
              x$n_agents, toupper(x$algorithm)))
  cat(sprintf("  Converged : %s\n", x$converged))
  if (!is.na(x$loglik)) {
    cat(sprintf("  Log-lik   : %.4f\n", x$loglik))
  }

  cat("\nParameter estimates:\n")
  for (nm in x$agent_names) {
    tbl_i <- x$coef_tbl[x$coef_tbl$agent == nm, , drop = FALSE]
    cat(sprintf("  Agent '%s':\n", nm))
    for (j in seq_len(nrow(tbl_i))) {
      cat(sprintf("    %-24s  %10.6f\n",
                  tbl_i$param[j], tbl_i$estimate[j]))
    }
  }

  if (!is.null(x$eq_check)) {
    cat("\nEquilibrium check (max CCP deviation per agent):\n")
    dev <- x$eq_check$max_dev
    for (nm in names(dev)) {
      flag <- if (dev[[nm]] < x$eq_check$tol) "OK" else "!!"
      cat(sprintf("  %-20s  %.2e  [%s]\n", nm, dev[[nm]], flag))
    }
    cat(sprintf("  Is MPE (tol = %.0e): %s\n",
                x$eq_check$tol, x$eq_check$is_equilibrium))
  }

  invisible(x)
}


# ── coef ──────────────────────────────────────────────────────────────────────

#' Extract per-agent parameters from a fitted game model
#'
#' @param object A `"ddcm_game"` object.
#' @param agent  Character scalar.  When supplied, returns only that agent's
#'   parameter vector.  Default `NULL` returns the full named list.
#' @param ...    Ignored.
#' @return A named list of parameter vectors (or a single vector when `agent`
#'   is specified).
#' @export
coef.ddcm_game <- function(object, agent = NULL, ...) {
  if (!is.null(agent)) {
    if (!agent %in% object$agent_names) {
      stop_ddcm("Agent '", agent, "' not found in the fitted model.")
    }
    return(object$theta[[agent]])
  }
  object$theta
}


# ── logLik ────────────────────────────────────────────────────────────────────

#' Log-likelihood of a fitted game model
#'
#' Returns the total pseudo-log-likelihood (NPL) or `NA` (BBL).
#'
#' @param object A `"ddcm_game"` object.
#' @param ...    Ignored.
#' @return A numeric scalar of class `"logLik"`.
#' @export
logLik.ddcm_game <- function(object, ...) {
  val <- object$loglik
  if (is.na(val)) {
    structure(NA_real_, class = "logLik", df = NA_integer_)
  } else {
    n_par <- sum(vapply(object$theta, length, integer(1L)))
    structure(val, class = "logLik", df = n_par)
  }
}


# ── plot ──────────────────────────────────────────────────────────────────────

#' Plot per-agent CCP matrices as heatmaps
#'
#' @description
#' Produces one base-graphics image per agent showing the S × K CCP matrix as
#' a colour-coded heat map.  Higher probabilities are darker.
#'
#' @param x   A `"ddcm_game"` object.
#' @param ... Additional arguments passed to [graphics::image()].
#' @return Invisibly returns `x`.
#' @export
plot.ddcm_game <- function(x, ...) {
  agent_names <- x$agent_names
  N <- x$n_agents

  old_par <- .ddcm_par_bump(mfrow = c(1L, N), mar = c(4.2, 4.2, 2.8, 1.2))
  on.exit(graphics::par(old_par), add = TRUE)

  for (nm in agent_names) {
    ccp_i <- x$ccps[[nm]]
    S_i   <- nrow(ccp_i)
    K_i   <- ncol(ccp_i)

    graphics::image(
      x    = seq_len(K_i),
      y    = seq_len(S_i),
      z    = t(ccp_i),
      col  = .ddcm_heatmap_pal(64L, "grey"),
      xlab = "Action",
      ylab = "State",
      main = paste0("CCPs: agent '", nm, "'"),
      ...
    )
    graphics::box(col = .ddcm_col()$grid)
  }

  invisible(x)
}
