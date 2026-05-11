# Extension 9 — Simulation-Based Inference / Neural Posterior Estimation
#
# Trains an amortised posterior approximation q_phi(theta | T(x)) offline by:
#   1. Sampling (theta, x) pairs from the prior and the structural forward model.
#   2. Computing fixed-length summary statistics T(x) via compute_summary_stats().
#   3. Training a neural network (Gaussian posterior or affine coupling flow)
#      to maximise sum_r log q_phi(theta^(r) | T(x^(r))).
#   4. At inference time, evaluating q_phi at T(x_obs) instantaneously.
#
# Entry points (all require Suggests: torch):
#   sbi_simulate()   — generate (theta, T(x)) training pairs from a DGP
#   ddcm_sbi()       — run the full train pipeline; returns "ddcm_sbi" object
#   sbi_predict()    — draw posterior samples from a trained "ddcm_sbi" object
#
# Network architectures (controlled via the flow_spec argument):
#   type = "gaussian"  (default) — Conditional diagonal-Gaussian posterior
#         predicted by a MLP encoder.  Fast; suitable for unimodal posteriors.
#   type = "coupling"  — Affine coupling (RealNVP-style) normalising flow with
#         alternating-mask coupling layers conditioned on context T(x).
#         More expressive; handles multimodal and skewed posteriors.
#
# Optional dependency: torch (Suggests).
# Every entry point guards with .sbi_require_torch().
# Tests and examples must verify that Lantern is usable, not only that the
# torch namespace is installed.


# ── Torch guard ───────────────────────────────────────────────────────────────

.sbi_has_torch_runtime <- function() {
  if (!requireNamespace("torch", quietly = TRUE)) {
    return(FALSE)
  }

  isTRUE(tryCatch({
    torch::torch_tensor(1)
    TRUE
  }, error = function(e) FALSE))
}

.sbi_require_torch <- function() {
  if (!requireNamespace("torch", quietly = TRUE)) {
    stop_ddcm(
      'Package "torch" is required for neural posterior estimation. ',
      'Install it with: install.packages("torch")'
    )
  }

  if (!.sbi_has_torch_runtime()) {
    stop_ddcm(
      'Package "torch" is installed, but its Lantern runtime is not available. ',
      'Run torch::install_torch() to install the additional dependencies.'
    )
  }
}


# ── flow_spec validation ──────────────────────────────────────────────────────

.sbi_check_flow_spec <- function(spec, p_theta) {
  if (!is.list(spec)) {
    stop_ddcm("`flow_spec` must be a named list or an empty list().")
  }

  valid_types <- c("gaussian", "coupling")
  type <- tryCatch(
    match.arg(spec[["type"]] %||% "gaussian", valid_types),
    error = function(e) {
      stop_ddcm(
        '`flow_spec$type` must be one of "gaussian" or "coupling". Got: "',
        spec[["type"]], '".'
      )
    }
  )

  spec[["type"]]       <- type
  spec[["h_dim"]]      <- as.integer(spec[["h_dim"]]      %||% 64L)
  spec[["n_hidden"]]   <- as.integer(spec[["n_hidden"]]   %||% 2L)
  spec[["n_flows"]]    <- as.integer(spec[["n_flows"]]    %||% 4L)
  spec[["n_epochs"]]   <- as.integer(spec[["n_epochs"]]   %||% 100L)
  spec[["lr"]]         <- as.double(spec[["lr"]]           %||% 1e-3)
  spec[["batch_size"]] <- as.integer(spec[["batch_size"]] %||% 64L)

  if (spec[["h_dim"]] < 4L)
    stop_ddcm("`flow_spec$h_dim` must be >= 4.")
  if (spec[["n_hidden"]] < 1L)
    stop_ddcm("`flow_spec$n_hidden` must be >= 1.")
  if (spec[["n_flows"]] < 1L)
    stop_ddcm("`flow_spec$n_flows` must be >= 1.")
  if (is.na(spec[["n_epochs"]]) || spec[["n_epochs"]] < 1L)
    stop_ddcm("`flow_spec$n_epochs` must be >= 1.")
  if (is.na(spec[["batch_size"]]) || spec[["batch_size"]] < 1L)
    stop_ddcm("`flow_spec$batch_size` must be >= 1.")
  if (spec[["lr"]] <= 0)
    stop_ddcm("`flow_spec$lr` must be positive.")

  spec
}


# ── Prior sampling ────────────────────────────────────────────────────────────

# Sample n draws from a list of make_prior() objects.
# Returns an [n, p] numeric matrix with column names = param names.
.sbi_sample_prior <- function(prior_list, n) {
  nms <- vapply(prior_list, function(pr) pr$param, character(1L))

  # vapply over p priors, each returning a length-n vector → [n, p] matrix
  mat <- vapply(prior_list, function(pr) {
    h <- pr$hyper
    switch(pr$dist,
      normal    = stats::rnorm(n, mean = h[["mean"]], sd = h[["sd"]]),
      student_t = h[["location"]] + h[["scale"]] * stats::rt(n, df = h[["df"]]),
      cauchy    = stats::rcauchy(n, location = h[["location"]], scale = h[["scale"]]),
      uniform   = stats::runif(n, min = h[["lower"]], max = h[["upper"]]),
      stats::rnorm(n)
    )
  }, numeric(n))

  colnames(mat) <- nms
  mat
}


# ── Standardisation helpers ───────────────────────────────────────────────────

# Compute column-wise mean and sd; return list(mean, sd) both length-d vectors.
.sbi_scale_params <- function(mat) {
  m  <- colMeans(mat)
  sd <- apply(mat, 2L, stats::sd)
  sd[sd < 1e-8] <- 1.0   # avoid division by zero for constant features
  list(mean = m, sd = sd)
}

.sbi_scale_apply <- function(mat, params) {
  sweep(sweep(mat, 2L, params[["mean"]], "-"), 2L, params[["sd"]], "/")
}

.sbi_scale_invert <- function(mat, params) {
  sweep(mat, 2L, params[["sd"]], "*") + matrix(
    params[["mean"]], nrow = nrow(mat), ncol = ncol(mat), byrow = TRUE
  )
}


# ── Network builders ──────────────────────────────────────────────────────────

# Build a simple tanh MLP: in_d → [h_dim → ... → h_dim] → out_d
.sbi_mlp <- function(torch, in_d, out_d, h_dim, n_hidden) {
  layers <- list(torch$nn_linear(in_d, h_dim), torch$nn_tanh())
  for (i in seq_len(n_hidden - 1L)) {
    layers <- c(layers, list(torch$nn_linear(h_dim, h_dim), torch$nn_tanh()))
  }
  layers <- c(layers, list(torch$nn_linear(h_dim, out_d)))
  do.call(torch$nn_sequential, layers)
}


# Build conditional Gaussian posterior network.
# Uses a wrapper nn_module to register submodules for the optimizer; the
# actual log_prob / sample logic lives in closure functions that reference
# the individual sub-networks directly (avoids relying on nn_module's $ method
# dispatch which does not expose custom methods reliably in R's torch).
.sbi_build_gaussian <- function(p_theta, d_stats, h_dim, n_hidden, lr) {
  torch     <- asNamespace("torch")
  encoder   <- .sbi_mlp(torch, d_stats, h_dim, h_dim, n_hidden)
  mu_head   <- torch$nn_linear(h_dim, p_theta)
  lsig_head <- torch$nn_linear(h_dim, p_theta)

  # Wrap in a module so optimizer$parameters captures all three networks
  wrapper <- torch$nn_module(
    initialize = function() {
      self$enc  <- encoder
      self$mu   <- mu_head
      self$lsig <- lsig_head
    },
    forward = function(x) self$enc(x)  # dummy; use log_prob_fn / sample_fn
  )()

  log_prob_fn <- function(theta, stats) {
    h    <- encoder(stats)
    mu   <- mu_head(h)
    lsig <- lsig_head(h)$clamp(-5.0, 2.5)
    sig  <- lsig$exp()
    z    <- (theta - mu) / sig
    (-0.5) * (z$pow(2L)$sum(dim = 2L) +
                as.double(p_theta) * log(2.0 * pi)) - lsig$sum(dim = 2L)
  }

  sample_fn <- function(n_samp, stats_row) {
    h    <- encoder(stats_row)
    mu   <- mu_head(h)
    lsig <- lsig_head(h)$clamp(-5.0, 2.5)
    eps  <- torch$torch_randn(c(n_samp, p_theta),
                              dtype = torch$torch_float())
    mu + eps * lsig$exp()
  }

  list(
    wrapper     = wrapper,
    optimizer   = torch$optim_adam(wrapper$parameters, lr = lr),
    log_prob_fn = log_prob_fn,
    sample_fn   = sample_fn,
    type        = "gaussian",
    p_theta     = p_theta,
    d_stats     = d_stats
  )
}


# Build affine coupling (RealNVP-style) normalising flow.
# Same pattern as the Gaussian variant: wrapper module for optimizer,
# closure functions for the actual computation.
.sbi_build_coupling <- function(p_theta, d_stats, h_dim, n_hidden, n_flows, lr) {
  torch <- asNamespace("torch")

  p_A <- as.integer(floor(p_theta / 2L))
  p_B <- as.integer(p_theta - p_A)

  ctx_net <- .sbi_mlp(torch, d_stats, h_dim, h_dim, n_hidden)
  st_nets <- lapply(seq_len(n_flows), function(i) {
    cond_d <- if (i %% 2L == 1L) p_A else p_B
    tran_d <- if (i %% 2L == 1L) p_B else max(1L, p_A)
    .sbi_mlp(torch, cond_d + h_dim, 2L * tran_d, h_dim, n_hidden)
  })

  wrapper <- torch$nn_module(
    initialize = function() {
      self$ctx <- ctx_net
      self$st  <- torch$nn_module_list(st_nets)
    },
    forward = function(x) ctx_net(x)  # dummy
  )()

  # One coupling step: inverse direction (theta → z component)
  .coupling_inverse_step <- function(z, h, i) {
    if (i %% 2L == 1L) {
      if (p_A > 0L) {
        zc <- z[, seq_len(p_A), drop = FALSE]
        zt <- z[, (p_A + 1L):p_theta, drop = FALSE]
        si <- torch$torch_cat(list(zc, h), dim = 2L)
      } else {
        zt <- z; si <- h
      }
      dt <- p_B
    } else {
      if (p_A == 0L) return(list(z = z, ld = 0.0))
      zc <- z[, (p_A + 1L):p_theta, drop = FALSE]
      zt <- z[, seq_len(p_A), drop = FALSE]
      si <- torch$torch_cat(list(zc, h), dim = 2L)
      dt <- p_A
    }
    so  <- st_nets[[i]](si)
    s   <- so[, seq_len(dt), drop = FALSE]$tanh()
    tv  <- so[, (dt + 1L):(2L * dt), drop = FALSE]
    ztn <- (zt - tv) / s$exp()
    ld  <- -s$sum(dim = 2L)
    if (i %% 2L == 1L) {
      z_new <- if (p_A > 0L) torch$torch_cat(list(zc, ztn), dim = 2L) else ztn
    } else {
      z_new <- torch$torch_cat(list(ztn, zc), dim = 2L)
    }
    list(z = z_new, ld = ld)
  }

  # One coupling step: forward direction (z → theta component)
  .coupling_forward_step <- function(z, h, i) {
    if (i %% 2L == 1L) {
      if (p_A > 0L) {
        zc <- z[, seq_len(p_A), drop = FALSE]
        zt <- z[, (p_A + 1L):p_theta, drop = FALSE]
        si <- torch$torch_cat(list(zc, h), dim = 2L)
      } else {
        zt <- z; si <- h
      }
      dt <- p_B
    } else {
      if (p_A == 0L) return(z)
      zc <- z[, (p_A + 1L):p_theta, drop = FALSE]
      zt <- z[, seq_len(p_A), drop = FALSE]
      si <- torch$torch_cat(list(zc, h), dim = 2L)
      dt <- p_A
    }
    so  <- st_nets[[i]](si)
    s   <- so[, seq_len(dt), drop = FALSE]$tanh()
    tv  <- so[, (dt + 1L):(2L * dt), drop = FALSE]
    ztn <- zt * s$exp() + tv
    if (i %% 2L == 1L) {
      if (p_A > 0L) torch$torch_cat(list(zc, ztn), dim = 2L) else ztn
    } else {
      torch$torch_cat(list(ztn, zc), dim = 2L)
    }
  }

  # Inverse pass: theta → z (for training / log-density)
  log_prob_fn <- function(theta, stats) {
    h   <- ctx_net(stats)
    z   <- theta
    n_z <- z$shape[[1]]
    ld  <- torch$torch_zeros(n_z, dtype = z$dtype, device = z$device)
    for (i in seq_len(n_flows)) {
      res <- .coupling_inverse_step(z, h, i)
      z   <- res$z
      ld  <- ld + res$ld
    }
    lN <- (-0.5) * (z$pow(2L)$sum(dim = 2L) +
                      as.double(p_theta) * log(2.0 * pi))
    lN + ld
  }

  # Forward pass: z → theta (for sampling)
  sample_fn <- function(n_samp, stats_row) {
    h <- ctx_net(stats_row)
    # Expand context to [n_samp, h_dim] so torch_cat with z slices works
    h <- h$expand(c(as.integer(n_samp), -1L))
    z <- torch$torch_randn(c(n_samp, p_theta),
                           dtype = torch$torch_float())
    for (i in rev(seq_len(n_flows))) {
      z <- .coupling_forward_step(z, h, i)
    }
    z
  }

  list(
    wrapper     = wrapper,
    optimizer   = torch$optim_adam(wrapper$parameters, lr = lr),
    log_prob_fn = log_prob_fn,
    sample_fn   = sample_fn,
    type        = "coupling",
    p_theta     = p_theta,
    d_stats     = d_stats
  )
}


# Build a flow object from a validated flow_spec.
# Returned list always has: wrapper, optimizer, log_prob_fn, sample_fn, type.
.sbi_build_flow <- function(p_theta, d_stats, flow_spec) {
  if (flow_spec[["type"]] == "gaussian") {
    .sbi_build_gaussian(
      p_theta  = p_theta,
      d_stats  = d_stats,
      h_dim    = flow_spec[["h_dim"]],
      n_hidden = flow_spec[["n_hidden"]],
      lr       = flow_spec[["lr"]]
    )
  } else {
    .sbi_build_coupling(
      p_theta  = p_theta,
      d_stats  = d_stats,
      h_dim    = flow_spec[["h_dim"]],
      n_hidden = flow_spec[["n_hidden"]],
      n_flows  = flow_spec[["n_flows"]],
      lr       = flow_spec[["lr"]]
    )
  }
}


# ── Training ──────────────────────────────────────────────────────────────────

# Train the flow on standardised (thetas_std, stats_std) matrices.
# Both are already z-scored by the caller.
# Returns a list with the updated flow_obj and the final epoch NLL.
.sbi_train_flow <- function(flow_obj, thetas_std, stats_std, flow_spec,
                             verbose = FALSE) {
  torch      <- asNamespace("torch")
  model      <- flow_obj[["wrapper"]]
  optimizer  <- flow_obj[["optimizer"]]
  log_prob_fn <- flow_obj[["log_prob_fn"]]
  n_epochs   <- flow_spec[["n_epochs"]]
  batch_size <- flow_spec[["batch_size"]]
  n          <- nrow(thetas_std)

  theta_t <- torch$torch_tensor(thetas_std, dtype = torch$torch_float())
  stats_t <- torch$torch_tensor(stats_std,  dtype = torch$torch_float())

  model$train()
  last_loss <- NA_real_

  for (epoch in seq_len(n_epochs)) {
    perm <- sample.int(n)
    n_batches <- ceiling(n / batch_size)
    epoch_loss <- 0.0

    for (b in seq_len(n_batches)) {
      start <- (b - 1L) * batch_size + 1L
      end   <- min(b * batch_size, n)
      idx   <- perm[start:end]

      optimizer$zero_grad()
      logp <- log_prob_fn(theta_t[idx, , drop = FALSE],
                         stats_t[idx, , drop = FALSE])
      loss <- -logp$mean()
      loss$backward()
      # Gradient clipping for stability
      torch$nn_utils_clip_grad_norm_(model$parameters, max_norm = 5.0)
      optimizer$step()

      epoch_loss <- epoch_loss + as.numeric(loss$item()) * length(idx)
    }

    epoch_loss <- epoch_loss / n

    if (verbose && (epoch %% max(1L, n_epochs %/% 10L) == 0L)) {
      message(sprintf("[ddcm_sbi] epoch %d / %d  NLL = %.4f",
                      epoch, n_epochs, epoch_loss))
    }

    last_loss <- epoch_loss
  }

  model$eval()
  flow_obj[["train_loss"]]  <- last_loss
  flow_obj
}


# ── sbi_simulate ──────────────────────────────────────────────────────────────

#' Simulate (theta, summary-statistic) training pairs for SBI
#'
#' Draws `n_simulations` parameter vectors from the prior, re-solves the
#' Bellman equation for each, simulates a synthetic panel, and computes
#' summary statistics.  The resulting dataset is the training corpus for
#' [ddcm_sbi()].
#'
#' @param dgp A `"ddcm_dgp"` object created by [new_dgp()].  May be solved or
#'   unsolved; [solve_dgp()] is called automatically for each sampled theta.
#' @param prior A list of [make_prior()] objects, one per parameter.  Must
#'   cover every name in `names(dgp$theta)`.
#' @param n_simulations Positive integer.  Number of (theta, data) pairs to draw.
#'   Default `500L`.
#' @param n_agents Positive integer.  Agents per simulated panel.
#'   Default `200L`.
#' @param n_periods Positive integer.  Periods per agent per simulation.
#'   Default `60L`.
#' @param burn_in Non-negative integer.  Burn-in periods per agent.
#'   Default `50L`.
#' @param summary_stats_fn Optional function with signature
#'   `function(dt, n_states, action_var, state_var, action_levels)` returning
#'   a numeric vector.  Defaults to [compute_summary_stats()].
#' @param action_var Character scalar.  Action column name.  Default `"action"`.
#' @param state_var  Character scalar.  State column  name.  Default `"state_id"`.
#' @param seed Optional integer seed for reproducibility.
#' @param verbose Logical.  Print progress.  Default `FALSE`.
#'
#' @return An object of class `"ddcm_sbi_simdata"` with fields:
#' \describe{
#'   \item{`thetas`}{Numeric matrix \eqn{n_\text{sim} \times p} of sampled parameters.}
#'   \item{`stats`}{Numeric matrix \eqn{n_\text{sim} \times d} of summary statistics.}
#'   \item{`param_names`}{Names of the `p` parameters.}
#'   \item{`n_states`}{Number of states.}
#'   \item{`n_actions`}{Number of actions.}
#'   \item{`action_levels`}{Action level labels.}
#'   \item{`action_var`,`state_var`}{Column names used.}
#' }
#'
#' @seealso [ddcm_sbi()], [compute_summary_stats()]
#' @export
sbi_simulate <- function(dgp,
                         prior,
                         n_simulations    = 500L,
                         n_agents         = 200L,
                         n_periods        = 60L,
                         burn_in          = 50L,
                         summary_stats_fn = NULL,
                         action_var       = "action",
                         state_var        = "state_id",
                         seed             = NULL,
                         verbose          = FALSE) {
  if (!inherits(dgp, "ddcm_dgp")) {
    stop_ddcm("`dgp` must be a `\"ddcm_dgp\"` object from new_dgp().")
  }
  if (!is.list(prior) || length(prior) == 0L) {
    stop_ddcm("`prior` must be a non-empty list of make_prior() objects.")
  }
  if (!all(vapply(prior, inherits, logical(1L), "ddcm_prior"))) {
    stop_ddcm("Every element of `prior` must be a `ddcm_prior` from make_prior().")
  }

  n_simulations <- check_positive_integer(n_simulations, "n_simulations")
  n_agents      <- check_positive_integer(n_agents,      "n_agents")
  n_periods     <- check_positive_integer(n_periods,     "n_periods")
  burn_in       <- as.integer(burn_in)
  if (burn_in < 0L) stop_ddcm("`burn_in` must be a non-negative integer.")

  param_names   <- vapply(prior, function(pr) pr$param, character(1L))
  n_states      <- dgp$n_states
  n_actions     <- dgp$n_actions
  action_levels <- as.character(dgp$action_levels)

  if (is.null(summary_stats_fn)) {
    summary_stats_fn <- function(dt)
      compute_summary_stats(dt,
                            n_states      = n_states,
                            action_var    = action_var,
                            state_var     = state_var,
                            action_levels = action_levels)
  }

  if (!is.null(seed)) set.seed(seed)

  # Sample all theta draws up-front on the main thread (reproducible RNG)
  theta_mat <- .sbi_sample_prior(prior, n_simulations)

  # Pre-allocate result matrices
  d_stats  <- length(summary_stats_fn(
    .sbi_tiny_panel(n_states, action_levels)
  ))
  all_thetas <- matrix(NA_real_, nrow = n_simulations, ncol = length(param_names))
  all_stats  <- matrix(NA_real_, nrow = n_simulations, ncol = d_stats)
  colnames(all_thetas) <- param_names

  n_workers <- getOption("ddcm.workers", 1L)
  use_par   <- n_workers > 1L && n_simulations > 1L &&
               requireNamespace("future.apply", quietly = TRUE)

  .one_sim <- function(r) {
    if (verbose && r %% max(1L, n_simulations %/% 10L) == 0L) {
      message(sprintf("[sbi_simulate] %d / %d", r, n_simulations))
    }
    theta_r <- theta_mat[r, ]
    result  <- tryCatch({
      dgp_r         <- dgp
      dgp_r$theta   <- theta_r
      dgp_r$solved  <- FALSE
      dgp_r <- suppressMessages(
        solve_dgp(dgp_r, tol = 1e-7, max_iter = 3000L)
      )
      sim_r <- simulate_dgp(
        dgp_r,
        n_agents  = n_agents,
        n_periods = n_periods,
        burn_in   = burn_in,
        seed      = if (!is.null(seed)) seed + r else NULL,
        verbose   = FALSE
      )
      sim_r_std <- .sbi_rename_sim(sim_r, action_var, state_var)
      list(theta = theta_r, stats = summary_stats_fn(sim_r_std))
    }, error = function(e) {
      if (verbose) message(sprintf("[sbi_simulate] simulation %d failed: %s",
                                   r, conditionMessage(e)))
      NULL
    })
    result
  }

  if (use_par) {
    sim_results <- future.apply::future_lapply(
      seq_len(n_simulations), .one_sim,
      future.seed = TRUE
    )
  } else {
    sim_results <- lapply(seq_len(n_simulations), .one_sim)
  }

  n_failed <- 0L
  for (r in seq_len(n_simulations)) {
    res <- sim_results[[r]]
    if (!is.null(res)) {
      all_thetas[r, ] <- res$theta
      all_stats[r, ]  <- res$stats
    } else {
      n_failed <- n_failed + 1L
    }
  }

  ok <- !is.na(all_thetas[, 1L])
  if (n_failed > 0L) {
    warning(sprintf(
      "[sbi_simulate] %d / %d simulations failed and were dropped.",
      n_failed, n_simulations
    ))
  }
  min_ok <- max(2L, ceiling(n_simulations / 2L))
  if (sum(ok) < min_ok) {
    stop_ddcm(
      sum(ok), " out of ", n_simulations,
      " simulations succeeded (minimum: ", min_ok, ").",
      " Check your DGP and prior specification."
    )
  }

  colnames(all_stats) <- names(summary_stats_fn(
    .sbi_tiny_panel(n_states, action_levels)
  ))

  structure(
    list(
      thetas        = all_thetas[ok, , drop = FALSE],
      stats         = all_stats[ok, , drop = FALSE],
      param_names   = param_names,
      n_states      = n_states,
      n_actions     = n_actions,
      action_levels = action_levels,
      action_var    = action_var,
      state_var     = state_var
    ),
    class = "ddcm_sbi_simdata"
  )
}


# Helper: rename simulate_dgp() output columns to match user column convention.
.sbi_rename_sim <- function(sim, action_var, state_var) {
  nm <- names(sim)
  # simulate_dgp uses "action" and "state_id"; map to requested names
  if (!"action"   %in% nm && action_var %in% nm) return(sim)
  if (!"state_id" %in% nm && state_var  %in% nm) return(sim)

  out <- as.data.frame(sim)

  if ("action"   %in% names(out) && action_var != "action") {
    out[[action_var]] <- out[["action"]]
  }
  if ("state_id" %in% names(out) && state_var != "state_id") {
    out[[state_var]] <- out[["state_id"]]
  }
  out
}


# Helper: create a minimal 1-row panel to probe summary_stats_fn dimensions.
.sbi_tiny_panel <- function(n_states, action_levels) {
  data.frame(
    state_id = seq_len(n_states),
    action   = rep(action_levels[[1L]], n_states),
    stringsAsFactors = FALSE
  )
}


# ── ddcm_sbi ─────────────────────────────────────────────────────────────────

#' Train a neural posterior estimator for a DDC model
#'
#' Trains an amortised approximate posterior \eqn{q_\phi(\theta \mid T(\mathbf{x}))}
#' via Simulation-Based Inference (SBI / SNPE).  The network is trained offline
#' on `n_simulations` (theta, data) pairs sampled from the prior and the
#' structural forward model.  At inference time, posterior draws for any
#' observed dataset can be obtained in milliseconds via [sbi_predict()].
#'
#' @param dgp A **solved** `"ddcm_dgp"` object (from [solve_dgp()]).  Used as
#'   the template for the forward simulation.
#' @param prior A list of [make_prior()] objects, one per structural parameter.
#'   Must cover every name in `names(dgp$theta)`.
#' @param n_simulations Positive integer.  Simulated (theta, data) pairs.
#'   Default `500L`.  More simulations produce better-calibrated posteriors at
#'   higher computational cost.
#' @param n_agents Positive integer.  Agents per forward simulation.
#'   Default `200L`.
#' @param n_periods Positive integer.  Periods per agent per simulation.
#'   Default `60L`.
#' @param burn_in Non-negative integer.  Burn-in periods.  Default `50L`.
#' @param summary_stats_fn Optional custom summary-statistics function; see
#'   [compute_summary_stats()].  Defaults to [compute_summary_stats()].
#' @param flow_spec Named list controlling the neural network architecture and
#'   training.  Recognised fields:
#'   \describe{
#'     \item{`type`}{`"gaussian"` (default) or `"coupling"`.}
#'     \item{`h_dim`}{Hidden-layer width.  Default `64L`.}
#'     \item{`n_hidden`}{Number of hidden layers.  Default `2L`.}
#'     \item{`n_flows`}{Coupling layers (`"coupling"` only).  Default `4L`.}
#'     \item{`n_epochs`}{Training epochs.  Default `100L`.}
#'     \item{`lr`}{Adam learning rate.  Default `1e-3`.}
#'     \item{`batch_size`}{Mini-batch size.  Default `64L`.}
#'   }
#' @param action_var Character scalar.  Action column name.  Default `"action"`.
#' @param state_var  Character scalar.  State column  name.  Default `"state_id"`.
#' @param seed Optional integer seed.
#' @param verbose Logical.  Print progress.  Default `FALSE`.
#'
#' @return An object of class `"ddcm_sbi"`.  Use [sbi_predict()] to draw
#'   posterior samples for an observed dataset; use [coef.ddcm_sbi()] for the
#'   posterior mean; [summary.ddcm_sbi()] for a credible-interval table.
#'
#' @section Dependencies:
#'   Requires the `torch` package (listed under `Suggests`) and a usable
#'   Lantern runtime. Install the package with `install.packages("torch")`,
#'   then run `torch::install_torch()` to install the additional runtime
#'   dependencies.
#'
#' @examples
#' \donttest{
#' if (requireNamespace("torch", quietly = TRUE) &&
#'     isTRUE(tryCatch({ torch::torch_tensor(1); TRUE }, error = function(e) FALSE))) {
#'   library(ddcm)
#'
#'   # 1. Define a bus-replacement DGP
#'   S <- 8L
#'   P_m <- Matrix::sparseMatrix(
#'     i    = c(seq_len(S - 1L), seq_len(S - 1L), S),
#'     j    = c(seq_len(S - 1L), 2L:S,            S),
#'     x    = c(rep(0.3, S - 1L), rep(0.7, S - 1L), 1.0),
#'     dims = c(S, S)
#'   )
#'   P_r <- Matrix::sparseMatrix(i = seq_len(S), j = rep(1L, S), x = rep(1.0, S), dims = c(S, S))
#'   bus_util <- function(theta, S, K) {
#'     cbind(theta["cost"] * seq_len(S), rep(theta["RC"], S))
#'   }
#'   dgp <- new_dgp(bus_util,
#'                  theta       = c(cost = -0.08, RC = -9.0),
#'                  transitions = list(maintain = P_m, replace = P_r),
#'                  beta        = 0.9)
#'   dgp <- solve_dgp(dgp)
#'
#'   # 2. Specify a prior and train the posterior
#'   prior <- list(
#'     make_prior("cost", "normal",  mean = 0, sd = 0.5),
#'     make_prior("RC",   "normal",  mean = -9, sd = 3)
#'   )
#'   fit <- ddcm_sbi(dgp, prior, n_simulations = 200L,
#'                   n_agents = 50L, n_periods = 30L,
#'                   flow_spec = list(n_epochs = 50L), seed = 42L)
#'
#'   # 3. Simulate an observed dataset and draw posterior samples
#'   obs <- simulate_dgp(dgp, n_agents = 100, n_periods = 40, seed = 99L)
#'   draws <- sbi_predict(fit, obs, n_samples = 500L)
#'   colMeans(draws)   # posterior means ≈ c(cost = -0.08, RC = -9.0)
#' }
#' }
#'
#' @seealso [sbi_predict()], [sbi_simulate()], [compute_summary_stats()],
#'   [ddcm_bayes()] for exact MCMC inference
#' @export
ddcm_sbi <- function(dgp,
                     prior,
                     n_simulations    = 500L,
                     n_agents         = 200L,
                     n_periods        = 60L,
                     burn_in          = 50L,
                     summary_stats_fn = NULL,
                     flow_spec        = list(),
                     action_var       = "action",
                     state_var        = "state_id",
                     seed             = NULL,
                     verbose          = FALSE) {
  .sbi_require_torch()

  if (!inherits(dgp, "ddcm_dgp")) {
    stop_ddcm("`dgp` must be a `\"ddcm_dgp\"` object from new_dgp().")
  }
  if (!is.list(prior) || length(prior) == 0L) {
    stop_ddcm("`prior` must be a non-empty list of make_prior() objects.")
  }

  p_theta     <- length(prior)
  param_names <- vapply(prior, function(pr) pr$param, character(1L))
  flow_spec   <- .sbi_check_flow_spec(flow_spec, p_theta)

  # ── Step 1: simulate training corpus ────────────────────────────────────────
  if (verbose) message("[ddcm_sbi] Step 1 / 3: simulating training corpus ...")

  simdata <- sbi_simulate(
    dgp              = dgp,
    prior            = prior,
    n_simulations    = n_simulations,
    n_agents         = n_agents,
    n_periods        = n_periods,
    burn_in          = burn_in,
    summary_stats_fn = summary_stats_fn,
    action_var       = action_var,
    state_var        = state_var,
    seed             = seed,
    verbose          = verbose
  )

  thetas <- simdata$thetas
  stats  <- simdata$stats
  d_stats <- ncol(stats)

  # ── Step 2: standardise ──────────────────────────────────────────────────────
  theta_scale <- .sbi_scale_params(thetas)
  stats_scale <- .sbi_scale_params(stats)

  thetas_std <- .sbi_scale_apply(thetas, theta_scale)
  stats_std  <- .sbi_scale_apply(stats,  stats_scale)

  # ── Step 3: build and train flow ─────────────────────────────────────────────
  if (verbose) message("[ddcm_sbi] Step 2 / 3: building network ...")
  flow_obj <- .sbi_build_flow(p_theta, d_stats, flow_spec)

  if (verbose) message("[ddcm_sbi] Step 3 / 3: training (",
                       flow_spec[["n_epochs"]], " epochs) ...")
  flow_obj <- .sbi_train_flow(flow_obj, thetas_std, stats_std, flow_spec, verbose)

  # Attach standardisation parameters (needed at prediction time)
  flow_obj[["theta_scale"]] <- theta_scale
  flow_obj[["stats_scale"]] <- stats_scale
  flow_obj[["stat_names"]]  <- colnames(stats)

  structure(
    list(
      flow             = flow_obj,
      prior            = prior,
      n_simulations    = nrow(thetas),
      n_params         = p_theta,
      param_names      = param_names,
      n_states         = simdata$n_states,
      n_actions        = simdata$n_actions,
      action_levels    = simdata$action_levels,
      action_var       = action_var,
      state_var        = state_var,
      summary_stats_fn = summary_stats_fn,
      flow_spec        = flow_spec,
      train_loss       = flow_obj[["train_loss"]]
    ),
    class = "ddcm_sbi"
  )
}


# ── sbi_predict ───────────────────────────────────────────────────────────────

#' Draw posterior samples from a trained SBI model
#'
#' Computes summary statistics from the observed dataset `dt`, standardises
#' them using the training-time statistics, and draws `n_samples` samples from
#' the amortised posterior \eqn{q_\phi(\theta \mid T(\mathbf{x}_\text{obs}))}.
#'
#' @param fit  A `"ddcm_sbi"` object returned by [ddcm_sbi()].
#' @param dt   The observed dataset.  Must have state and action columns
#'   matching those used during training.
#' @param n_samples Positive integer.  Number of posterior draws.
#'   Default `1000L`.
#' @param action_var Character scalar.  Action column name; defaults to
#'   `fit$action_var`.
#' @param state_var Character scalar.  State column name; defaults to
#'   `fit$state_var`.
#' @param seed Optional integer seed.
#'
#' @return A numeric matrix of class `"ddcm_sbi_samples"` with dimensions
#'   `n_samples × p`.  Column names are the structural parameter names.
#'   Use `colMeans()` for the posterior mean, `apply(..., 2, quantile)` for
#'   credible intervals.
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("torch", quietly = TRUE) &&
#'     isTRUE(tryCatch({ torch::torch_tensor(1); TRUE }, error = function(e) FALSE))) {
#'   # (after training fit via ddcm_sbi())
#'   draws <- sbi_predict(fit, obs_data, n_samples = 1000L)
#'   round(colMeans(draws), 3)
#' }
#' }
#'
#' @seealso [ddcm_sbi()], [sbi_simulate()]
#' @export
sbi_predict <- function(fit,
                        dt,
                        n_samples  = 1000L,
                        action_var = NULL,
                        state_var  = NULL,
                        seed       = NULL) {
  .sbi_require_torch()

  if (!inherits(fit, "ddcm_sbi")) {
    stop_ddcm("`fit` must be a `\"ddcm_sbi\"` object from ddcm_sbi().")
  }
  if (!is.data.frame(dt)) {
    stop_ddcm("`dt` must be a data.frame or data.table.")
  }
  n_samples <- check_positive_integer(n_samples, "n_samples")

  action_var <- action_var %||% fit$action_var
  state_var  <- state_var  %||% fit$state_var

  if (!is.null(seed)) set.seed(seed)

  # ── Compute observed summary statistics ──────────────────────────────────────
  ss_fn <- fit$summary_stats_fn %||% function(d)
    compute_summary_stats(d,
                          n_states      = fit$n_states,
                          action_var    = action_var,
                          state_var     = state_var,
                          action_levels = fit$action_levels)

  obs_stats <- ss_fn(dt)

  # Align stat names with training data
  train_nms <- fit$flow[["stat_names"]]
  if (!is.null(train_nms)) {
    missing_nms <- setdiff(train_nms, names(obs_stats))
    if (length(missing_nms) > 0L) {
      stop_ddcm(
        "Summary statistics are missing features expected from training: ",
        paste(missing_nms, collapse = ", "), "."
      )
    }
    obs_stats <- obs_stats[train_nms]
  }

  # Standardise using training-time statistics
  obs_std <- (obs_stats - fit$flow[["stats_scale"]][["mean"]]) /
    fit$flow[["stats_scale"]][["sd"]]

  # ── Sample from the posterior ─────────────────────────────────────────────
  torch     <- asNamespace("torch")
  wrapper   <- fit$flow[["wrapper"]]
  sample_fn <- fit$flow[["sample_fn"]]
  wrapper$eval()

  stats_t <- torch$torch_tensor(
    matrix(as.numeric(obs_std), nrow = 1L),
    dtype = torch$torch_float()
  )

  draws_std <- torch$with_no_grad(
    sample_fn(n_samples, stats_t)
  )
  draws_std_r <- as.matrix(draws_std$detach()$to(dtype = torch$torch_float()))

  # Unstandardise back to original parameter space
  draws <- .sbi_scale_invert(draws_std_r, fit$flow[["theta_scale"]])

  colnames(draws) <- fit$param_names

  structure(draws, class = c("ddcm_sbi_samples", "matrix"))
}
