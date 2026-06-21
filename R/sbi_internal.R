# Internal helpers for simulation-based inference.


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


# ── Flow persistence (survives saveRDS / knitr cache) ─────────────────────────

# Extract trained weights as plain R arrays (torch tensors are not serialisable).
.sbi_state_dict_to_r <- function(flow) {
  wrapper <- flow[["wrapper"]]
  if (is.null(wrapper)) {
    return(NULL)
  }

  sd <- wrapper$state_dict()
  stats::setNames(
    lapply(sd, function(t) {
      as.array(t$to(device = "cpu")$detach())
    }),
    names(sd)
  )
}

.sbi_load_state_dict_from_r <- function(flow, state_r) {
  torch <- asNamespace("torch")
  sd <- lapply(state_r, function(a) {
    torch$torch_tensor(a, dtype = torch$torch_float())
  })
  flow[["wrapper"]]$load_state_dict(sd)
  invisible(flow)
}

.sbi_flow_runtime_valid <- function(flow) {
  if (is.null(flow[["wrapper"]]) || is.null(flow[["sample_fn"]])) {
    return(FALSE)
  }

  isTRUE(tryCatch({
    torch <- asNamespace("torch")
    flow[["wrapper"]]$eval()
    stats_t <- torch$torch_tensor(
      matrix(0, nrow = 1L, ncol = flow[["d_stats"]]),
      dtype = torch$torch_float()
    )
    flow[["sample_fn"]](1L, stats_t)
    TRUE
  }, error = function(e) FALSE))
}

# Ensure a usable torch runtime; rebuild from stored weights when needed.
.sbi_flow_prepare <- function(fit) {
  flow <- fit$flow

  if (is.null(flow[["state_r"]]) && !is.null(flow[["wrapper"]])) {
    flow[["state_r"]] <- .sbi_state_dict_to_r(flow)
  }

  if (.sbi_flow_runtime_valid(flow)) {
    return(flow)
  }

  if (is.null(flow[["state_r"]])) {
    stop_ddcm(
      "Trained SBI network weights are unavailable. Re-fit with ddcm_sbi()."
    )
  }

  p_theta <- flow[["p_theta"]] %||% fit$n_params
  d_stats <- flow[["d_stats"]] %||% length(flow[["stat_names"]])

  flow_new <- .sbi_build_flow(p_theta, d_stats, fit$flow_spec)
  .sbi_load_state_dict_from_r(flow_new, flow[["state_r"]])
  flow_new[["wrapper"]]$eval()

  for (nm in c("theta_scale", "stats_scale", "stat_names", "train_loss", "state_r")) {
    if (!is.null(flow[[nm]])) {
      flow_new[[nm]] <- flow[[nm]]
    }
  }

  fit$flow <- flow_new
  flow_new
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