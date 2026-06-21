# Approximate value function methods for large state spaces.
#
# Replaces the exact S×S grid Bellman iteration with a flexible function
# approximator fitted at M sample points:
#
#   V^(n+1)(s) ← F_phi[ { (s_j, T(V^(n))(s_j)) }_{j=1}^M ]
#
# where T is the Bellman operator evaluated at the sample points and F_phi is
# one of:
#   "linear"  — multilinear interpolation (base R, always available)
#   "gam"     — generalised additive model via mgcv::gam()
#   "gp"      — Gaussian process / kriging via DiceKriging::km()
#   "nn"      — neural network via torch::nn_module()
#
# All methods share the same interface:
#   make_vf_approximator(spec, state_features) → approximator object
#   fit_vf(approximator, state_pts, V_pts)     → updated approximator
#   predict_vf(approximator, state_features)   → numeric vector length S
#
# The public entry point for users is approx_bellman_iterate(), called
# by ddcm_solve_infinite() when approx_vf is non-null.


# ── Validate approx_vf spec ──────────────────────────────────────────────────

#' Validate an approximate value-function specification
#'
#' @param spec A list produced by the user or by the default constructor
#'   inside `ddcm()`.  Must contain at least the `method` element.  All other
#'   elements receive defaults when absent.
#'
#'   Recognised fields:
#'   \describe{
#'     \item{`method`}{One of `"linear"`, `"gam"`, `"gp"`, `"nn"`.}
#'     \item{`n_grid`}{Number of grid points M to sample per iteration.}
#'     \item{`tol`}{Sup-norm convergence threshold.  Default `1e-4`.}
#'     \item{`max_iter`}{Maximum iterations.  Default `200L`.}
#'     \item{`sampling`}{Grid-point sampling strategy.  One of:
#'       `"uniform"` (default) — simple random sample;
#'       `"stratified"` — one point per equal stratum of the state index,
#'         guaranteeing coverage of the full state-space range;
#'       `"lhs"` — Latin hypercube sample, better space-filling for smooth
#'         value functions;
#'       `"adaptive"` — resample proportionally to the per-state residual
#'         `|V_new - V_old|` after the first iteration, concentrating
#'         evaluation where the approximation is changing fastest.}
#'     \item{`formula`}{(`"gam"` only) Custom `mgcv::gam` formula.}
#'     \item{`n_epochs`,`hidden`,`lr`,`batch_size`}{(`"nn"` only) Network
#'       training hyper-parameters.}
#'   }
#'
#' @return Invisibly returns the validated (and filled-with-defaults) list.
#' @noRd
check_approx_vf <- function(spec) {
  if (is.null(spec)) return(invisible(NULL))

  if (!is.list(spec)) {
    stop_ddcm("`approx_vf` must be a named list or NULL.")
  }

  valid_methods <- c("linear", "gam", "gp", "nn")
  method <- spec[["method"]] %||% "gam"
  method <- tryCatch(
    match.arg(tolower(method), valid_methods),
    error = function(e) {
      stop_ddcm(
        '`approx_vf$method` must be one of: ',
        paste(paste0('"', valid_methods, '"'), collapse = ", "),
        '. Got: "', method, '".'
      )
    }
  )
  spec[["method"]] <- method

  if (is.null(spec[["n_grid"]])) spec[["n_grid"]] <- 1000L
  if (!is.numeric(spec[["n_grid"]]) || spec[["n_grid"]] < 2L) {
    stop_ddcm("`approx_vf$n_grid` must be a positive integer >= 2.")
  }
  spec[["n_grid"]] <- as.integer(spec[["n_grid"]])

  if (is.null(spec[["tol"]]))      spec[["tol"]]      <- 1e-4
  if (is.null(spec[["max_iter"]])) spec[["max_iter"]] <- 200L

  valid_sampling <- c("uniform", "stratified", "lhs", "adaptive")
  sampling <- spec[["sampling"]] %||% "uniform"
  sampling <- tryCatch(
    match.arg(tolower(sampling), valid_sampling),
    error = function(e) {
      stop_ddcm(
        '`approx_vf$sampling` must be one of: ',
        paste(paste0('"', valid_sampling, '"'), collapse = ", "),
        '. Got: "', sampling, '".')
    }
  )
  spec[["sampling"]] <- sampling

  if (method == "gam" && is.null(spec[["formula"]])) {
    spec[["formula"]] <- NULL   # auto-generated from state features
  }
  if (method == "nn") {
    if (is.null(spec[["n_epochs"]]))  spec[["n_epochs"]]  <- 200L
    if (is.null(spec[["hidden"]]))    spec[["hidden"]]    <- c(64L, 64L)
    if (is.null(spec[["lr"]]))        spec[["lr"]]        <- 0.01
    if (is.null(spec[["batch_size"]])) spec[["batch_size"]] <- 64L
  }

  invisible(spec)
}


# ── Guard helpers ──────────────────────────────────────────────────────────────

.require_mgcv <- function() {
  if (!requireNamespace("mgcv", quietly = TRUE)) {
    stop_ddcm(
      'Package "mgcv" is required for GAM value-function approximation. ',
      'Install it with: install.packages("mgcv")'
    )
  }
}

.require_DiceKriging <- function() {
  if (!requireNamespace("DiceKriging", quietly = TRUE)) {
    stop_ddcm(
      'Package "DiceKriging" is required for GP value-function approximation. ',
      'Install it with: install.packages("DiceKriging")'
    )
  }
}

.has_torch_runtime <- function() {
  if (!requireNamespace("torch", quietly = TRUE)) {
    return(FALSE)
  }

  isTRUE(tryCatch({
    torch::torch_tensor(1)
    TRUE
  }, error = function(e) FALSE))
}

.require_torch <- function() {
  if (!requireNamespace("torch", quietly = TRUE)) {
    stop_ddcm(
      'Package "torch" is required for neural-network value-function approximation. ',
      'Install it with: install.packages("torch")'
    )
  }

  if (!.has_torch_runtime()) {
    stop_ddcm(
      'Package "torch" is installed, but its Lantern runtime is not available. ',
      'Run torch::install_torch() to install the additional dependencies.'
    )
  }
}


# ── Constructor ───────────────────────────────────────────────────────────────

#' Create a value-function approximator object
#'
#' Builds an unfitted approximator container that is later updated inside
#' [approx_bellman_iterate()] via [.fit_vf()].
#'
#' @param spec         Validated [check_approx_vf()] list.
#' @param state_features Data frame with one row per state and one column per
#'   state feature (e.g. mileage, cost_shock).  Produced from the state-space
#'   table inside [approx_bellman_iterate()].
#'
#' @return An unfitted `"ddcm_vf_approx"` object.
#' @export
make_vf_approximator <- function(spec, state_features) {
  method <- spec[["method"]]

  approx <- list(
    method         = method,
    spec           = spec,
    state_features = state_features,
    n_states       = nrow(state_features),
    fitted         = NULL    # populated by .fit_vf()
  )

  if (method == "nn") {
    .require_torch()
    # Build the network architecture once; weights will be trained later.
    approx[["torch_model"]] <- .build_nn_module(
      n_input  = ncol(state_features),
      hidden   = spec[["hidden"]],
      lr       = spec[["lr"]]
    )
  }

  structure(approx, class = "ddcm_vf_approx")
}


# ── Fit ───────────────────────────────────────────────────────────────────────

#' Fit or re-fit a value-function approximator
#'
#' Given `n_pts` sample points `(s_j, V_j)` updates the approximator so that
#' [predict_vf()] returns fitted values at arbitrary states.
#'
#' @param approx  A `"ddcm_vf_approx"` object from [make_vf_approximator()].
#' @param pts_idx Integer vector of row indices into `approx$state_features`
#'   identifying the sample points (length M).
#' @param V_pts   Numeric vector of length M giving the Bellman-operator
#'   targets at those sample points.
#'
#' @return The updated `"ddcm_vf_approx"` object with a fitted model stored
#'   in `approx$fitted`.
#' @noRd
.fit_vf <- function(approx, pts_idx, V_pts) {
  method   <- approx[["method"]]
  features <- approx[["state_features"]][pts_idx, , drop = FALSE]

  if (method == "linear") {
    approx[["fitted"]] <- .fit_vf_linear(features, V_pts)
  } else if (method == "gam") {
    .require_mgcv()
    approx[["fitted"]] <- .fit_vf_gam(
      features = features,
      V_pts    = V_pts,
      spec     = approx[["spec"]]
    )
  } else if (method == "gp") {
    .require_DiceKriging()
    approx[["fitted"]] <- .fit_vf_gp(features, V_pts)
  } else if (method == "nn") {
    .require_torch()
    approx[["torch_model"]] <- .train_nn_module(
      torch_model = approx[["torch_model"]],
      features    = as.matrix(features),
      V_pts       = V_pts,
      spec        = approx[["spec"]]
    )
    approx[["fitted"]] <- approx[["torch_model"]]
  }

  approx
}


# ── Predict ───────────────────────────────────────────────────────────────────

#' Evaluate a fitted value-function approximator at all states
#'
#' @param approx A fitted `"ddcm_vf_approx"` object.
#'
#' @return Numeric vector of length S (all states).
#' @export
predict_vf <- function(approx) {
  method <- approx[["method"]]
  fitted <- approx[["fitted"]]

  if (is.null(fitted)) {
    stop_ddcm(
      "The value-function approximator has not been fitted yet. ",
      "Call approx_bellman_iterate() to fit it."
    )
  }

  features <- approx[["state_features"]]

  if (method == "linear") {
    .predict_vf_linear(fitted, features)
  } else if (method == "gam") {
    .require_mgcv()
    as.numeric(mgcv::predict.gam(fitted, newdata = features))
  } else if (method == "gp") {
    .require_DiceKriging()
    as.numeric(
      DiceKriging::predict(fitted, newdata = features, type = "SK")[["mean"]]
    )
  } else if (method == "nn") {
    .require_torch()
    .predict_nn(approx[["torch_model"]], as.matrix(features))
  }
}


# ── Method-specific fitting ───────────────────────────────────────────────────

# --- linear: multilinear interpolation via approx() for 1-D;
#             falls back to nearest-neighbour for multi-D ---

.fit_vf_linear <- function(features, V_pts) {
  list(
    features = as.data.frame(features),
    V_pts    = V_pts
  )
}

.predict_vf_linear <- function(fitted, all_features) {
  df_pts  <- fitted[["features"]]
  V_pts   <- fitted[["V_pts"]]
  df_all  <- as.data.frame(all_features)

  if (ncol(df_all) == 1L) {
    # 1-D: use stats::approx for interpolation
    x_pts <- df_pts[[1L]]
    x_all <- df_all[[1L]]
    stats::approx(
      x      = x_pts,
      y      = V_pts,
      xout   = x_all,
      method = "linear",
      rule   = 2L      # clamp at boundaries
    )[["y"]]
  } else {
    # Multi-D "linear" currently means nearest-neighbour interpolation.
    # Work in blocks to avoid materialising an all-state x sample distance
    # matrix for large grids.
    mat_pts <- as.matrix(df_pts)
    mat_all <- as.matrix(df_all)
    block_size <- 1000L
    out <- numeric(nrow(mat_all))
    pt_norm <- rowSums(mat_pts^2)
    for (lo in seq(1L, nrow(mat_all), by = block_size)) {
      hi <- min(lo + block_size - 1L, nrow(mat_all))
      block <- mat_all[lo:hi, , drop = FALSE]
      d2 <- outer(rowSums(block^2), pt_norm, "+") - 2 * tcrossprod(block, mat_pts)
      out[lo:hi] <- V_pts[max.col(-d2, ties.method = "first")]
    }
    out
  }
}


# --- GAM ---

.fit_vf_gam <- function(features, V_pts, spec) {
  df     <- as.data.frame(features)
  df$V__ <- V_pts
  nms    <- setdiff(names(df), "V__")

  # Use user formula or auto-build smooth terms
  if (!is.null(spec[["formula"]])) {
    gam_formula <- stats::update(spec[["formula"]], V__ ~ .)
  } else {
    # s(x) smoother for each feature; tensor product for multi-D
    if (length(nms) == 1L) {
      gam_formula <- stats::as.formula(paste("V__ ~ s(", nms, ")"))
    } else {
      gam_formula <- stats::as.formula(
        paste("V__ ~ te(", paste(nms, collapse = ", "), ")")
      )
    }
  }

  mgcv::gam(gam_formula, data = df, method = "REML")
}


# --- GP (DiceKriging) ---

.fit_vf_gp <- function(features, V_pts) {
  df <- as.data.frame(features)
  DiceKriging::km(
    formula  = ~1,
    design   = df,
    response = data.frame(V = V_pts),
    nugget.estim = TRUE,
    control  = list(trace = FALSE)
  )
}


# --- Neural network (torch) ---

.build_nn_module <- function(n_input, hidden, lr) {
  torch <- asNamespace("torch")

  layers  <- list()
  in_dim  <- n_input
  for (h in hidden) {
    layers <- c(layers, list(
      torch$nn_linear(in_dim, h),
      torch$nn_relu()
    ))
    in_dim <- h
  }
  layers <- c(layers, list(torch$nn_linear(in_dim, 1L)))

  net <- do.call(torch$nn_sequential, layers)

  list(
    net       = net,
    optimizer = torch$optim_adam(net$parameters, lr = lr)
  )
}

.train_nn_module <- function(torch_model, features, V_pts, spec) {
  torch <- asNamespace("torch")

  net       <- torch_model[["net"]]
  optimizer <- torch_model[["optimizer"]]
  n_epochs  <- spec[["n_epochs"]]
  batch_size <- spec[["batch_size"]]

  X_scaled_base <- scale(features)
  X <- torch$torch_tensor(X_scaled_base, dtype = torch$torch_float())
  y <- torch$torch_tensor(matrix(V_pts, ncol = 1L), dtype = torch$torch_float())

  # Standardise target
  y_mean <- mean(V_pts)
  y_sd   <- max(sd(V_pts), 1e-8)
  y      <- (y - y_mean) / y_sd

  n <- nrow(features)
  net$train()

  for (epoch in seq_len(n_epochs)) {
    idx_batches <- split(
      sample.int(n),
      ceiling(seq_len(n) / batch_size)
    )
    for (idx in idx_batches) {
      optimizer$zero_grad()
      pred <- net(X[idx, ])
      loss <- torch$nnf_mse_loss(pred, y[idx, , drop = FALSE])
      loss$backward()
      optimizer$step()
    }
  }

  net$eval()
  torch_model[["y_mean"]] <- y_mean
  torch_model[["y_sd"]]   <- y_sd
  torch_model[["X_mean"]] <- attr(X_scaled_base, "scaled:center")
  torch_model[["X_sd"]]   <- attr(X_scaled_base, "scaled:scale")
  torch_model
}

.predict_nn <- function(torch_model, features) {
  torch <- asNamespace("torch")

  net    <- torch_model[["net"]]
  X_mean <- torch_model[["X_mean"]]
  X_sd   <- torch_model[["X_sd"]]
  y_mean <- torch_model[["y_mean"]]
  y_sd   <- torch_model[["y_sd"]]

  if (is.null(X_mean)) {
    stop_ddcm("NN approximator has not been trained yet.")
  }

  # Standardise using training statistics
  X_scaled <- sweep(sweep(features, 2, X_mean, "-"), 2, X_sd, "/")
  X_tensor <- torch$torch_tensor(X_scaled, dtype = torch$torch_float())

  net$eval()
  pred <- torch$with_no_grad(net(X_tensor)$squeeze())
  as.numeric(pred) * y_sd + y_mean
}


# ── Sample points ─────────────────────────────────────────────────────────────

#' Select grid or sample points for the approximator
#'
#' Returns a set of state indices (rows of the state-space table) at which the
#' Bellman operator will be evaluated exactly.  When `n_grid >= n_states` all
#' states are selected (degenerates to exact VFI with an approximation step).
#'
#' @param n_states Integer.  Total number of states.
#' @param n_grid   Integer.  Maximum number of sample points.
#' @param seed     Integer.  Random seed for reproducibility.
#'
#' @return Integer vector of row indices into the state-space table.
#' @noRd
# Sample grid-point indices according to the chosen strategy.
#
# Strategies
# ----------
# "uniform"    — simple random sample without replacement (default, O(1) cost).
# "stratified" — divides [1,S] into n_grid equal strata and draws one index
#                per stratum; gives uniform coverage regardless of S.
# "lhs"        — Latin hypercube sampling: places exactly one sample in each
#                1/n_grid slice of the index range, jittered uniformly within
#                the slice.  Better space-filling than uniform for smooth VFs.
# "adaptive"   — like uniform on iteration 1; from iteration 2 onward,
#                re-samples proportionally to |V_new - V_old| (residual
#                magnitude), concentrating points where the approximation
#                changes most.  Requires passing prev_errors.
.sample_grid_points <- function(n_states, n_grid, seed = 42L,
                                strategy = "uniform",
                                prev_errors = NULL) {
  if (n_grid >= n_states) return(seq_len(n_states))

  .ddcm_restore_seed <- .ddcm_seed_guard(seed)
  on.exit(.ddcm_restore_seed(), add = TRUE)

  if (strategy == "stratified") {
    # Partition 1:n_states into n_grid strata, sample one per stratum
    breaks <- round(seq(0, n_states, length.out = n_grid + 1L))
    idx    <- vapply(seq_len(n_grid), function(i) {
      lo <- breaks[i] + 1L
      hi <- breaks[i + 1L]
      if (lo == hi) lo else sample(lo:hi, 1L)
    }, integer(1L))
    return(sort(idx))
  }

  if (strategy == "lhs") {
    # Latin hypercube: one point per slice of width n_states/n_grid
    slice_w <- n_states / n_grid
    idx <- sort(as.integer(floor(
      (seq_len(n_grid) - 1L) * slice_w + runif(n_grid) * slice_w
    )) + 1L)
    idx <- pmin(pmax(idx, 1L), n_states)  # clamp
    return(idx)
  }

  if (strategy == "adaptive" && !is.null(prev_errors) &&
      length(prev_errors) == n_states) {
    # Proportional-to-error sampling with a uniform floor (min weight = 0.1 *
    # mean error) to avoid starving regions with temporarily low residuals.
    w      <- abs(prev_errors)
    w_floor <- 0.1 * mean(w)
    w      <- pmax(w, w_floor)
    return(sort(sample.int(n_states, n_grid, replace = FALSE, prob = w)))
  }

  # Default: uniform random sample
  sort(sample.int(n_states, n_grid, replace = FALSE))
}


# ── Main iterate ─────────────────────────────────────────────────────────────

#' Approximate Bellman iteration using a function approximator
#'
#' Implements the fitted-value-function iteration loop:
#' \enumerate{
#'   \item Sample M ≤ S grid points from the state space.
#'   \item Evaluate the exact Bellman operator at those M points.
#'   \item Fit the approximator \eqn{\hat{V}_\phi} to the M (state, value) pairs.
#'   \item Use \eqn{\hat{V}_\phi} to approximate \eqn{E[V(s') | s, a]} at **all** S states
#'         for the next iteration.
#'   \item Repeat until \eqn{\|\hat{V}^{(n+1)} - \hat{V}^{(n)}\|_\infty < \varepsilon}.
#' }
#'
#' @param util      Numeric matrix S × K.  Per-period utility.
#' @param P         A `ddcm_transitions` object.
#' @param beta      Discount factor.
#' @param approx_vf Validated [check_approx_vf()] specification list.
#' @param state_features Data frame with S rows giving the state features used
#'   as predictors for the approximator.
#' @param V_init    Optional starting value vector of length S.
#' @param error_dist Error distribution spec (passed to [emax_fn()]).
#' @param seed      Integer random seed for sample-point selection.
#'
#' @return A list with elements:
#'   \describe{
#'     \item{`V`}{Numeric vector of length S — the approximate value function
#'       at all states.}
#'     \item{`EV`}{S × K matrix of expected continuation values.}
#'     \item{`ccp`}{S × K matrix of conditional choice probabilities.}
#'     \item{`approximator`}{The fitted `"ddcm_vf_approx"` object.}
#'     \item{`iter`}{Number of iterations.}
#'     \item{`tol_achieved`}{Final sup-norm.}
#'     \item{`converged`}{Logical.}
#'   }
#' @importFrom stats runif
#' @export
approx_bellman_iterate <- function(util, P, beta, approx_vf, state_features,
                                   V_init   = NULL,
                                   error_dist = "ev1",
                                   seed     = 42L) {
  approx_vf <- check_approx_vf(approx_vf)

  S        <- nrow(util)
  K        <- ncol(util)
  n_grid   <- min(approx_vf[["n_grid"]], S)
  tol      <- approx_vf[["tol"]]
  max_iter <- approx_vf[["max_iter"]]

  # Ensure state_features is a data.frame with S rows
  state_features <- as.data.frame(state_features)
  if (nrow(state_features) != S) {
    stop_ddcm(
      "`state_features` must have one row per state (", S, "). ",
      "Got ", nrow(state_features), " rows."
    )
  }

  # Build the approximator container
  approx   <- make_vf_approximator(approx_vf, state_features)
  sampling <- approx_vf[["sampling"]]

  # Initial value function
  V <- if (!is.null(V_init)) as.numeric(V_init) else numeric(S)

  # For non-adaptive strategies, sample once and reuse (cheaper + more stable).
  # For adaptive, we resample every iteration based on previous residuals.
  fixed_pts  <- sampling != "adaptive"
  pts_idx    <- .sample_grid_points(S, n_grid, seed = seed,
                                    strategy = sampling)
  prev_errors <- NULL

  delta  <- Inf
  iter   <- 0L
  conv   <- FALSE

  while (iter < max_iter) {
    iter  <- iter + 1L
    V_old <- V

    # Adaptive: resample from iteration 2 onward using prev iteration errors
    if (!fixed_pts && iter > 1L) {
      pts_idx <- .sample_grid_points(S, n_grid,
                                     seed = seed + iter,
                                     strategy = "adaptive",
                                     prev_errors = prev_errors)
    }

    # --- Exact Bellman update at sample points --------------------------------
    EV_pts <- matrix(0.0, nrow = length(pts_idx), ncol = K)
    for (k in seq_len(K)) {
      EV_pts[, k] <- as.numeric(P[[k]] %*% V)[pts_idx]
    }
    v_pts  <- util[pts_idx, , drop = FALSE] + beta * EV_pts
    V_pts  <- as.numeric(emax_fn(v_pts, error_dist = error_dist))

    # --- Fit approximator to sample points -----------------------------------
    approx <- .fit_vf(approx, pts_idx, V_pts)

    # --- Approximate V at ALL states -----------------------------------------
    V_new <- predict_vf(approx)

    prev_errors <- abs(V_new - V_old)
    delta       <- max(prev_errors)
    V           <- V_new

    if (delta < tol) {
      conv <- TRUE
      break
    }
  }

  if (!conv) {
    warning(
      "approx_bellman_iterate: did not converge after ", max_iter,
      " iterations. Final sup-norm: ", signif(delta, 4), "."
    )
  }

  # Final CCP and EV at converged V
  EV  <- compute_ev(P, V)
  v   <- util + beta * EV
  ccp <- ccp_fn(v, error_dist = error_dist)

  list(
    V           = V,
    EV          = EV,
    ccp         = ccp,
    approximator = approx,
    iter         = iter,
    tol_achieved = delta,
    converged    = conv
  )
}
