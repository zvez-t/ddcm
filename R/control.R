# Control-object constructors for high-level estimator options.

#' Create a top-level ddcm control object
#'
#' Bundles high-level estimator settings without adding more arguments to
#' [ddcm()].  Existing scalar arguments still work and override defaults; this
#' object is an additive convenience accepted via `control = ddcm_control(...)`.
#'
#' @param ccp_threshold,npl_iter,min_obs Optional top-level dispatch controls.
#' @param optimizer Named list passed to the outer optimiser.
#' @param bellman Optional [bellman_opts()] object.
#' @param mpec Optional [mpec_control()] object.
#' @param smm Optional [smm_control()] object.
#' @param hmm Optional [hmm_control()] object.
#' @param approx_vf Optional [approx_vf_control()] object or raw list.
#'
#' @return A `"ddcm_control"` list.
#' @export
ddcm_control <- function(ccp_threshold = NULL,
                         npl_iter = NULL,
                         min_obs = NULL,
                         optimizer = list(),
                         bellman = NULL,
                         mpec = NULL,
                         smm = NULL,
                         hmm = NULL,
                         approx_vf = NULL) {
  if (!is.null(bellman) && !inherits(bellman, "bellman_opts")) {
    stop_ddcm("`bellman` must be a `bellman_opts` object.")
  }
  structure(
    list(
      ccp_threshold = ccp_threshold,
      npl_iter = npl_iter,
      min_obs = min_obs,
      optimizer = optimizer %||% list(),
      bellman = bellman,
      mpec = mpec,
      smm = smm,
      hmm = hmm,
      approx_vf = approx_vf
    ),
    class = "ddcm_control"
  )
}

#' Create MPEC controls
#'
#' @param tol SLSQP convergence tolerance.
#' @param max_iter Maximum SLSQP iterations.
#' @param constraint_tol Final Bellman-constraint tolerance.
#' @param grad_h Finite-difference step for theta gradients.
#'
#' @return A `"mpec_control"` list.
#' @export
mpec_control <- function(tol = NULL, max_iter = NULL,
                         constraint_tol = NULL, grad_h = NULL) {
  structure(
    list(tol = tol, max_iter = max_iter,
         constraint_tol = constraint_tol, grad_h = grad_h),
    class = "mpec_control"
  )
}

#' Create SMM/GMM controls
#'
#' @param moments_fn Optional empirical moment function.
#' @param n_sim Number of agents/periods for SMM simulation.
#' @param weight_matrix Optional SMM/GMM weight matrix.
#' @param seed Simulation seed.
#' @param optimizer Named list passed to [stats::optim()].
#'
#' @return A `"smm_control"` list.
#' @export
smm_control <- function(moments_fn = NULL, n_sim = NULL,
                        weight_matrix = NULL, seed = NULL,
                        optimizer = list()) {
  structure(
    list(moments_fn = moments_fn, n_sim = n_sim,
         weight_matrix = weight_matrix, seed = seed,
         optimizer = optimizer %||% list()),
    class = "smm_control"
  )
}

#' Create HMM controls
#'
#' @param init_dist Initial hidden-state distribution.
#'
#' @return A `"hmm_control"` list.
#' @export
hmm_control <- function(init_dist = NULL) {
  structure(list(init_dist = init_dist), class = "hmm_control")
}

#' Create approximate value-function controls
#'
#' @param method,n_grid,tol,max_iter,sampling,formula,n_epochs,hidden,lr,batch_size
#'   Fields forwarded to [check_approx_vf()].
#' @param ... Additional backend-specific fields.
#'
#' @return A `"approx_vf_control"` list.
#' @export
approx_vf_control <- function(method = "gam", n_grid = NULL, tol = NULL,
                              max_iter = NULL, sampling = NULL,
                              formula = NULL, n_epochs = NULL,
                              hidden = NULL, lr = NULL,
                              batch_size = NULL, ...) {
  x <- list(method = method, n_grid = n_grid, tol = tol, max_iter = max_iter,
            sampling = sampling, formula = formula, n_epochs = n_epochs,
            hidden = hidden, lr = lr, batch_size = batch_size, ...)
  x <- x[!vapply(x, is.null, logical(1L))]
  structure(x, class = c("approx_vf_control", "list"))
}

.apply_ddcm_control <- function(control, env) {
  if (!inherits(control, "ddcm_control")) return(control)

  set_if <- function(name, value) {
    if (!is.null(value)) assign(name, value, envir = env)
  }

  set_if("ccp_threshold", control$ccp_threshold)
  set_if("npl_iter", control$npl_iter)
  set_if("min_obs", control$min_obs)
  assign("control", control$optimizer %||% list(), envir = env)

  if (!is.null(control$bellman)) {
    bo <- control$bellman
    assign("bellman_tol", bo$tol, envir = env)
    assign("bellman_iter", bo$max_iter, envir = env)
    assign("inner_algo", bo$inner_algo, envir = env)
    assign("engine", bo$engine, envir = env)
    assign("error_dist", bo$error_dist, envir = env)
    assign("m", bo$m, envir = env)
    assign("k_eval", bo$k_eval, envir = env)
    assign("omega", bo$omega, envir = env)
    assign("frac", bo$frac, envir = env)
    assign("seed", bo$seed, envir = env)
    assign("n_coarse", bo$n_coarse, envir = env)
    assign("coarse_tol", bo$coarse_tol, envir = env)
  }

  if (!is.null(control$mpec)) {
    set_if("mpec_tol", control$mpec$tol)
    set_if("mpec_iter", control$mpec$max_iter)
    set_if("constraint_tol", control$mpec$constraint_tol)
    set_if("grad_h", control$mpec$grad_h)
  }

  if (!is.null(control$smm)) {
    set_if("moments_fn", control$smm$moments_fn)
    set_if("n_sim_smm", control$smm$n_sim)
    set_if("weight_matrix", control$smm$weight_matrix)
    set_if("smm_seed", control$smm$seed)
    if (length(control$smm$optimizer) > 0L) {
      assign("control", utils::modifyList(get("control", envir = env),
                                          control$smm$optimizer),
             envir = env)
    }
  }

  if (!is.null(control$hmm)) set_if("hmm_init_dist", control$hmm$init_dist)
  if (!is.null(control$approx_vf)) set_if("approx_vf", control$approx_vf)

  get("control", envir = env)
}
