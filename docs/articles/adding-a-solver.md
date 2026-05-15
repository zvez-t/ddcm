# Adding a New Solver to ddcm

This vignette is a **developer’s guide**. It walks through every file
that must be touched to add a fully-integrated solver to **ddcm** — one
that is callable via
[`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md), dispatched
automatically, covered by tests, and optionally accelerated with a C++
hot-path via Rcpp.

We use a concrete worked example throughout: **`lbfgs_solve()`**, a
variant of the Nested Fixed-Point (NFXP) estimator that substitutes
`stats::optim(method = "L-BFGS-B")` for
[`stats::nlminb()`](https://rdrr.io/r/stats/nlminb.html). The structural
economics are identical to the existing
[`nfxp_solve()`](https://zvez-t.github.io/ddcm/reference/nfxp_solve.md);
the purpose of this choice is to keep the code short and familiar while
still exercising every integration point.

## Integration checklist

Seven files (or file groups) must be touched, in this order:

| \# | File | What to do |
|----|----|----|
| 1 | `R/solver_lbfgs.R` | Implement `lbfgs_solve()` and its S3 methods |
| 2 | `R/utils.R` | Register `"lbfgs"` in [`check_algorithm()`](https://zvez-t.github.io/ddcm/reference/check_algorithm.md) |
| 3 | `R/dispatch.R` | Add `lbfgs` branch to [`ddcm_solve_infinite()`](https://zvez-t.github.io/ddcm/reference/ddcm_solve_infinite.md) |
| 4 | `R/ddcm.R` | Expose new parameters through [`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md) |
| 5 | `DESCRIPTION` | List any new `Imports` / `Suggests` |
| 6 | `tests/testthat/` | Write `test-lbfgs.R` |
| 7 | `src/lbfgs.cpp` *(optional)* | C++ inner loop via Rcpp |

> **Tip**: run
> [`devtools::document()`](https://devtools.r-lib.org/reference/document.html)
> after any `@export` / `@importFrom` change; `NAMESPACE` is generated
> by roxygen2 and must never be edited by hand.

------------------------------------------------------------------------

## Step 1 — `R/solver_lbfgs.R`

### Required return slots

Every solver function **must** return an S3 object that contains at
least these five named slots:

| Slot | Type | Description |
|----|----|----|
| `theta` | named numeric vector | Estimated parameters |
| `loglik` | scalar | Log-likelihood at the optimum |
| `V` | numeric vector, length S | Converged value function |
| `ccp` | S × K numeric matrix | Conditional choice probabilities |
| `converged` | logical | Did the optimiser declare convergence? |

Additional solver-specific slots are welcome (e.g., `optimizer`,
`constraint_norm`). The `"ddcm"` wrapper that
[`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md) builds on
top passes `theta`, `loglik`, `V`, `ccp`, and `converged` through to
post-estimation methods; the raw inner object is preserved in
`fit$inner`.

### Input-validation pattern

All solvers follow the same validation order:

``` r
dt <- check_data(dt, required = c(state_var, action_var))  # coerce + check cols
check_discount(beta)                                        # 0 <= beta < 1
if (!inherits(P, "ddcm_transitions")) stop_ddcm(...)       # wrong P class
if (!is.function(util_fn))           stop_ddcm(...)        # must be a function
if (!is.numeric(theta_init) || length(theta_init) < 1L)
  stop_ddcm(...)                                           # non-empty numerics
```

[`stop_ddcm()`](https://zvez-t.github.io/ddcm/reference/stop_ddcm.md)
signals a condition of class `"ddcm_error"` so tests can use
`expect_error(..., class = "ddcm_error")` for targeted assertions.

### Full solver implementation

``` r
# ============================================================
# R/solver_lbfgs.R
# NFXP via L-BFGS-B  (worked example for the "adding a solver" guide)
# ============================================================

#' NFXP estimator via L-BFGS-B
#'
#' Nested Fixed-Point maximum-likelihood estimation using
#' [stats::optim()] with `method = "L-BFGS-B"`.  Semantics and
#' return slots are identical to [nfxp_solve()]; the only difference
#' is the outer optimiser.
#'
#' @inheritParams nfxp_solve
#' @param lbfgs_factr Numeric.  `factr` convergence-factor passed to
#'   [stats::optim()].  Smaller values give higher precision at the cost of
#'   more function evaluations.  Default `1e7`.
#'
#' @return An S3 object of class `"ddcm_lbfgs"` with elements:
#' \describe{
#'   \item{`theta`}{Named numeric vector of estimated parameters.}
#'   \item{`loglik`}{Log-likelihood at the optimum.}
#'   \item{`V`}{Converged value function (length S).}
#'   \item{`ccp`}{S × K matrix of conditional choice probabilities.}
#'   \item{`optimizer`}{Raw [stats::optim()] output.}
#'   \item{`converged`}{`TRUE` when `optim()$convergence == 0`.}
#' }
#'
#' @seealso [nfxp_solve()], [ccp_solve()], [mpec_solve()]
#' @export
lbfgs_solve <- function(dt,
                        P,
                        util_fn,
                        theta_init,
                        beta,
                        state_var    = "state_id",
                        action_var,
                        lower        = -Inf,
                        upper        =  Inf,
                        opts         = bellman_opts(),
                        lbfgs_factr  = 1e7) {

  # ── Input validation ────────────────────────────────────────────────────────
  dt <- check_data(dt, required = c(state_var, action_var))
  check_discount(beta)

  if (!inherits(P, "ddcm_transitions"))
    stop_ddcm("`P` must be a ddcm_transitions object from estimate_transitions().")
  if (!is.function(util_fn))
    stop_ddcm("`util_fn` must be a function(theta, S, K) -> matrix(S, K).")
  if (!is.numeric(theta_init) || length(theta_init) < 1L)
    stop_ddcm("`theta_init` must be a non-empty numeric vector.")

  S             <- attr(P, "n_states")
  K             <- attr(P, "n_actions")
  action_levels <- attr(P, "action_levels")

  # Map observed action labels to 1-based integer indices aligned with P
  obs_action <- match(dt[[action_var]], action_levels)
  obs_state  <- as.integer(dt[[state_var]])
  if (anyNA(obs_action))
    stop_ddcm(
      "Some observed actions in `action_var` are not present in `P`. ",
      "Ensure `P` was estimated on the same data."
    )

  # Recycle scalar bounds to full-length vectors once (avoids per-call work)
  p     <- length(theta_init)
  lower <- if (length(lower) == 1L) rep(lower, p) else lower
  upper <- if (length(upper) == 1L) rep(upper, p) else upper

  # ── Negative log-likelihood closure ────────────────────────────────────────
  nll <- function(theta) {
    util <- tryCatch(
      util_fn(theta, S, K),
      error = function(e)
        stop_ddcm("util_fn() threw an error: ", conditionMessage(e))
    )
    if (!is.matrix(util) || !identical(dim(util), c(S, K)))
      stop_ddcm("util_fn() must return an S × K matrix (", S, " × ", K, ").")

    bel <- bellman_operator(
      util       = util,
      P          = P,
      beta       = beta,
      opts       = opts
    )

    # bellman_operator() returns $ccp (S × K); index observed (state, action)
    log_p <- .safe_log(bel$ccp[cbind(obs_state, obs_action)])
    -sum(log_p)
  }

  # ── Optimise ────────────────────────────────────────────────────────────────
  opt <- stats::optim(
    par     = theta_init,
    fn      = nll,
    method  = "L-BFGS-B",
    lower   = lower,
    upper   = upper,
    control = list(factr = lbfgs_factr)
  )

  theta_hat <- opt$par
  if (!is.null(names(theta_init))) names(theta_hat) <- names(theta_init)

  # ── Recover V and CCP at the solution ──────────────────────────────────────
  bel_hat <- bellman_operator(
    util_fn(theta_hat, S, K), P,
    beta = beta, opts = opts
  )

  ll_hat <- sum(.safe_log(bel_hat$ccp[cbind(obs_state, obs_action)]))

  structure(
    list(
      theta     = theta_hat,
      loglik    = ll_hat,
      V         = bel_hat$V,
      ccp       = bel_hat$ccp,
      optimizer = opt,
      converged = (opt$convergence == 0L)
    ),
    class = "ddcm_lbfgs"
  )
}

# ── S3 methods ──────────────────────────────────────────────────────────────

#' @export
print.ddcm_lbfgs <- function(x, ...) {
  cat("<ddcm_lbfgs>\n")
  cat(sprintf("  Converged  : %s\n",   x$converged))
  cat(sprintf("  Log-lik    : %.6f\n", x$loglik))
  cat(sprintf("  Parameters : %s\n",
              paste(names(x$theta), sprintf("%.4f", x$theta),
                    sep = " = ", collapse = ",  ")))
  invisible(x)
}

#' @export
coef.ddcm_lbfgs <- function(object, ...) object$theta

#' @export
logLik.ddcm_lbfgs <- function(object, ...) {
  val <- object$loglik
  attr(val, "df") <- length(object$theta)
  class(val) <- "logLik"
  val
}
```

#### Key conventions

- **Class name**: `"ddcm_<name>"` — the `ddcm_` prefix keeps the
  package’s S3 namespace organised and avoids collisions with upstream
  classes.
- **`logLik` method**: must attach `attr(val, "df")` and set
  `class(val) <- "logLik"` so that
  [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) work out of the box.
- **Unexported helpers**: prefix with `.lbfgs_` (a single leading dot)
  to keep them invisible to users while still accessible from other
  files within the package.
- **[`stop_ddcm()`](https://zvez-t.github.io/ddcm/reference/stop_ddcm.md)**:
  always use this instead of
  [`stop()`](https://rdrr.io/r/base/stop.html) — it attaches the
  `"ddcm_error"` condition class that tests rely on.

------------------------------------------------------------------------

## Step 2 — `R/utils.R`

Add the new algorithm name to the `valid` character vector inside
[`check_algorithm()`](https://zvez-t.github.io/ddcm/reference/check_algorithm.md):

``` r
# Before
check_algorithm <- function(algorithm) {
  valid <- c("auto", "nfxp", "ccp", "mpec", "smm", "gmm", "msl")
  match.arg(tolower(algorithm), valid)
}
```

``` r
# After
check_algorithm <- function(algorithm) {
  valid <- c("auto", "nfxp", "ccp", "mpec", "smm", "gmm", "msl", "lbfgs")
  match.arg(tolower(algorithm), valid)
}
```

This single-line change:

- allows `ddcm(..., algorithm = "lbfgs")` to pass validation;
- produces an informative error for typos such as `algorithm = "lbgfs"`:
  `'arg' should be one of "auto", "nfxp", "ccp", "mpec", "smm", "gmm", "msl", "lbfgs"`.

------------------------------------------------------------------------

## Step 3 — `R/dispatch.R`

Two edits are required.

### 3a — New parameter(s) in `ddcm_solve_infinite()`

Append any solver-specific parameters at the end of the function
signature, after the existing MPEC block:

``` r
ddcm_solve_infinite <- function(dt, P, util_fn, theta_init, beta,
                                algorithm, state_var, action_var,
                                npl_iter, lower, upper, control,
                                opts            = bellman_opts(),
                                V_init          = NULL,
                                mpec_tol        = 1e-6,
                                mpec_iter       = 2000L,
                                constraint_tol  = 1e-6,
                                grad_h          = 1e-6,
                                moments_fn      = NULL,
                                n_sim_smm       = 200L,
                                weight_matrix   = NULL,
                                smm_seed        = 42L,
                                # ... (other existing params) ...
                                # ---- NEW ----
                                lbfgs_factr     = 1e7) {
  ...
}
```

Also update the roxygen2 `@param` block in the same file:

``` r
#' @param lbfgs_factr Numeric.  `factr` convergence factor for L-BFGS-B.
#'   Default `1e7`.  Ignored for NFXP, CCP, and MPEC.
```

### 3b — New `else if` branch

Add the dispatch branch immediately **before** the final `else` (CCP)
clause:

``` r
  } else if (algorithm == "lbfgs") {
    lbfgs_solve(
      dt           = dt,
      P            = P,
      util_fn      = util_fn,
      theta_init   = theta_init,
      beta         = beta,
      state_var    = state_var,
      action_var   = action_var,
      lower        = lower,
      upper        = upper,
      opts         = opts,
      lbfgs_factr  = lbfgs_factr
    )
  } else {
    # CCP branch — unchanged
    ccp_solve(...)
  }
```

> **Ordering**: always place new branches **before** the final `else`
> catch-all.
> [`ddcm_solve_infinite()`](https://zvez-t.github.io/ddcm/reference/ddcm_solve_infinite.md)
> has branches for `nfxp`/`msl`, `mpec`, `smm`/`gmm`, and `ccp` — add
> the new branch before the last `else` regardless of which existing
> branch it logically resembles.

------------------------------------------------------------------------

## Step 4 — `R/ddcm.R`

Four edits bring the new parameter into the top-level
[`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md) function.

### 4a — Document the new algorithm name

Inside the existing `#' @param algorithm` block, add `"lbfgs"` to the
list of accepted values:

``` r
#' @param algorithm Character.  Estimation algorithm.  One of `"auto"`,
#'   `"nfxp"`, `"ccp"`, `"mpec"`, `"smm"`, `"gmm"`, `"msl"`, or `"lbfgs"`.
#'   `"auto"` selects between NFXP and CCP based on the state-space size.
```

### 4b — Document the new parameter

Add a new `@param` entry for `lbfgs_factr`:

``` r
#' @param lbfgs_factr Numeric.  `factr` convergence-factor passed to
#'   [stats::optim()] when `algorithm = "lbfgs"`.  Default `1e7`.
#'   Ignored for all other algorithms.
```

### 4c — Add the formal argument

Append the new parameter in the
[`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md) function
signature after the existing MPEC arguments:

``` r
ddcm <- function(formula,
                 data,
                 util_fn,
                 theta_init,
                 beta,
                 # ... (existing arguments including bellman_tol,
                 #      bellman_iter, inner_algo, engine, etc.) ...
                 grad_h        = 1e-6,    # last existing MPEC arg
                 lbfgs_factr   = 1e7) {   # NEW
  ...
}
```

> **Note**: [`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md)
> accepts flat Bellman parameters (`bellman_tol`, `bellman_iter`,
> `inner_algo`, `engine`) and coalesces them into a
> [`bellman_opts()`](https://zvez-t.github.io/ddcm/reference/bellman_opts.md)
> object internally before forwarding to
> [`ddcm_solve_infinite()`](https://zvez-t.github.io/ddcm/reference/ddcm_solve_infinite.md).
> Do **not** add an `opts` parameter to
> [`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md) itself.

### 4d — Thread the argument through `ddcm_solve_infinite()`

The
[`ddcm_solve_infinite()`](https://zvez-t.github.io/ddcm/reference/ddcm_solve_infinite.md)
invocation in `R/ddcm.R` uses
[`do.call()`](https://rdrr.io/r/base/do.call.html) with a named list.
Add the new argument to that list:

``` r
  fit <- do.call(ddcm_solve_infinite, list(
    dt              = dt,
    P               = P,
    util_fn         = util_fn,
    theta_init      = theta_init,
    beta            = beta,
    algorithm       = algorithm_used,
    state_var       = "state_id",
    action_var      = choice_var,
    # ... (other existing arguments) ...
    opts            = opts,
    constraint_tol  = constraint_tol,
    grad_h          = grad_h,
    lbfgs_factr     = lbfgs_factr    # NEW
  ))
```

### 4e — Optional: finite-horizon guard

If your solver only supports infinite-horizon models (as MPEC does), add
a guard immediately after the
[`ddcm_dispatch()`](https://zvez-t.github.io/ddcm/reference/ddcm_dispatch.md)
call:

``` r
  if (algorithm_used == "lbfgs" && !identical(horizon_val, "infinite")) {
    stop_ddcm(
      'algorithm = "lbfgs" is only supported for infinite-horizon models. ',
      'Set horizon = "infinite" or switch to algorithm = "nfxp".'
    )
  }
```

L-BFGS-B can in principle support finite-horizon estimation, so this
guard is omitted for the worked example.

------------------------------------------------------------------------

## Step 5 — `DESCRIPTION` and `NAMESPACE`

### DESCRIPTION

Add any new package dependencies to the appropriate field. L-BFGS-B is
provided by [`stats::optim()`](https://rdrr.io/r/stats/optim.html) which
ships with base R, so no change is needed for this example.

For a solver that wraps an external package:

``` r
# Hard runtime dependency  →  Imports:
Imports:
    nloptr (>= 2.0)

# Soft / optional dependency  →  Suggests:
# Guard usage in code with:
#   if (!requireNamespace("nloptr", quietly = TRUE)) stop_ddcm(...)
Suggests:
    nloptr (>= 2.0)
```

### NAMESPACE

`NAMESPACE` is **generated by roxygen2** — never edit it directly. The
`@export` tags placed in Step 1 will produce the following four lines
when you run
[`devtools::document()`](https://devtools.r-lib.org/reference/document.html):

    export(lbfgs_solve)
    S3method(coef,ddcm_lbfgs)
    S3method(logLik,ddcm_lbfgs)
    S3method(print,ddcm_lbfgs)

The `useDynLib(ddcm, .registration = TRUE)` and
`importFrom(Rcpp, evalCpp)` entries are already present in the package
and do not need to be added again.

Run
[`devtools::document()`](https://devtools.r-lib.org/reference/document.html)
(or equivalently
[`roxygen2::roxygenise()`](https://roxygen2.r-lib.org/reference/roxygenize.html))
after any `@export`, `@importFrom`, or `@exportS3Method` tag change.

------------------------------------------------------------------------

## Step 6 — Tests

Create `tests/testthat/test-lbfgs.R`. Use `tests/testthat/test-nfxp.R`
and `tests/testthat/test-mpec.R` as structural reference.

At minimum the test suite must cover:

| Category | What to assert |
|----|----|
| Smoke test | `lbfgs_solve()` runs and returns class `"ddcm_lbfgs"` |
| Required slots | All five mandatory slots exist with correct types/dims |
| Convergence | `converged == TRUE` on a well-posed toy problem |
| S3 methods | [`coef()`](https://rdrr.io/r/stats/coef.html), [`logLik()`](https://rdrr.io/r/stats/logLik.html), [`print()`](https://rdrr.io/r/base/print.html) run without error |
| [`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md) routing | `ddcm(..., algorithm = "lbfgs")$algorithm == "lbfgs"` |
| Inner object | `fit$inner` is of class `"ddcm_lbfgs"` |
| Error handling | Invalid inputs signal `"ddcm_error"` |

``` r
# =============================================================
# tests/testthat/test-lbfgs.R
# =============================================================
library(ddcm)

# ── Shared toy fixture ──────────────────────────────────────────────────────
make_fixture <- function(S = 5L) {
  set.seed(42)
  n  <- 300L
  dt <- data.table::data.table(
    state_id = sample(seq_len(S), n, replace = TRUE),
    action   = sample(c("0", "1"),  n, replace = TRUE),
    id       = rep(seq_len(n / 5L), each = 5L),
    t        = rep(seq_len(5L), times = n / 5L)
  )
  P <- estimate_transitions(
    dt,
    state_var  = "state_id",
    action_var = "action",
    id_var     = "id",
    time_var   = "t",
    n_states   = S
  )
  util_fn <- function(theta, S, K) {
    matrix(rep(c(theta[1], theta[2]), each = S), nrow = S)
  }
  list(dt = dt, P = P, util_fn = util_fn,
       theta_init = c(u0 = 0, u1 = -1), beta = 0.9)
}

# ── Tests ────────────────────────────────────────────────────────────────────

test_that("lbfgs_solve() returns a ddcm_lbfgs object", {
  f   <- make_fixture()
  fit <- lbfgs_solve(f$dt, f$P, f$util_fn, f$theta_init, f$beta,
                     action_var = "action")
  expect_s3_class(fit, "ddcm_lbfgs")
})

test_that("all five required slots are present with correct types", {
  f   <- make_fixture()
  fit <- lbfgs_solve(f$dt, f$P, f$util_fn, f$theta_init, f$beta,
                     action_var = "action")
  S <- attr(f$P, "n_states")
  K <- attr(f$P, "n_actions")

  expect_true(is.numeric(fit$theta))
  expect_true(is.numeric(fit$loglik) && length(fit$loglik) == 1L)
  expect_length(fit$V, S)
  expect_equal(dim(fit$ccp), c(S, K))
  expect_true(is.logical(fit$converged))
})

test_that("logLik() method is AIC()-compatible", {
  f   <- make_fixture()
  fit <- lbfgs_solve(f$dt, f$P, f$util_fn, f$theta_init, f$beta,
                     action_var = "action")
  ll <- logLik(fit)
  expect_s3_class(ll, "logLik")
  expect_equal(attr(ll, "df"), length(f$theta_init))
  expect_no_error(AIC(fit))
  expect_no_error(BIC(fit))
})

test_that("coef() returns named theta vector", {
  f   <- make_fixture()
  fit <- lbfgs_solve(f$dt, f$P, f$util_fn, f$theta_init, f$beta,
                     action_var = "action")
  th  <- coef(fit)
  expect_named(th, names(f$theta_init))
  expect_equal(th, fit$theta)
})

test_that("print() runs without error", {
  f   <- make_fixture()
  fit <- lbfgs_solve(f$dt, f$P, f$util_fn, f$theta_init, f$beta,
                     action_var = "action")
  expect_output(print(fit), "ddcm_lbfgs")
})

test_that("ddcm() routes algorithm = 'lbfgs' to lbfgs_solve()", {
  f <- make_fixture()
  m <- ddcm(
    formula    = action ~ state_id | t,
    data       = f$dt,
    util_fn    = f$util_fn,
    theta_init = f$theta_init,
    beta       = f$beta,
    id_var     = "id",
    algorithm  = "lbfgs"
  )
  expect_equal(m$algorithm, "lbfgs")
  expect_s3_class(m$inner,  "ddcm_lbfgs")
})

test_that("invalid theta_init signals ddcm_error", {
  f <- make_fixture()
  expect_error(
    lbfgs_solve(f$dt, f$P, f$util_fn, "bad", f$beta, action_var = "action"),
    class = "ddcm_error"
  )
})

test_that("invalid P class signals ddcm_error", {
  f <- make_fixture()
  expect_error(
    lbfgs_solve(f$dt, list(), f$util_fn, f$theta_init, f$beta,
                action_var = "action"),
    class = "ddcm_error"
  )
})

test_that("out-of-range discount factor signals ddcm_error", {
  f <- make_fixture()
  expect_error(
    lbfgs_solve(f$dt, f$P, f$util_fn, f$theta_init, beta = 1.1,
                action_var = "action"),
    class = "ddcm_error"
  )
})
```

------------------------------------------------------------------------

## Step 7 (optional) — C++ hot path

When the bottleneck is the Bellman inner loop rather than the outer
optimisation, a targeted C++ kernel can yield 10–50× speed-ups for large
state spaces. This step is optional and follows a fixed pattern.

### 7a — Create `src/lbfgs.cpp`

``` cpp
// ============================================================
// src/lbfgs.cpp
// Bellman inner-loop for lbfgs_solve() — Rcpp/Armadillo hot path
// ============================================================
#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;

// ── Private helpers (NOT exported, no // [[Rcpp::export]] tag) ──────────────

// Row-wise log-sum-exp  →  emax values for the S × K value matrix.
static inline void emax_rowlse(const mat& v, vec& out) {
  const int S = v.n_rows;
  for (int s = 0; s < S; ++s) {
    double mx = v.row(s).max();
    out[s] = mx + std::log(arma::accu(arma::exp(v.row(s) - mx)));
  }
}

// Row-wise softmax  →  CCP matrix.
static inline mat softmax_rows(const mat& v) {
  mat p = v;
  for (arma::uword s = 0; s < v.n_rows; ++s) {
    double mx  = v.row(s).max();
    p.row(s)   = arma::exp(v.row(s) - mx);
    p.row(s)  /= arma::accu(p.row(s));
  }
  return p;
}

// ── Exported kernel ──────────────────────────────────────────────────────────

//' Bellman fixed-point solver for lbfgs_solve() (C++ hot path)
//'
//' Iterates \eqn{V^{(n+1)} = \text{emax}_a[u(s,a) + \beta E[V^{(n)}|s,a]]}
//' until convergence.  Returns both the value function and the
//' conditional choice probabilities, matching the return signature of
//' [bellman_operator()].
//'
//' @param util_r  Numeric matrix, S × K.  Per-period utility values.
//' @param P_list  List of K dense numeric matrices (S × S each).
//'   Pre-convert sparse transition matrices with
//'   \code{lapply(unclass(P), as.matrix)} before calling.
//' @param beta     Numeric scalar.  Discount factor in [0, 1).
//' @param tol      Sup-norm convergence tolerance.  Default `1e-10`.
//' @param max_iter Maximum iterations.  Default `10000`.
//'
//' @return A list with:
//' \describe{
//'   \item{`V`}{Numeric vector of length S — converged value function.}
//'   \item{`ccp`}{S × K numeric matrix — conditional choice probabilities.}
//' }
//' @keywords internal
// [[Rcpp::export]]
List lbfgs_bellman_cpp(NumericMatrix util_r,
                       List          P_list,
                       double        beta,
                       double        tol      = 1e-10,
                       int           max_iter = 10000) {

  const int S = util_r.nrow();
  const int K = util_r.ncol();

  // Borrow R memory — no copy
  const mat U(util_r.begin(), S, K, false);

  vec V(S, fill::zeros);
  vec V_new(S);
  mat EV(S, K);

  for (int iter = 0; iter < max_iter; ++iter) {
    // EV(s, a) = sum_{s'} P_a(s, s') * V(s')
    for (int a = 0; a < K; ++a) {
      NumericMatrix Pa_r = P_list[a];
      const mat Pa(Pa_r.begin(), S, S, false);
      EV.col(a) = Pa * V;
    }
    emax_rowlse(U + beta * EV, V_new);

    if (max(abs(V_new - V)) < tol) {
      V = V_new;
      break;
    }
    V = V_new;
  }

  // Recompute CCP at the converged V
  mat EV_final(S, K);
  for (int a = 0; a < K; ++a) {
    NumericMatrix Pa_r = P_list[a];
    const mat Pa(Pa_r.begin(), S, S, false);
    EV_final.col(a) = Pa * V;
  }
  const mat ccp_mat = softmax_rows(U + beta * EV_final);

  return List::create(
    Named("V")   = NumericVector(V.begin(), V.end()),
    Named("ccp") = wrap(ccp_mat)
  );
}
```

#### Pattern rules

- `#include <RcppArmadillo.h>` and `// [[Rcpp::depends(RcppArmadillo)]]`
  must appear at the top of every `.cpp` file that uses Armadillo.
- Private/static helpers carry **no** `// [[Rcpp::export]]` pragma —
  they are compiled into the shared library but are invisible to R.
- Every public function exported to R must have **both** a roxygen2 doc
  comment (`//'`) and `// [[Rcpp::export]]`.

### 7b — Regenerate the Rcpp glue code

After adding or removing a `// [[Rcpp::export]]` function:

``` r
Rcpp::compileAttributes()  # regenerates src/RcppExports.cpp + R/RcppExports.R
devtools::document()       # regenerates NAMESPACE
```

`compileAttributes()` creates the C ↔︎ R binding machinery; `document()`
picks up the new `@keywords internal` / `@export` tags. The
`useDynLib(ddcm, .registration = TRUE)` and `importFrom(Rcpp, evalCpp)`
lines are already present in the package and do not need to be added
again.

### 7c — Use `.resolve_engine()` in the solver

The package ships the private helper `.resolve_engine(engine)` which
returns `"cpp"` when the compiled shared library is loaded and `"r"`
otherwise. Use it to let the solver degrade gracefully when the package
is installed without compilation (e.g., on a system without a C++
compiler):

``` r
# Inside lbfgs_solve(), before building nll():
eng     <- .resolve_engine(opts$engine)
P_dense <- if (eng == "cpp") .as_dense_P(P) else NULL

# Inside the nll() closure:
nll <- function(theta) {
  util <- util_fn(theta, S, K)

  bel <- if (eng == "cpp") {
    lbfgs_bellman_cpp(util, P_dense, beta, opts$tol, opts$max_iter)
  } else {
    bellman_operator(util, P, beta = beta, opts = opts)
  }

  -sum(.safe_log(bel$ccp[cbind(obs_state, obs_action)]))
}
```

> **Why pre-convert outside the closure?** `.as_dense_P(P)` converts the
> sparse `dgCMatrix` objects to dense row-normalised matrices once per
> `lbfgs_solve()` call. This avoids repeated S4-slot parsing inside the
> hot path that executes once per optimiser function evaluation.

### 7d — Rebuild

After editing any `.cpp` file, reinstall the package to link the new
binary:

``` r
# From the shell:
# R CMD INSTALL .

# Or from inside an R session:
devtools::install(quick = TRUE)
```

------------------------------------------------------------------------

## End-to-end smoke test

Once all seven steps are complete, verify the new solver is fully
integrated:

``` r
library(ddcm)
data(bus_raw)

util_fn <- function(theta, S, K) {
  cbind(
    theta["cost"] * seq_len(S),       # maintain: linear mileage cost
    rep(theta["RC"], S)               # replace: fixed replacement cost
  )
}

fit <- ddcm(
  formula    = choice ~ miles | t,
  data       = bus_raw,
  util_fn    = util_fn,
  theta_init = c(cost = -0.5, RC = -5.0),
  beta       = 0.9,
  id_var     = "id",
  breaks     = list(miles = 10L),
  algorithm  = "lbfgs"
)

summary(fit)
cat("Algorithm used :", fit$algorithm, "\n")
cat("Inner class    :", class(fit$inner), "\n")
cat("Converged      :", fit$converged, "\n")
```

The `$algorithm` field on the returned `"ddcm"` object will be
`"lbfgs"`, the `$inner` slot will be a `"ddcm_lbfgs"` object, and all
downstream methods —
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`simulate()`](https://rdrr.io/r/stats/simulate.html),
[`plot()`](https://rdrr.io/r/graphics/plot.default.html),
[`update()`](https://rdrr.io/r/stats/update.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html) — will work without
modification because they dispatch on the outer `"ddcm"` class, not the
inner solver class.

------------------------------------------------------------------------

## See also

- [`vignette("bus-replacement", package = "ddcm")`](https://zvez-t.github.io/ddcm/articles/bus-replacement.md)
  — worked estimation example with NFXP, CCP, and MPEC side-by-side.
- [`?bellman_operator`](https://zvez-t.github.io/ddcm/reference/bellman_operator.md)
  — available inner-loop algorithms and their tuning parameters.
- [`?nfxp_solve`](https://zvez-t.github.io/ddcm/reference/nfxp_solve.md),
  [`?ccp_solve`](https://zvez-t.github.io/ddcm/reference/ccp_solve.md),
  [`?mpec_solve`](https://zvez-t.github.io/ddcm/reference/mpec_solve.md)
  — existing solver implementations to use as reference.

------------------------------------------------------------------------

## References

- Rust, J. (1987). Optimal replacement of GMC bus engines: An empirical
  model of Harold Zurcher. *Econometrica*, 55(5), 999–1033.
- Su, C.-L., & Judd, K. L. (2012). Constrained optimization approaches
  to estimation of structural models. *Econometrica*, 80(5), 2213–2230.
- Nocedal, J., & Wright, S. J. (2006). *Numerical Optimization* (2nd
  ed.). Springer. (Background on L-BFGS-B.)
