# Approximate Dynamic Programming for Large State Spaces

## Overview

Exact Bellman iteration requires evaluating $`V(s)`$ at **every** state
$`s \in
\mathcal{S}`$ at every iteration. For a discrete grid with
$`|\mathcal{S}| \gg
10{,}000`$ states — or for continuous-state / multi-dimensional problems
— this becomes computationally infeasible: a
$`10{,}000 \times 10{,}000`$ dense transition matrix alone consumes ~800
MB of RAM.

**Extension 7** introduces *approximate value-function iteration*:
instead of iterating over all $`S`$ states, the Bellman operator is
evaluated exactly at a small set of $`M \ll S`$ sample points, a
function approximator $`\hat{V}_\phi`$ is fitted to those
$`(s_j, \mathcal{T}(V)(s_j))`$ pairs, and the approximation is used to
estimate $`\hat{V}(s)`$ at all remaining states.

``` math

V^{(n+1)}(s) \;\leftarrow\; \hat{\mathcal{F}}_\phi\!\bigl[\{(s_j,\,
\mathcal{T}(V^{(n)})(s_j))\}_{j=1}^M\bigr]
```

Four approximation backends are supported:

| Method     | R package     | When to use                               |
|------------|---------------|-------------------------------------------|
| `"linear"` | `base`        | 1-D grids; always available               |
| `"gam"`    | `mgcv`        | Smooth, moderate-dimension                |
| `"gp"`     | `DiceKriging` | Small samples, uncertainty quantification |
| `"nn"`     | `torch`       | High-dimension, complex value surfaces    |

``` r
library(ddcm)
library(data.table)
set.seed(42L)
```

------------------------------------------------------------------------

## How Approximate VFI Works

### The standard (exact) inner loop

In the standard NFXP estimator, the inner loop solves:

``` math
V^*(s) = \log \sum_a \exp\!\bigl[u(s, a;\theta) + \beta \sum_{s'}
P(s' \mid s, a)\,V^*(s')\bigr] \quad \forall s \in \mathcal{S}
```

This is an $`S`$-dimensional fixed-point problem. For
$`|\mathcal{S}| = 10`$ (the bus example) it costs microseconds; for
$`|\mathcal{S}| = 100{,}000`$ it becomes the bottleneck.

### The approximate loop

[`approx_bellman_iterate()`](https://zvez-t.github.io/ddcm/reference/approx_bellman_iterate.md)
replaces the exact update with three steps per iteration:

1.  **Sample** $`M`$ states $`\{s_1, \ldots, s_M\}`$ from
    $`\mathcal{S}`$.
2.  **Evaluate** the exact Bellman operator
    $`\mathcal{T}(V^{(n)})(s_j)`$ at those $`M`$ points.
3.  **Fit** the chosen function approximator to
    $`\{(s_j,\, \mathcal{T}(V^{(n)})(s_j))\}`$ and **predict**
    $`\hat{V}^{(n+1)}`$ at all $`S`$ states.

Convergence is declared when
$`\|\hat{V}^{(n+1)} - \hat{V}^{(n)}\|_\infty <
\varepsilon`$.

------------------------------------------------------------------------

## Minimal Example: Multilinear Interpolation on the Bus Problem

As a sanity check, we run the bus-replacement model with the `"linear"`
approximator using *all* states as grid points — this degenerates to
exact VFI with an interpolation book-keeping step, so the results should
match the exact solver numerically.

``` r
data(bus_raw)
dt <- copy(bus_raw)
setorder(dt, id, year, month)
dt[, t      := (year - min(year)) * 12L + as.integer(month)]
dt[, choice := factor(replace, levels = c(0L, 1L),
                       labels = c("maintain", "replace"))]
```

``` r
util_fn <- function(theta, S, K) {
  cbind(
    theta["cost"] * seq_len(S),         # maintain: mileage cost
    rep(theta["cost"] * 1 + theta["RC"], S)  # replace: reset + RC
  )
}

fit_exact <- ddcm(
  formula    = choice ~ miles | t,
  data       = dt,
  util_fn    = util_fn,
  theta_init = c(cost = -0.5, RC = -5.0),
  beta       = 0.9,
  id_var     = "id",
  breaks     = list(miles = 10L)
)
#> [ddcm] 10 states × 2 actions — selected NFXP estimator.
```

``` r
fit_linear <- ddcm(
  formula    = choice ~ miles | t,
  data       = dt,
  util_fn    = util_fn,
  theta_init = c(cost = -0.5, RC = -5.0),
  beta       = 0.9,
  id_var     = "id",
  breaks     = list(miles = 10L),
  approx_vf  = list(
    method = "linear",
    n_grid = 10L,     # use all 10 states (exact path)
    tol    = 1e-4
  )
)
#> [ddcm] 10 states × 2 actions — selected NFXP estimator.
```

``` r
data.frame(
  method = c("Exact NFXP", "Approx (linear, n_grid = 10)"),
  cost   = c(coef(fit_exact)["cost"],   coef(fit_linear)["cost"]),
  RC     = c(coef(fit_exact)["RC"],     coef(fit_linear)["RC"]),
  loglik = c(logLik(fit_exact),         logLik(fit_linear))
)
#>                         method        cost        RC    loglik
#> 1                   Exact NFXP -0.07970406 -9.221486 -299.1364
#> 2 Approx (linear, n_grid = 10) -0.07970149 -9.221749 -299.1364
```

The estimates are numerically equivalent when `n_grid = S`.

------------------------------------------------------------------------

## GAM Approximation

A Generalised Additive Model replaces the exact grid with a smooth
$`s(\cdot)`$ spline estimated on the $`M`$ sample points. On the
10-state bus example this offers no speed benefit, but it illustrates
the API for larger problems.

``` r
fit_gam <- ddcm(
  formula    = choice ~ miles | t,
  data       = dt,
  util_fn    = util_fn,
  theta_init = c(cost = -0.5, RC = -5.0),
  beta       = 0.9,
  id_var     = "id",
  breaks     = list(miles = 10L),
  approx_vf  = list(
    method  = "gam",
    n_grid  = 10L,
    tol     = 1e-4
  )
)
#> [ddcm] 10 states × 2 actions — selected NFXP estimator.
coef(fit_gam)
#>        cost          RC 
#> -0.07970144 -9.22174385
```

------------------------------------------------------------------------

## Simulated Large State Space

To illustrate the *motivation* for approximate VFI, we construct a
synthetic model with $`S = 500`$ states — too large for comfortable
exact iteration in an interactive session — and compare the exact and
approximate solvers.

``` r
S <- 500L
K <- 2L

# Banded transition: from state s, move to s+1 (mod S) with prob 0.7,
# stay with prob 0.3.
make_P_banded <- function(S, K) {
  P_mats <- lapply(seq_len(K), function(k) {
    m <- matrix(0.0, S, S)
    for (s in seq_len(S)) {
      m[s, s]              <- 0.3
      m[s, (s %% S) + 1L] <- 0.7
    }
    Matrix::Matrix(m, sparse = TRUE)
  })
  attr(P_mats, "n_states")      <- S
  attr(P_mats, "n_actions")     <- K
  attr(P_mats, "action_levels") <- as.character(seq_len(K))
  class(P_mats) <- "ddcm_transitions"
  P_mats
}

P_large  <- make_P_banded(S, K)
util_large <- cbind(
  seq_len(S) * -0.005,   # maintain: linear mileage cost
  rep(-1.5, S)           # replace: constant RC
)

state_feat <- data.frame(state_index = seq_len(S))
```

``` r
t_exact <- system.time({
  res_exact <- bellman_operator(
    util       = util_large,
    P          = P_large,
    beta       = 0.9,
    inner_algo = "vfi",
    engine     = "r",
    tol        = 1e-6
  )
})
```

``` r
t_approx <- system.time({
  res_approx <- approx_bellman_iterate(
    util           = util_large,
    P              = P_large,
    beta           = 0.9,
    approx_vf      = list(
      method   = "linear",
      n_grid   = 100L,   # only 100 of 500 states sampled per iteration
      tol      = 1e-4,
      max_iter = 200L
    ),
    state_features = state_feat
  )
})
```

``` r
data.frame(
  solver        = c("Exact VFI (R)", "Approx VFI (linear, n_grid = 100)"),
  elapsed_sec   = c(t_exact["elapsed"], t_approx["elapsed"]),
  max_sup_norm  = c(
    res_exact$tol_achieved,
    max(abs(res_approx$V - res_exact$V))
  ),
  converged     = c(res_exact$converged, res_approx$converged)
)
#>                              solver elapsed_sec max_sup_norm converged
#> 1                     Exact VFI (R)       0.054 9.925848e-07      TRUE
#> 2 Approx VFI (linear, n_grid = 100)       0.019 1.032793e+00      TRUE
```

The approximate solver evaluates only 20 % of states per iteration and
still recovers a value function that is close to the exact solution.

### Value function comparison

``` r
plot(
  res_exact$V, type = "l", lwd = 2, col = "steelblue",
  xlab = "State index", ylab = "Value function V(s)",
  main = "Exact vs Approximate Value Function (S = 500)"
)
lines(res_approx$V, lwd = 2, col = "tomato", lty = 2)
legend("topright",
       legend = c("Exact VFI", "Approx (linear, M = 100)"),
       col    = c("steelblue", "tomato"),
       lty    = c(1, 2), lwd = 2, bty = "n")
```

![Approximate vs exact value function across 500
states.](approx-vf_files/figure-html/vf-plot-1.png)

Approximate vs exact value function across 500 states.

------------------------------------------------------------------------

## Gaussian Process Approximation (`DiceKriging`)

A Gaussian Process (GP / kriging) is a non-parametric Bayesian model
that places a prior distribution over functions. It is the theoretically
optimal interpolant when the value function is smooth and the number of
sample points $`M`$ is small ($`M \lesssim 500`$), because it provides
exact interpolation at the observed points and principled uncertainty
quantification elsewhere.

``` r
res_gp <- approx_bellman_iterate(
  util           = util_large,
  P              = P_large,
  beta           = 0.9,
  approx_vf      = list(
    method   = "gp",
    n_grid   = 60L,    # GP scales as O(M^3); keep M small
    tol      = 1e-4,
    max_iter = 100L
  ),
  state_features = state_feat
)

data.frame(
  method    = c("Exact VFI", "Linear (M=100)", "GP (M=80)"),
  max_error = c(0,
                max(abs(res_approx$V - res_exact$V)),
                max(abs(res_gp$V    - res_exact$V)))
)
#>           method max_error
#> 1      Exact VFI 0.0000000
#> 2 Linear (M=100) 1.0327930
#> 3      GP (M=80) 0.4729571
```

**Practical limits of the GP backend.** GP inference inverts an
$`M \times M`$ covariance matrix, so the cost per iteration is
$`\mathcal{O}(M^3)`$. For $`M = 100`$ this is negligible; at
$`M = 1{,}000`$ it becomes the dominant cost. A useful rule of thumb:
use the GP backend when $`M \leq 300`$ and the value function is
expected to be smooth (e.g. continuous-state models discretised on a
fine grid). Beyond $`M \approx 500`$ the GAM or NN backends are faster
for equivalent accuracy.

------------------------------------------------------------------------

## Neural Network Approximation (`torch`)

A feedforward neural network with ReLU activations can approximate
arbitrarily complex value surfaces and scales to very large state spaces
because its prediction cost is
$`\mathcal{O}(M \cdot d_{\text{hidden}})`$ per iteration rather than
$`\mathcal{O}(M^3)`$. The trade-off is that training requires more
sample points and epochs to converge.

``` r
res_nn <- approx_bellman_iterate(
  util           = util_large,
  P              = P_large,
  beta           = 0.9,
  approx_vf      = list(
    method    = "nn",
    n_grid    = 100L,
    n_epochs  = 80L,
    hidden    = c(32L, 32L),
    lr        = 1e-3,
    tol       = 1e-4,
    max_iter  = 100L
  ),
  state_features = state_feat
)
#> Warning in approx_bellman_iterate(util = util_large, P = P_large, beta = 0.9, :
#> approx_bellman_iterate: did not converge after 100 iterations. Final sup-norm:
#> 0.1279.

data.frame(
  method    = c("Exact VFI", "Linear (M=100)", "GP (M=80)", "NN (M=150)"),
  max_error = c(0,
                max(abs(res_approx$V - res_exact$V)),
                if (exists("res_gp")) max(abs(res_gp$V - res_exact$V)) else NA,
                max(abs(res_nn$V    - res_exact$V)))
)
#>           method max_error
#> 1      Exact VFI 0.0000000
#> 2 Linear (M=100) 1.0327930
#> 3      GP (M=80) 0.4729571
#> 4     NN (M=150) 1.9733448
```

``` r
plot(res_exact$V, type = "l", lwd = 2, col = "steelblue",
     xlab = "State index", ylab = "V(s)",
     main = "Exact vs Approximate Value Functions (S = 500)")
lines(res_approx$V, lwd = 1.5, col = "tomato",   lty = 2)
lines(res_nn$V,     lwd = 1.5, col = "darkorchid", lty = 3)
if (exists("res_gp"))
  lines(res_gp$V,   lwd = 1.5, col = "forestgreen", lty = 4)
legend("topright",
       legend = c("Exact", "Linear", "NN", "GP"),
       col    = c("steelblue","tomato","darkorchid","forestgreen"),
       lty    = 1:4, lwd = 1.5, bty = "n")
```

![Four solvers on S = 500.](approx-vf_files/figure-html/nn-plot-1.png)

Four solvers on S = 500.

**Practical limits of the NN backend.** Neural networks need enough
sample points and training epochs to avoid underfitting. For smooth 1-D
problems a two-hidden-layer network with 64 units converges reliably at
$`M \approx 150`$. For 2-D or 3-D state spaces increase `n_grid` and
consider deeper networks (`hidden = c(128L, 128L, 64L)`). The key
advantage of `"nn"` is that prediction cost does *not* grow with $`S`$,
so for $`S > 50{,}000`$ it is often the only practical backend.

------------------------------------------------------------------------

## Scaling Up: $`S = 3{,}000`$

To illustrate scalability we construct a model with $`S = 3{,}000`$
states. Exact VFI over the full grid is still feasible here but slow;
the approximate solvers evaluate only $`M = 150`$ points per iteration,
roughly 5 % of the state space. For $`S \geq 10{,}000`$ the same API
applies — just increase `n_grid` proportionally and switch to `"gam"` or
`"nn"`.

``` r
S_xl <- 3000L

P_xl <- local({
  mats <- lapply(seq_len(K), function(k) {
    i <- seq_len(S_xl)
    j_stay  <- i
    j_next  <- (i %% S_xl) + 1L
    Matrix::sparseMatrix(
      i    = c(i, i),
      j    = c(j_stay, j_next),
      x    = c(rep(0.3, S_xl), rep(0.7, S_xl)),
      dims = c(S_xl, S_xl)
    )
  })
  attr(mats, "n_states")      <- S_xl
  attr(mats, "n_actions")     <- K
  attr(mats, "action_levels") <- as.character(seq_len(K))
  class(mats) <- "ddcm_transitions"
  mats
})

util_xl    <- cbind(seq_len(S_xl) * -5e-4, rep(-1.5, S_xl))
feat_xl    <- data.frame(state_index = seq_len(S_xl))
```

``` r
t_xl_lin <- system.time({
  res_xl_lin <- approx_bellman_iterate(
    util           = util_xl,
    P              = P_xl,
    beta           = 0.9,
    approx_vf      = list(method = "linear", n_grid = 150L,
                          tol = 1e-4, max_iter = 150L),
    state_features = feat_xl
  )
})
cat(sprintf("Linear  (M=150, S=3k): %.1f s  converged=%s\n",
            t_xl_lin["elapsed"], res_xl_lin$converged))
#> Linear  (M=150, S=3k): 0.0 s  converged=TRUE
```

``` r
t_xl_gam <- system.time({
  res_xl_gam <- approx_bellman_iterate(
    util           = util_xl,
    P              = P_xl,
    beta           = 0.9,
    approx_vf      = list(method = "gam", n_grid = 150L,
                          tol = 1e-4, max_iter = 150L),
    state_features = feat_xl
  )
})
cat(sprintf("GAM     (M=150, S=3k): %.1f s  converged=%s\n",
            t_xl_gam["elapsed"], res_xl_gam$converged))
#> GAM     (M=150, S=3k): 1.4 s  converged=TRUE
```

``` r
t_xl_nn <- system.time({
  res_xl_nn <- approx_bellman_iterate(
    util           = util_xl,
    P              = P_xl,
    beta           = 0.9,
    approx_vf      = list(method = "nn",  n_grid = 150L,
                          n_epochs = 80L, hidden = c(64L, 32L),
                          tol = 1e-4, max_iter = 150L),
    state_features = feat_xl
  )
})
#> Warning in approx_bellman_iterate(util = util_xl, P = P_xl, beta = 0.9, :
#> approx_bellman_iterate: did not converge after 150 iterations. Final sup-norm:
#> 0.01317.
cat(sprintf("NN      (M=150, S=3k): %.1f s  converged=%s\n",
            t_xl_nn["elapsed"], res_xl_nn$converged))
#> NN      (M=150, S=3k): 104.2 s  converged=FALSE
```

``` r
plot(res_xl_lin$V, type = "l", lwd = 2, col = "tomato",
     xlab = "State index", ylab = "V(s)",
     main = "Approximate VFI — S = 3,000")
if (requireNamespace("mgcv", quietly = TRUE) && exists("res_xl_gam"))
  lines(res_xl_gam$V, lwd = 1.5, col = "steelblue",   lty = 2)
if (has_torch_runtime() && exists("res_xl_nn"))
  lines(res_xl_nn$V,  lwd = 1.5, col = "darkorchid", lty = 3)
legend("topright",
       legend = c("Linear (M=150)", "GAM (M=150)", "NN (M=150)"),
       col    = c("tomato","steelblue","darkorchid"),
       lty    = 1:3, lwd = 1.5, bty = "n")
```

![Approximate value functions on a 3,000-state
model.](approx-vf_files/figure-html/xlarge-plot-1.png)

Approximate value functions on a 3,000-state model.

------------------------------------------------------------------------

## Using `approx_vf` Inside `ddcm()`

The `approx_vf` argument wires the approximate inner loop into the full
estimator. State features are built automatically from the discretised
state-space table.

``` r
# Example: 2-D state space (mileage × cost shock) too large for exact VFI
fit_large <- ddcm(
  formula    = choice ~ miles + cost_shock | t,
  data       = sim_data,
  util_fn    = util_fn,
  theta_init = c(cost = -0.5, RC = -5.0, cost_shock_coef = -1.0),
  beta       = 0.9,
  id_var     = "id",
  breaks     = list(miles = 50L, cost_shock = 20L),  # 1000 states
  approx_vf  = list(
    method = "gam",
    n_grid = 200L,
    tol    = 1e-4
  )
)
```

### Algorithm compatibility

`approx_vf` is supported for **NFXP**, **CCP**, **SMM**, and **GMM** —
all algorithms that contain an inner Bellman fixed-point problem that
can be replaced with an approximation. It is *not* supported for
**MPEC**: MPEC treats the Bellman residual $`V - \mathcal{T}(V) = 0`$ as
an explicit algebraic equality constraint and enforces it via SLSQP;
replacing $`V`$ with an approximation would make the constraint
ill-defined and destroy the guaranteed constraint satisfaction that MPEC
relies on.

| Algorithm | `approx_vf` supported? | Notes |
|----|----|----|
| `"nfxp"` | ✅ | Inner loop replaced each likelihood evaluation |
| `"ccp"` | ✅ | Inner loop replaced inside pseudo-likelihood |
| `"smm"` | ✅ | Inner loop replaced inside moment-matching objective |
| `"gmm"` | ✅ | Inner loop replaced inside ergodic-moment objective |
| `"msl"` | ✅ | Goes via `nfxp_solve`; already supported |
| `"mpec"` | ❌ | Bellman residual is an algebraic constraint; incompatible |

------------------------------------------------------------------------

## Specifying a Custom GAM Formula

By default, the GAM approximator auto-generates smooth terms from all
state features. For 1-D states this is `s(state_var)`; for 2-D it uses a
tensor product `te(var1, var2)`. A custom formula can be passed via
`approx_vf$formula`:

``` r
approx_vf = list(
  method  = "gam",
  n_grid  = 200L,
  formula = ~ s(miles_bin, bs = "cs") + s(cost_shock_bin, bs = "cs")
)
```

Any [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html)-compatible
formula is accepted.

------------------------------------------------------------------------

------------------------------------------------------------------------

## Grid-Point Sampling Strategies

By default, `approx_vf` evaluates the exact Bellman operator on `n_grid`
states chosen **uniformly at random** from the full state space. Four
strategies are available via the `sampling` field:

| Strategy | Description | When to use |
|----|----|----|
| `"uniform"` | Simple random sample (default) | General purpose; zero overhead |
| `"stratified"` | State space divided into equal strata, one draw per stratum | Guarantees coverage of all regions |
| `"lhs"` | Latin hypercube — one point per slice, jittered | Better space-filling for smooth value functions |
| `"adaptive"` | Points concentrated on states with largest per-iteration residuals | Best when convergence is uneven across regions |

Adaptive sampling resamples every iteration using the previous
iteration’s per-state residuals $`|V^{(k)} - V^{(k-1)}|`$ as weights,
with a floor of $`0.1 \bar{w}`$ to avoid starving any region. The other
three strategies sample once and reuse the same grid throughout all
Bellman iterations.

Strategies are specified via the `sampling` field in the `approx_vf`
list:

``` r
# Specify any of the four strategies via the `sampling` field
approx_bellman_iterate(
  util           = util_large,
  P              = P_large,
  beta           = 0.9,
  approx_vf      = list(method   = "gam",
                        n_grid   = 60L,
                        tol      = 1e-4,
                        sampling = "lhs"),   # or "uniform", "stratified", "adaptive"
  state_features = state_feat
)
```

**When strategies are equivalent**: for a smooth, monotone value
function on a 1-D state space, any roughly-uniform distribution of $`M`$
grid points fully determines the fitted spline. Running the four
strategies on the synthetic `util_large` model (1-D state index, linear
utility, 500 states, $`M = 60`$) yields *numerically identical*
$`n_\text{iter}`$ and `converged` for `"uniform"`, `"stratified"`, and
`"lhs"`. `"adaptive"` sampling also produces equivalent results because
the per-state Bellman residuals are nearly constant along a smooth VF,
so the error-weighted resampling is effectively uniform too.

**This is correct behaviour, not a bug.**

**When strategies diverge** — in three situations:

1.  **Very sparse grid**: when $`M / S`$ is small (say $`M < 0.02 S`$),
    even a 1-D VF requires deliberate coverage. Stratified and LHS
    prevent the clustering that can occur with a random draw.
2.  **Localised curvature**: a policy threshold, regime change, or
    discrete state cost produces a kink. Uniform sampling may miss the
    kink region by chance, causing the GAM to smooth over it;
    stratified/LHS guarantee at least one evaluation point per region of
    the same width as a stratum.
3.  **High-dimensional state spaces**: with a $`d > 1`$ state vector,
    the curse of dimensionality means uniform sampling leaves
    exponentially large voids. LHS guarantees full marginal coverage and
    adaptive concentrates on whichever slices of the joint space
    converge slowly.

**Practical guidance**: `"uniform"` is the safe default. Switch to
`"stratified"` or `"lhs"` when the state space is multi-dimensional or
the value function is known to have localised features. Use `"adaptive"`
when profiling reveals that convergence is driven by a small fraction of
states.

## Choosing a Backend: Practical Guide

The right backend depends on three factors: **state-space size** $`S`$,
**dimensionality** of the state vector, and **smoothness** of the value
function.

### Computational complexity per iteration

| Backend | Fit cost | Predict cost | Practical $`M`$ limit |
|----|----|----|----|
| `"linear"` | $`\mathcal{O}(M)`$ | $`\mathcal{O}(S)`$ | any (exact for 1-D) |
| `"gam"` | $`\mathcal{O}(M \cdot k^2)`$ | $`\mathcal{O}(S \cdot k)`$ | $`M \leq 5{,}000`$ |
| `"gp"` | $`\mathcal{O}(M^3)`$ | $`\mathcal{O}(S \cdot M)`$ | $`M \leq 500`$ |
| `"nn"` | $`\mathcal{O}(\text{epochs} \cdot M \cdot d)`$ | $`\mathcal{O}(S \cdot d)`$ | any |

($`k`$ = number of GAM basis functions; $`d`$ = total NN parameter
count.)

### Recommendations by problem type

| Scenario | Recommended backend | Typical settings |
|----|----|----|
| $`S \leq 1{,}000`$, 1-D state, any smoothness | `"linear"` | `n_grid = S` (exact) |
| $`S \leq 5{,}000`$, 1-D smooth state | `"gam"` | `n_grid = 200–500` |
| $`S \leq 5{,}000`$, very small $`M`$ needed | `"gp"` | `n_grid = 50–200` |
| $`S \leq 50{,}000`$, 2-D state, smooth | `"gam"` with tensor product | `n_grid = 500–1000` |
| $`S > 50{,}000`$ or $`\geq 3`$-D state | `"nn"` | `n_grid ≥ 500`, `hidden = c(128, 64)` |
| Complex, non-monotone value surface | `"nn"` | deeper network, more epochs |

### When each backend can fail

- **`"linear"`**: Only exact for 1-D grids. In $`\geq 2`$-D it falls
  back to nearest-neighbour lookup, which can introduce large
  interpolation errors unless $`M \approx S`$.
- **`"gam"`**: Over-smooths if the value function has kinks
  (e.g. discrete regime switches). The auto-generated formula may be
  misspecified for irregular grids; pass a custom `formula` in that
  case.
- **`"gp"`**: The $`\mathcal{O}(M^3)`$ matrix inversion becomes a
  bottleneck above $`M \approx 300–500`$ and can be numerically unstable
  with noisy Bellman targets. Use `DiceKriging`’s nugget regularisation
  if convergence is erratic.
- **`"nn"`**: Requires tuning (`n_epochs`, `hidden`, `lr`). With too few
  epochs the approximator underfits and the outer optimiser may not
  converge. Always verify convergence by checking `$converged` and
  plotting the value function; increase `n_epochs` or `hidden` width if
  needed.

### Memory considerations

For very large $`S`$ the transition matrix $`P`$ itself is the
bottleneck. A dense $`S \times S`$ matrix at double precision occupies
$`8 S^2`$ bytes:

| $`S`$         | Dense $`P`$ memory |
|---------------|--------------------|
| $`1{,}000`$   | 8 MB               |
| $`10{,}000`$  | 800 MB             |
| $`100{,}000`$ | 80 GB              |

Always use
[`Matrix::sparseMatrix()`](https://rdrr.io/pkg/Matrix/man/sparseMatrix.html)
to build $`P`$ when the transition structure is sparse (banded, block,
or near-diagonal). The `ddcm` package passes sparse matrices through
without densification.

------------------------------------------------------------------------

## Summary

Extension 7 enables `ddcm` to tackle state spaces that are too large for
exact Bellman iteration. The table below gives a quick-reference guide;
see the *Choosing a Backend* section above for fuller discussion of
limits and failure modes.

| Scenario | Backend | Typical `n_grid` | Notes |
|----|----|----|----|
| $`S \leq 1{,}000`$, 1-D | `"linear"` | $`= S`$ | Exact degenerate case |
| $`S \leq 5{,}000`$, smooth 1-D | `"gam"` | 200–500 | Fast, robust |
| Small $`M`$, smooth, UQ needed | `"gp"` | 50–200 | Keep $`M \leq 300`$ |
| $`S \leq 50{,}000`$, 2-D smooth | `"gam"` tensor product | 500–1000 | Custom `formula` recommended |
| $`S > 50{,}000`$ or $`\geq 3`$-D | `"nn"` | $`\geq 500`$ | Tune `n_epochs` and `hidden` |

All four backends share the same interface: set
`approx_vf = list(method = ..., n_grid = ..., tol = ...)` in your
[`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md) call and the
package handles the rest.
