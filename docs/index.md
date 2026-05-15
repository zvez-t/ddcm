# ddcm

> Solvers for Dynamic Discrete Choice Models in R

`ddcm` is an R package that provides a unified, formula-driven interface
for estimating **dynamic discrete choice (DDC)** models. For
single-agent models, the main entry point is
[`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md); for
multi-agent dynamic games, the package now also provides
[`ddcm_game()`](https://zvez-t.github.io/ddcm/reference/ddcm_game.md)
plus equilibrium helpers such as
[`new_game()`](https://zvez-t.github.io/ddcm/reference/new_game.md),
[`compute_mpe()`](https://zvez-t.github.io/ddcm/reference/compute_mpe.md),
and
[`equilibrium_ccps()`](https://zvez-t.github.io/ddcm/reference/equilibrium_ccps.md).

The package covers the full structural workflow — state-space
construction, empirical transition estimation, Bellman-equation
solution, maximum-likelihood or moment-based parameter recovery,
non-separable / correlated-shock estimation via MSL, latent-state
filtering via exact discrete HMM methods, jointly estimated parametric
transition models, finite-mixture estimation for unobserved agent
heterogeneity, approximate dynamic programming for large state spaces,
full Bayesian posterior inference via IJC and HMC (Stan),
simulation-based inference via neural posterior estimation (SBI/NPE),
structural synthetic-data generation, and multi-agent Markov Perfect
Equilibrium estimation — with smart algorithm dispatch, optional MPEC
estimation, likelihood-free SMM/GMM estimation, a first-class DGP
laboratory, and built-in post-estimation methods.

------------------------------------------------------------------------

## Features

| Feature | Details |
|----|----|
| **Formula interface** | `choice ~ sv1 + sv2 \| time_var` — familiar R syntax |
| **Automatic algorithm selection** | Switches between NFXP and CCP based on state-space cardinality |
| **NFXP** | Rust (1987) Nested Fixed Point — exact solution, best for small/medium state spaces |
| **CCP / NPL** | Hotz & Miller (1993) / Aguirregabiria & Mira (2002) — avoids inner loop, scales to large state spaces |
| **Multi-agent / dynamic games** | [`new_game()`](https://zvez-t.github.io/ddcm/reference/new_game.md), [`ddcm_game()`](https://zvez-t.github.io/ddcm/reference/ddcm_game.md), [`compute_mpe()`](https://zvez-t.github.io/ddcm/reference/compute_mpe.md), [`check_equilibrium()`](https://zvez-t.github.io/ddcm/reference/check_equilibrium.md), and [`equilibrium_ccps()`](https://zvez-t.github.io/ddcm/reference/equilibrium_ccps.md) for Markov Perfect Equilibrium estimation via NPL-for-games and BBL |
| **Finite horizon** | Backward induction over a user-specified number of periods |
| **Infinite horizon** | Contraction-mapping value function iteration |
| **On-the-fly discretisation** | Continuous state variables binned via quantile or explicit cutpoints |
| **Sparse transitions** | `dgCMatrix` transition matrices via `Matrix` — memory-efficient for large grids |
| **S3 methods** | `print`, `summary`, `coef`, `logLik`, `predict`, `simulate`, `vcov`, `nobs`, `residuals`, `plot`, `update` |
| **Domain methods** | [`value_function()`](https://zvez-t.github.io/ddcm/reference/value_function.md), [`policy_function()`](https://zvez-t.github.io/ddcm/reference/policy_function.md) for extracting model objects |
| **Utility specification** | Function closure, per-action formula list, or single formula — all normalised via [`make_util_fn()`](https://zvez-t.github.io/ddcm/reference/make_util_fn.md) |
| **C++/Rcpp engine** | Bellman VFI and log-likelihood in C++ (Rcpp + RcppArmadillo) with automatic pure-R fallback |
| **Computation engine control** | `engine = "auto"/"cpp"/"r"` on every solver |
| **12 inner-loop solvers** | `inner_algo = "auto"` selects the best method; explicit choices: `"vfi"`, `"howard"`, `"aitken"`, `"steffensen"`, `"squarem"`, `"anderson"`, `"epsilon"`, `"newton_mpi"`, `"sor"`, `"randomized"`, `"multigrid"`, `"concave_monotone"` |
| **Generalised error distributions** | `error_dist = "ev1"` (logit, default) \| `"normal"` (probit, MC) \| `"gev"` (nested-logit, analytic) \| `"custom"` (user-supplied Emax + CCP closures) \| `"nonsep"` (correlated / non-separable simulated shocks) via [`make_error_dist()`](https://zvez-t.github.io/ddcm/reference/make_error_dist.md) |
| **MPEC solver** | Su & Judd (2012) constrained MLE; joint (θ,V) optimisation via `nloptr` SLSQP; analytical V gradient; Bellman constraint Jacobian; `algorithm = "mpec"` |
| **SMM solver** | McFadden (1989) Simulated Method of Moments; forward-simulates ergodic paths at each candidate θ; vectorised inverse-CDF sampler; two-step efficient weight via [`hac_weight()`](https://zvez-t.github.io/ddcm/reference/hac_weight.md) / [`optimal_weight()`](https://zvez-t.github.io/ddcm/reference/optimal_weight.md); `algorithm = "smm"` |
| **GMM solver** | Analytic ergodic-distribution moments (no simulation); stationary distribution via linear solve; delta-method [`vcov()`](https://rdrr.io/r/stats/vcov.html); `algorithm = "gmm"` |
| **MSL solver for non-separable shocks** | Maximum Simulated Likelihood with `algorithm = "msl"`, `error_sep = FALSE`, `n_sim_draws`, and `shock_process` for correlated, AR(1), and latent-type shock structures |
| **Latent-state HMM filtering** | [`ddcm_hmm()`](https://zvez-t.github.io/ddcm/reference/ddcm_hmm.md) + [`new_hmm_obs()`](https://zvez-t.github.io/ddcm/reference/new_hmm_obs.md) for partially observed states: exact HMM forward algorithm likelihood, [`hmm_filter()`](https://zvez-t.github.io/ddcm/reference/hmm_filter.md) / [`hmm_smoother()`](https://zvez-t.github.io/ddcm/reference/hmm_smoother.md) / [`hmm_viterbi()`](https://zvez-t.github.io/ddcm/reference/hmm_viterbi.md) for post-estimation belief analysis, belief-weighted [`predict()`](https://rdrr.io/r/stats/predict.html) |
| **Jointly estimated transition parameters** | [`new_transition_model()`](https://zvez-t.github.io/ddcm/reference/new_transition_model.md) + `ddcm(..., transition_model, gamma_init)` for parametric P(s′\|s,a;γ); built-in `"ordered_logit"` and `"mnl"` types; custom closures via `"custom"`; joint NFXP over (θ,γ); `coef(which="gamma")`, joint [`vcov()`](https://rdrr.io/r/stats/vcov.html), and [`logLik()`](https://rdrr.io/r/stats/logLik.html) df accounting for γ |
| **Finite-mixture estimation** | [`ddcm_mixture()`](https://zvez-t.github.io/ddcm/reference/ddcm_mixture.md) + [`new_mixture_dgp()`](https://zvez-t.github.io/ddcm/reference/new_mixture_dgp.md) for K-type agent heterogeneity; MLE-NFXP and EM-NFXP algorithms; per-individual log-likelihood via [`indiv_loglik()`](https://zvez-t.github.io/ddcm/reference/indiv_loglik.md); posterior type assignments from [`predict()`](https://rdrr.io/r/stats/predict.html); BIC type-count selection via [`select_n_types()`](https://zvez-t.github.io/ddcm/reference/select_n_types.md); convert fitted models to solved DGPs with [`as_dgp()`](https://zvez-t.github.io/ddcm/reference/as_dgp.md) |
| **Approximate value function iteration** | [`approx_bellman_iterate()`](https://zvez-t.github.io/ddcm/reference/approx_bellman_iterate.md) + [`make_vf_approximator()`](https://zvez-t.github.io/ddcm/reference/make_vf_approximator.md) for large state spaces ($`|S|\gg 10{,}000`$); four approximators: `"linear"` (base), `"gam"` (`mgcv`), `"gp"` (`DiceKriging`), `"nn"` (`torch`); activatable via `ddcm(..., approx_vf = list(...))` |
| **Full Bayesian estimation** | [`ddcm_bayes()`](https://zvez-t.github.io/ddcm/reference/ddcm_bayes.md) + [`make_prior()`](https://zvez-t.github.io/ddcm/reference/make_prior.md) for full posterior inference; IJC (Metropolis-within-Gibbs, any `util_fn`); warm-start NFXP initialisation; `print`, `summary`, `plot` S3 methods; [`as.ddcm()`](https://zvez-t.github.io/ddcm/reference/as.ddcm.md) converter |
| **Simulation-based inference (SBI / NPE)** | [`ddcm_sbi()`](https://zvez-t.github.io/ddcm/reference/ddcm_sbi.md) + [`sbi_simulate()`](https://zvez-t.github.io/ddcm/reference/sbi_simulate.md) + [`sbi_predict()`](https://zvez-t.github.io/ddcm/reference/sbi_predict.md) for amortised neural posterior estimation; [`compute_summary_stats()`](https://zvez-t.github.io/ddcm/reference/compute_summary_stats.md) feature extraction; conditional diagonal-Gaussian and RealNVP affine-coupling flow architectures (`flow_spec$type = "gaussian"` \| `"coupling"`); requires `torch`; near-zero inference cost after offline training |
| **Structural synthetic-data lab** | [`new_dgp()`](https://zvez-t.github.io/ddcm/reference/new_dgp.md), [`solve_dgp()`](https://zvez-t.github.io/ddcm/reference/solve_dgp.md), [`simulate_dgp()`](https://zvez-t.github.io/ddcm/reference/simulate_dgp.md), [`perturb_dgp()`](https://zvez-t.github.io/ddcm/reference/perturb_dgp.md), [`monte_carlo_study()`](https://zvez-t.github.io/ddcm/reference/monte_carlo_study.md), and [`as_dgp()`](https://zvez-t.github.io/ddcm/reference/as_dgp.md) for Monte Carlo studies, power analysis, and misspecification experiments |
| **High-performance internals** | `data.table` throughout; sparse transitions via `Matrix`; BLAS/LAPACK linear algebra |
| **Multi-core parallelism** | `ddcm_parallel_plan(workers)` configures OpenMP C++ threads and `future_lapply` R workers in one call; default `workers = 1L` is CRAN-safe |
| **Comprehensive test suite** | `testthat` coverage across state-space construction, transitions, C++ equivalence, all 12 inner-loop algorithms, NFXP/CCP/MPEC/SMM/GMM/MSL integration, utility specification, generalised and non-separable error distributions, finite-mixture (MLE-NFXP, EM-NFXP, type selection), approximate VF (all four approximators), Bayesian IJC sampler, simulation-based inference (SBI), dynamic-game estimation (`npl_game` / `bbl`), and the full synthetic-data / DGP workflow |

------------------------------------------------------------------------

## Installation

### Standard (recommended)

Requires a C++ compiler — g++/clang++ on Linux/macOS, or
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows. The
build compiles the Rcpp/RcppArmadillo engine automatically.

``` r
# install.packages("remotes")
remotes::install_github("zvez-t/ddcm")
```

### Pure-R build (no compiler required)

If you do not have a C++ compiler, or simply want to skip native
compilation, pass `--without-rcpp` via `configure.args`. All
functionality is identical; computations fall back to pure-R
implementations automatically.

``` r
remotes::install_github("zvez-t/ddcm", configure.args = "--without-rcpp")
```

### Local source install

``` r
# Standard
R CMD INSTALL /path/to/ddcm

# Pure-R opt-out
R CMD INSTALL --configure-args="--without-rcpp" /path/to/ddcm
```

`algorithm = "mpec"` additionally requires the optional `nloptr`
package:

``` r
install.packages("nloptr")
```

Parallel game solving via `ddcm_game(..., parallel = TRUE)` additionally
requires the optional `future` and `future.apply` packages.

------------------------------------------------------------------------

## Parallel execution

`ddcm` supports multi-core execution at two levels with a single helper:

``` r
ddcm_parallel_plan(workers = 4L)   # use 4 cores for C++ and R loops
```

**C++ / OpenMP** — row-parallel Bellman operators, Monte Carlo Emax
functions, and the HMM panel log-likelihood are parallelised via
`#pragma omp parallel for`.

**R / future.apply** — type loops in
[`ddcm_mixture()`](https://zvez-t.github.io/ddcm/reference/ddcm_mixture.md),
Monte Carlo replications in
[`monte_carlo_study()`](https://zvez-t.github.io/ddcm/reference/monte_carlo_study.md),
simulation budget in
[`sbi_simulate()`](https://zvez-t.github.io/ddcm/reference/sbi_simulate.md),
and agent best-response evaluation in
[`npl_game()`](https://zvez-t.github.io/ddcm/reference/npl_game.md)
dispatch to `future_lapply()`.

The default is `workers = 1L` (single-threaded, CRAN-compatible).
Restore it with `ddcm_parallel_plan(1L)`.

``` r
# 4 cores for both layers
ddcm_parallel_plan(workers = 4L)

# Manage the future plan yourself (e.g. already using a cluster)
ddcm_parallel_plan(workers = 4L, r_plan = FALSE)

# Query the active OpenMP thread count
omp_get_threads()
```

------------------------------------------------------------------------

## Quick start

The example below replicates Rust’s (1987) bus engine replacement
problem using the `bus_raw` dataset bundled with the package.

``` r
library(ddcm)
library(data.table)

data(bus_raw)
dt <- as.data.table(bus_raw)

# ── 1. Define the flow utility ─────────────────────────────────────────────
# theta[1] = per-unit mileage cost (< 0)
# theta[2] = one-time engine replacement cost (< 0)
util_bus <- function(theta, S, K) {
  miles <- seq_len(S)
  matrix(
    c(theta[1] * miles,            # action 0: keep operating
      theta[1] * 1 + theta[2]),    # action 1: replace (odometer resets)
    nrow = length(miles), ncol = K
  )
}

dt[, t := seq_len(.N), by = id]

# ── 2. Fit with NFXP ───────────────────────────────────────────────────────
fit <- ddcm(
  formula    = replace ~ miles | t,
  data       = dt,
  util_fn    = util_bus,
  theta_init = c(cost = -0.5, RC = -5.0),
  beta       = 0.9,
  id_var     = "id",
  algorithm  = "nfxp",
  breaks     = list(miles = 10L),   # discretise mileage into 10 quantile bins
  lower      = c(-Inf, -Inf),
  upper      = c(0, 0)
)

summary(fit)
#> Dynamic Discrete Choice Model
#> Algorithm : NFXP  |  Horizon: infinite  |  Beta: 0.9000
#> States: 10  |  N obs: 8169  |  Converged: TRUE
#>
#>        Estimate Std. Error z value Pr(>|z|)
#> cost  -0.07896    0.00821  -9.617   <2e-16 ***
#> RC    -9.21053    0.41302 -22.300   <2e-16 ***
```

------------------------------------------------------------------------

## Algorithms

### NFXP — Nested Fixed Point

Solves the Bellman equation to convergence *inside* each likelihood
evaluation. Exact but computationally expensive for large state spaces.

``` math
V(x) = \log \sum_{a} \exp\!\bigl[u(x, a;\,\theta) + \beta \sum_{x'} P(x'|x,a)\,V(x')\bigr]
```

### CCP / NPL — Conditional Choice Probabilities

Substitutes empirically-estimated choice probabilities into a linear
system to recover the value function without solving the Bellman
equation. The Nested Pseudo-Likelihood (NPL) iteration refines the CCP
estimates:

``` math
\tilde{V}(x; \hat{P}) = \bigl(I - \beta \hat{P}_0\bigr)^{-1}\bigl[u_0 + \beta \hat{P}_0 e_{\max}(\hat{P})\bigr]
```

Use `algorithm = "ccp"` with `npl_iter` to control the number of
refinement passes.

### Automatic dispatch

The default `algorithm = "auto"` compares the number of states against
`ccp_threshold` (default 500) and selects the faster method
automatically.

### MPEC — Mathematical Programming with Equilibrium Constraints

MPEC (Su & Judd 2012) treats the value function $`V`$ as a joint
decision variable alongside $`\theta`$ and enforces the Bellman equation
as an equality constraint, solving a single constrained programme:

``` math
\max_{\theta,\, V}\; \sum_{i,t} \ell_{it}(\theta, V) \qquad \text{s.t.}\quad V(s) = \log\sum_a \exp\!\bigl[u_a(s;\theta) + \beta\sum_{s'} P_a(s,s')\,V(s')\bigr] + \gamma \quad \forall s
```

The outer solver is NLOPT’s SLSQP algorithm (`nloptr`). Unlike NFXP, the
Bellman equation is never solved to convergence during optimisation —
convergence responsibility is delegated entirely to the outer solver.
The estimator is asymptotically equivalent to NFXP.

``` r
fit_mpec <- ddcm(
  ...,
  algorithm = "mpec",
  mpec_iter = 2000L,  # max SLSQP iterations (default)
  mpec_tol  = 1e-6    # SLSQP convergence tolerance (default)
)
```

MPEC is **never auto-selected** — it must be requested explicitly with
`algorithm = "mpec"`. It is available for infinite-horizon problems
only. The `nloptr` package must be installed
(`install.packages("nloptr")`).

------------------------------------------------------------------------

### SMM — Simulated Method of Moments

SMM (McFadden 1989, Pakes & Pollard 1989) is a **likelihood-free**
estimator that minimises the weighted distance between empirical and
simulated joint (state, action) frequencies:

``` math
\hat\theta_{\text{SMM}} = \arg\min_\theta\; [\,m(\theta) - \hat{m}\,]^\top W\, [\,m(\theta) - \hat{m}\,]
```

At each candidate $`\theta`$, the Bellman equation is solved once and
$`R`$ agent paths are forward-simulated to compute $`m(\theta)`$.

``` r
# First-step SMM (identity weight matrix)
fit_smm <- ddcm(
  ...,
  algorithm = "smm",
  n_sim_smm = 200L,     # agents simulated per evaluation (default)
  smm_seed  = 42L       # random seed (default)
)

# Two-step efficient SMM via the low-level pipeline
# (here dt_state already contains `state_id` and `choice`, and P is the
# matching transition object)
W <- optimal_weight(dt_state, P, state_var = "state_id", action_var = "choice")
fit_smm2 <- smm_solve(
  dt_state, P, util_fn,
  theta_init    = coef(fit_smm),
  beta          = 0.9,
  action_var    = "choice",
  weight_matrix = W
)
```

SMM is available for **infinite-horizon** problems only;
[`logLik()`](https://rdrr.io/r/stats/logLik.html) signals an informative
error (there is no likelihood).

The solver **automatically scales** `n_sim_smm` to ensure ≥ 200 expected
draws per (state, action) cell and sets `ndeps = 0.01` for L-BFGS-B
finite differences, since the SMM objective is piecewise-constant in θ
(fixed seed) and requires a sufficiently large step to resolve the
gradient direction.

------------------------------------------------------------------------

### GMM — Generalised Method of Moments

GMM uses the same objective as SMM but computes the model moments
**analytically** from the ergodic (stationary) distribution induced by
the policy $`P(a \mid s; \theta)`$ — no forward simulation is required:

``` math
m(\theta) = \pi(\theta) \odot P(a \mid s; \theta), \quad \pi(\theta) Q_\pi(\theta) = \pi(\theta)
```

This makes GMM deterministic and faster than SMM. Standard errors are
available via the delta-method sandwich formula in
[`vcov()`](https://rdrr.io/r/stats/vcov.html).

``` r
fit_gmm <- ddcm(
  ...,
  algorithm = "gmm"
)
se_gmm <- sqrt(diag(vcov(fit_gmm)))   # delta-method standard errors
```

------------------------------------------------------------------------

### Generalised error distributions

The package now supports non-logit private-information shocks through
the `error_dist` argument in
[`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md),
[`nfxp_solve()`](https://zvez-t.github.io/ddcm/reference/nfxp_solve.md),
[`bellman_operator()`](https://zvez-t.github.io/ddcm/reference/bellman_operator.md),
and related low-level helpers.

``` r
# Default logit / EV1
fit_ev1 <- ddcm(..., algorithm = "nfxp", error_dist = "ev1")

# Probit-style Normal errors (Monte Carlo Emax / CCP)
fit_norm <- ddcm(..., algorithm = "nfxp", error_dist = "normal")

# Parameterised GEV / nested-logit style errors
ed_gev <- make_error_dist("gev", lambda = 0.7)
fit_gev <- ddcm(..., algorithm = "nfxp", error_dist = ed_gev)

# Custom Emax / CCP pair
ed_custom <- make_error_dist("custom", emax_fn = my_emax, ccp_fn = my_ccp)
fit_custom <- ddcm(..., algorithm = "nfxp", error_dist = ed_custom)
```

Notes:

- `algorithm = "ccp"` is **EV1-only**; Hotz-Miller inversion does not
  extend directly to the non-EV1 paths implemented here.
- Non-EV1 Bellman paths automatically use the pure-R backend when the
  compiled C++ path is EV1-specific.
- Use [`emax_fn()`](https://zvez-t.github.io/ddcm/reference/emax_fn.md)
  and [`ccp_fn()`](https://zvez-t.github.io/ddcm/reference/ccp_fn.md)
  directly when you need the distribution logic outside a full
  estimation call.

------------------------------------------------------------------------

### Non-separable / correlated errors and MSL

The package also supports a non-separable utility path for models where
the shock enters utility directly or follows correlated, serially
dependent, or latent-type processes. The corresponding estimator is
Maximum Simulated Likelihood via `algorithm = "msl"`.

``` r
nonsep_util <- function(theta, S, K, shocks = NULL) {
  base <- cbind(theta["cost"] * seq_len(S), rep(theta["cost"] + theta["RC"], S))
  if (is.null(shocks)) return(base)

  R <- nrow(shocks)
  out <- array(rep(base, R), dim = c(S, K, R))
  for (r in seq_len(R)) {
    out[, , r] <- out[, , r] + matrix(shocks[r, ], nrow = S, ncol = K, byrow = TRUE)
  }
  out
}

shock_process <- list(
  type  = "correlated",
  dist  = "normal",
  sigma = 0.6,
  corr  = matrix(c(1, 0.7, 0.7, 1), 2, 2),
  seed  = 99L
)

fit_msl <- ddcm(
  formula       = choice ~ state_id | t,
  data          = dt_state,
  util_fn       = nonsep_util,
  theta_init    = c(cost = -0.1, RC = -1.0),
  beta          = 0.9,
  id_var        = "id",
  algorithm     = "msl",
  error_sep     = FALSE,
  n_sim_draws   = 64L,
  shock_process = shock_process
)
```

Use this path when additive-separable logit/probit-style shocks are too
restrictive. Supported shock generators include
[`draw_shocks()`](https://zvez-t.github.io/ddcm/reference/draw_shocks.md)
with `type = "iid"`, `"correlated"`, `"ar1"`, and `"latent_types"`.

------------------------------------------------------------------------

### Structural synthetic-data laboratory

The package includes a first-class DGP layer for Monte Carlo estimator
comparisons, power studies, and controlled misspecification experiments.

``` r
# Declare a structural DGP
dgp <- new_dgp(
  util_fn     = util_bus,
  theta       = c(cost = -0.08, RC = -9.0),
  transitions = P,
  beta        = 0.9,
  error_dist  = "ev1"
)

# Solve once, then generate synthetic panels
dgp <- solve_dgp(dgp)
syn <- simulate_dgp(dgp, n_agents = 300L, n_periods = 60L, burn_in = 50L)

# Inject controlled assumption violations
dgp_noisy <- perturb_dgp(dgp, measurement_error = 0.15)

# Repeated generate-and-estimate experiment
mc <- monte_carlo_study(
  dgp,
  n_reps = 20L,
  estimators = list(
    nfxp = list(algorithm = "nfxp"),
    ccp  = list(algorithm = "ccp")
  ),
  n_agents = 200L,
  n_periods = 50L,
  burn_in = 50L
)
```

This layer is useful when you want to benchmark estimators under a known
truth, study small-sample bias, or trace the impact of measurement
error, missing data, or other controlled perturbations. The vignette now
also includes a non-separable-error example where misspecified separable
NFXP fails while MSL tracks the true DGP.

------------------------------------------------------------------------

### Latent-state HMM filtering

When the econometrician observes a noisy proxy for the payoff-relevant
state rather than the state itself, `ddcm` can estimate the structural
model with an exact discrete-state HMM likelihood.

``` r
# Row-stochastic emission matrix: rows = true state, cols = observed state
B <- matrix(
  c(0.90, 0.10, 0.00,
    0.10, 0.80, 0.10,
    0.00, 0.10, 0.90),
  nrow = 3, byrow = TRUE
)

obs_model <- new_hmm_obs("matrix", emission = B)

fit_hmm <- ddcm_hmm(
  formula    = choice ~ state_id | t,
  data       = dt_state,
  util_fn    = util_bus,
  theta_init = c(cost = -0.1, RC = -1.0),
  beta       = 0.9,
  id_var     = "id",
  obs_model  = obs_model
)

flt <- hmm_filter(fit_hmm, id = unique(dt_state$id)[1])
sms <- hmm_smoother(fit_hmm, id = unique(dt_state$id)[1])
vit <- hmm_viterbi(fit_hmm, id = unique(dt_state$id)[1])
```

This path is useful for hidden productivity states, latent consumer
types, or classical measurement error in observed state variables. See
the dedicated hidden-state vignette below.

------------------------------------------------------------------------

### Jointly estimated transition parameters

When the transition probabilities P(s′\|s,a) are themselves
parameterised by a vector γ, `ddcm` can estimate θ and γ jointly in a
single NFXP pass.

``` r
# Ordered-logit transition model (built-in):  K*(S-1) cut-point parameters
tm <- new_transition_model(type = "ordered_logit")

S <- length(unique(dt$state_id))
K <- length(unique(dt$choice))

fit_joint <- ddcm(
  formula          = choice ~ state_id | t,
  data             = dt,
  util_fn          = util_fn,
  theta_init       = c(cost = -0.2, RC = -2.0),
  beta             = 0.9,
  id_var           = "id",
  transition_model = tm,
  gamma_init       = rep(0, gamma_dim(tm, S = S, K = K))
)

coef(fit_joint, which = "theta")   # structural parameters
coef(fit_joint, which = "gamma")   # transition cut-points
vcov(fit_joint)                    # joint (p_θ + p_γ) × (p_θ + p_γ) Hessian-based vcov
```

Custom transition families — multinomial logit, proportional-hazard, or
any other smooth P(s′\|s,a;γ) — can be passed via `type = "custom"` and
a user-supplied `transition_fn`. See
[`vignette("joint-estimation")`](https://zvez-t.github.io/ddcm/articles/joint-estimation.md)
for a complete worked example.

------------------------------------------------------------------------

### Finite-mixture estimation

When the population contains **K unobserved agent types**, each with
distinct utility parameters θ_k and mixing weight π_k,
[`ddcm_mixture()`](https://zvez-t.github.io/ddcm/reference/ddcm_mixture.md)
estimates the full mixture model. Two optimisation strategies are
available:

- **MLE-NFXP** (`method = "mle"`) — flat parameter vector optimised with
  `nlminb`; numerically equivalent to NFXP on the mixture likelihood.
- **EM-NFXP** (`method = "em"`) — alternates a closed-form E-step
  (posterior type weights) with per-type NFXP M-steps; guarantees a
  non-decreasing log-likelihood path.

``` r
# Declare a mixture DGP and simulate
dgp_mix <- new_mixture_dgp(
  dgps    = list(solve_dgp(dgp_type1), solve_dgp(dgp_type2)),
  weights = c(0.6, 0.4)
)
syn <- simulate_dgp(dgp_mix, n_agents = 500L, n_periods = 60L)

# Fit with EM-NFXP
fit_mix <- ddcm_mixture(
  formula    = choice ~ state_id | t,
  data       = syn,
  util_fn    = util_bus,
  n_types    = 2L,
  method     = "em",
  beta       = 0.9,
  id_var     = "id",
  theta_init = list(c(cost = -0.1, RC = -2), c(cost = -0.1, RC = -6))
)

summary(fit_mix)         # per-type coefficients + SEs
coef(fit_mix, which = "weights")  # estimated mixing weights
predict(fit_mix, type = "posterior")  # posterior type probabilities
```

BIC-based model selection over the number of types:

``` r
sel <- select_n_types(fit_mix, K_max = 4L)
sel  # prints selected K and BIC table
```

A fitted mixture can be converted back to a solved DGP for
re-simulation:

``` r
mix_dgp <- as_dgp(fit_mix)
syn2 <- simulate_dgp(mix_dgp, n_agents = 300L, n_periods = 50L)
```

See
[`vignette("finite-mixture")`](https://zvez-t.github.io/ddcm/articles/finite-mixture.md)
for a complete worked example.

------------------------------------------------------------------------

### Approximate value function iteration

For state spaces where exact Bellman iteration is infeasible
($`|S| \gg 10{,}000`$), `ddcm` supports approximate dynamic programming.
The Bellman operator is evaluated at $`M`$ sample points and a function
approximator is fitted to the resulting $`(s_j, \mathcal{T}(V)(s_j))`$
pairs; all other states are covered by interpolation or extrapolation.

Supported approximators:

| Method | Package | Description |
|----|----|----|
| `"linear"` | `base` | Multilinear interpolation (1-D) / nearest-neighbour; always available |
| `"gam"` | `mgcv` | Generalised additive model with automatic smooth terms |
| `"gp"` | `DiceKriging` | Gaussian process / kriging |
| `"nn"` | `torch` | Feedforward neural network (Adam, configurable hidden layers) |

``` r
# Declare a function approximator (here: GAM with 500 sample states)
approx <- make_vf_approximator(
  method         = "gam",
  state_features = state_features_df,
  n_grid         = 500L
)

# Run approximate VFI
result <- approx_bellman_iterate(
  util           = util_fn,
  P              = P,
  beta           = 0.9,
  approx_vf      = approx,
  state_features = state_features_df,
  theta          = c(cost = -0.08, RC = -9.0)
)
result$V          # fitted value function over all states
result$ccp        # conditional choice probabilities
result$approximator  # fitted approximator object for out-of-sample prediction

# Or activate via the main ddcm() interface
fit_approx <- ddcm(
  ...,
  algorithm  = "nfxp",
  approx_vf  = list(method = "gam", n_grid = 500L, tol = 1e-4)
)
```

`mgcv`, `DiceKriging`, and `torch` are listed under `Suggests:` and each
path is guarded with
[`requireNamespace()`](https://rdrr.io/r/base/ns-load.html) so the base
package installs without them.

See
[`vignette("approx-vf")`](https://zvez-t.github.io/ddcm/articles/approx-vf.md)
for timing comparisons and accuracy plots.

------------------------------------------------------------------------

### Full Bayesian estimation

[`ddcm_bayes()`](https://zvez-t.github.io/ddcm/reference/ddcm_bayes.md)
provides full posterior inference over structural parameters via the IJC
sampler:

- **IJC** (`method = "ijc"`) — Imai–Jain–Ching (2009)
  Metropolis-within-Gibbs chain that interleaves Bellman solves with
  Metropolis–Hastings draws. Works with any callable `util_fn`.

The sampler runs a **warm-start NFXP** before sampling to initialise the
chain at the MLE, then reports posterior credible intervals and MCMC
diagnostics.

``` r
# IJC sampler — works with any callable util_fn
fit_ijc <- ddcm_bayes(
  dt         = bus_dt,
  P          = P_est,
  util_fn    = util_bus,             # ordinary function(theta, S, K)
  beta       = 0.9,
  method     = "ijc",
  prior      = list(make_prior("cost", "normal", mean = 0,  sd = 1),
                    make_prior("RC",   "normal", mean = -9, sd = 3)),
  theta_init = c(cost = -0.05, RC = -9.0),
  action_var = "decision",
  n_iter     = 500L,
  n_warmup   = 200L,
  n_chains   = 2L,
  seed       = 42L
)
summary(fit_ijc)      # posterior mean, SD, credible intervals, Rhat
plot(fit_ijc)         # trace + density panels (via bayesplot when available)

# Convert posterior mean to a standard ddcm object for downstream methods
fit_mean <- as.ddcm(fit_ijc)
predict(fit_mean)
```

Prior families: `"normal"`, `"student_t"`, `"cauchy"`, `"uniform"` via
`make_prior(param, dist, ...)`. The base package installs without any
MCMC-specific optional dependencies.

See
[`vignette("bayesian")`](https://zvez-t.github.io/ddcm/articles/bayesian.md)
for prior specification, convergence diagnostics, and posterior
predictive checks.

------------------------------------------------------------------------

### SBI — Simulation-Based Inference / Neural Posterior Estimation

SBI (Cranmer, Brehmer & Louppe 2020) replaces MCMC with a **neural
posterior approximation** trained offline. A network
$`q_\phi(\theta \mid T(\mathbf{x}))`$ is fitted to simulated
$`(\theta, T(\mathbf{x}))`$ pairs; at inference time the posterior is
evaluated with a single forward pass — milliseconds per dataset.

``` r
# Define a prior over structural parameters
prior <- list(
  make_prior("cost", "normal", mean = 0,  sd = 1),
  make_prior("RC",   "normal", mean = -9, sd = 3)
)

# (Optional) inspect the default summary statistics
T_obs <- compute_summary_stats(obs_data, n_states = 10L)

# Train the neural posterior estimator (requires torch)
fit_sbi <- ddcm_sbi(
  dgp           = dgp,          # solved ddcm_dgp object
  prior         = prior,
  n_simulations = 500L,         # forward simulations for training
  n_agents      = 200L,
  n_periods     = 60L,
  burn_in       = 30L,
  flow_spec     = list(
    type     = "gaussian",  # or "coupling" for more expressive posteriors
    h_dim    = 64L,
    n_hidden = 2L,
    n_epochs = 100L
  ),
  seed = 42L
)

# Amortised inference: posterior draws for any new dataset in < 1 ms
draws <- sbi_predict(fit_sbi, obs_data, n_samples = 2000L, seed = 99L)
print(draws)           # posterior mean, SD, and 5/50/95 percentiles
plot(fit_sbi, obs_data, true_theta = dgp$theta)  # density panels
```

Two network architectures are available via `flow_spec$type`:

| Type | Architecture | Best for |
|----|----|----|
| `"gaussian"` | Conditional diagonal-Gaussian MLP | Fast; unimodal posteriors |
| `"coupling"` | RealNVP affine coupling flow | Multimodal or skewed posteriors |

[`ddcm_sbi()`](https://zvez-t.github.io/ddcm/reference/ddcm_sbi.md)
requires `torch` (`install.packages("torch"); torch::install_torch()`).

See [`vignette("sbi")`](https://zvez-t.github.io/ddcm/articles/sbi.md)
for a full walkthrough including amortised multi-dataset inference and a
comparison with the MCMC-based
[`ddcm_bayes()`](https://zvez-t.github.io/ddcm/reference/ddcm_bayes.md).

------------------------------------------------------------------------

## Computation Engine

All solvers expose two additional arguments that control the underlying
computation:

| Argument | Values | Default | Effect |
|----|----|----|----|
| `engine` | `"auto"` / `"cpp"` / `"r"` | `"auto"` | Select C++ or pure-R backend |
| `inner_algo` | see table below | `"auto"` | Bellman fixed-point acceleration strategy |

### `engine`

- **`"auto"`** — uses C++ when the package was compiled with Rcpp;
  silently falls back to pure R otherwise. *(Recommended default.)*
- **`"cpp"`** — requires C++ engine; prints a message and falls back to
  R if unavailable.
- **`"r"`** — always uses the pure-R implementation, regardless of
  whether C++ is compiled.

``` r
fit_cpp  <- ddcm(..., engine = "cpp")   # C++ inner loop + C++ log-likelihood
fit_r    <- ddcm(..., engine = "r")     # pure-R throughout
fit_auto <- ddcm(..., engine = "auto") # default — C++ if available
```

### `inner_algo` — 12 Bellman solvers

The `inner_algo` argument selects the fixed-point acceleration strategy
used inside every NFXP outer-loop evaluation. All 12 choices are
available with both `engine = "cpp"` and `engine = "r"`.

| `inner_algo` | Strategy | Best for |
|----|----|----|
| `"auto"` | Selects Howard / SQUAREM / Anderson by state-space size | Default; recommended |
| `"vfi"` | Standard contraction-mapping iteration | Reference baseline, $`S \le 20`$ |
| `"howard"` | Howard’s policy iteration (exact linear solve) | $`S \le 200`$, superlinear convergence |
| `"aitken"` | Aitken $`\Delta^2`$ component-wise extrapolation | High $`\beta`$, uniform convergence |
| `"steffensen"` | Steffensen residual extrapolation | High $`\beta`$, heterogeneous convergence |
| `"squarem"` | SQUAREM squared-iterative scheme (Varadhan & Roland 2008) | $`50 < S \le 500`$, robust |
| `"anderson"` | Anderson mixing / quasi-Newton window (Anderson 1965) | $`S > 500`$, smooth $`V^*`$ |
| `"epsilon"` | Wynn epsilon / Shanks transformation | Single dominant eigenmode |
| `"newton_mpi"` | Modified Policy Iteration (Puterman & Shin 1978) | Any $`S`$, high $`\beta`$ |
| `"sor"` | Successive over-relaxation Gauss-Seidel | Sparse triangular transitions |
| `"randomized"` | Randomised asynchronous partial sweeps | Very large $`S`$, warm starts |
| `"multigrid"` | Two-level coarse-to-fine warm start | Large $`S`$, smooth $`V^*`$ |
| `"concave_monotone"` | Monotone argmax bounding | Large $`K`$, monotone policy problems |

Algorithm-specific parameters are passed directly to the solver:

``` r
# Anderson mixing with window m = 10
ddcm(..., inner_algo = "anderson",       m         = 10L)

# Modified Policy Iteration with 30 evaluation steps
ddcm(..., inner_algo = "newton_mpi",     k_eval    = 30L)

# Successive over-relaxation with omega = 1.6
ddcm(..., inner_algo = "sor",            omega     = 1.6)

# Randomised async VFI covering 40 % of states per sweep
ddcm(..., inner_algo = "randomized",     frac      = 0.4, seed = 123L)

# Two-level multigrid with 25 coarse groups
ddcm(..., inner_algo = "multigrid",      n_coarse  = 25L)
```

For full mathematical derivations, convergence theory, and selection
guidance see:

``` r
vignette("bellman-solvers", package = "ddcm")
```

Check at runtime whether the C++ engine is active:

``` r
ddcm:::.ddcm_rcpp_loaded()  # TRUE if compiled with Rcpp
```

------------------------------------------------------------------------

## Post-estimation

``` r
# Coefficient vector
coef(fit)

# Log-likelihood
logLik(fit)

# Variance-covariance matrix and standard errors
vcov(fit)

# Number of observations
nobs(fit)

# Generalised residuals (response or pearson)
residuals(fit, type = "pearson")

# Choice probabilities on training data
head(predict(fit))

# Out-of-sample prediction on new data
predict(fit, newdata = dt_new)

# Forward-simulate 50 agents for 120 periods
sim <- simulate(fit, nsim = 50, n_periods = 120)
plot(sim)

# Extract value and policy functions
value_function(fit)                          # ex-ante V(s)
value_function(fit, which = "conditional")   # V_k(s) matrix
policy_function(fit)                         # CCP matrix
policy_function(fit, type = "deterministic") # argmax action per state

# Diagnostic plots
plot(fit, type = "value")       # ex-ante value function across states
plot(fit, type = "policy")      # CCP heatmap
plot(fit, type = "transitions") # transition matrix for action 1

# Re-estimate with modified settings (warm-started)
fit2 <- update(fit, beta = 0.95, algorithm = "ccp")
```

------------------------------------------------------------------------

## Formula syntax

    choice ~ sv1 + sv2 | time_var
      │        │           └─ optional: panel time index for transition estimation
      │        └─ state variables (continuous or pre-discretised)
      └─ discrete choice column (0 / 1 / ... / K-1)

Continuous state variables are discretised on-the-fly via `breaks`:

``` r
breaks = list(
  miles = 10L,                        # 10 quantile bins
  income = c(0, 20e3, 50e3, Inf)      # explicit cutpoints
)
```

------------------------------------------------------------------------

## Utility specification

The `util_fn` argument accepts three interchangeable forms. All are
normalised internally by
[`make_util_fn()`](https://zvez-t.github.io/ddcm/reference/make_util_fn.md)
into a standard `function(theta, S, K) -> S×K matrix` where rows are
states and columns are actions.

### Function closure (most flexible)

Return an `S × K` matrix directly. Full control over the functional
form.

``` r
util_bus <- function(theta, S, K) {
  miles <- seq_len(S)
  matrix(
    c(theta[1] * miles,          # action 0: keep — cost scales with mileage
      theta[1] * 1 + theta[2]),  # action 1: replace — odometer resets to 1
    nrow = S, ncol = K
  )
}
ddcm(..., util_fn = util_bus, theta_init = c(cost = -0.1, RC = -2.0))
```

### Per-action formula list

A named list of one-sided formulas, one per action. Terms become columns
of a design matrix evaluated on the state-feature table; `theta_init`
names must match the resulting column names.

``` r
util_fn <- list(
  maintain = ~ 0 + miles_bin,
  replace  = ~ 1
)
ddcm(..., util_fn = util_fn, theta_init = c(miles_bin = -0.1, intercept = -2.0))
```

### Single formula

A single formula with interaction terms encoding both action identity
and state. The formula is evaluated on an expanded state-action table
containing the state features plus one 0/1 indicator column per action
level.

``` r
util_fn <- ~ miles_bin:maintain + replace
ddcm(..., util_fn = util_fn, theta_init = c("miles_bin:maintain" = -0.1, replace = -2.0))
```

All three styles produce numerically identical estimates when the same
model is specified. `theta_init` is validated against the inferred
parameter names at construction time.

------------------------------------------------------------------------

## Low-level API

The top-level
[`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md) wrapper is
the easiest entry point, but the package also exports lower-level
building blocks when you want to control the pipeline more directly:

``` r
# state-space construction and preprocessing
dt_disc     <- discretize(dt, cols = "miles", breaks = list(miles = 10L))
dt_balanced <- impute_panel(dt_disc, id_var = "id", time_var = "t")
ss          <- build_state_space(dt_balanced, state_vars = c("miles_bin"))

# empirical transitions
P <- estimate_transitions(ss$data, action_var = "choice", id_var = "id", time_var = "t")

# optional non-EV1 shock specification
ed <- make_error_dist("normal", sigma = 1, R = 1000L, seed = 42L)

# standalone estimators
fit_nfxp <- nfxp_solve(ss$data, P, util_fn, theta_init, beta = 0.9,
                       action_var = "choice", error_dist = ed)
fit_ccp  <- ccp_solve(ss$data, P, util_fn, theta_init, beta = 0.9, action_var = "choice")
fit_mpec <- mpec_solve(ss$data, P, util_fn, theta_init, beta = 0.9, action_var = "choice")
fit_smm  <- smm_solve(ss$data, P, util_fn, theta_init, beta = 0.9, action_var = "choice")
fit_gmm  <- gmm_solve(ss$data, P, util_fn, theta_init, beta = 0.9, action_var = "choice")
fit_msl  <- ddcm(choice ~ state_id | t, ss$data, util_fn, theta_init, beta = 0.9,
                 id_var = "id", algorithm = "msl", error_sep = FALSE,
                 shock_process = list(type = "iid", dist = "normal"))

# SMM helpers
m_hat <- compute_moments(ss$data, P, state_var = "state_id", action_var = "choice")
W_opt <- optimal_weight(ss$data, P, state_var = "state_id", action_var = "choice")

# distribution helpers
emax <- emax_fn(matrix(c(0, 1, 0.5, -0.5), nrow = 2), error_dist = ed)
ccp  <- ccp_fn(matrix(c(0, 1, 0.5, -0.5), nrow = 2), error_dist = ed)

# non-separable helpers
eps_draws <- draw_shocks(128L, n_actions = 2L, process = "correlated",
                         corr = matrix(c(1, 0.5, 0.5, 1), 2, 2))
sim_ns <- simulate_path_nonsep(P, nonsep_util, theta_init, beta = 0.9,
                               V = rep(0, attr(P, "n_states")), nsim = 50L,
                               n_periods = 20L,
                               shock_process = list(type = "iid", dist = "normal"))

# structural DGP helpers
dgp <- new_dgp(util_fn, theta_init, P, beta = 0.9, error_dist = ed)
dgp <- solve_dgp(dgp)
syn <- simulate_dgp(dgp, n_agents = 200L, n_periods = 60L)
mc  <- monte_carlo_study(dgp, estimators = list(nfxp = list(algorithm = "nfxp")))

# approximate VF helpers
approx <- make_vf_approximator(method = "gam", state_features = sf_df, n_grid = 500L)
res    <- approx_bellman_iterate(util = util_fn, P = P, beta = 0.9,
                                  approx_vf = approx, state_features = sf_df,
                                  theta = theta_init)
pred_v <- predict_vf(res$approximator, newdata = sf_df)

# Bayesian helpers
fit_bayes <- ddcm_bayes(dt = dt, P = P, util_fn = util_fn, beta = 0.9,
                         method = "ijc", theta_init = c(cost = -0.1, RC = -2),
                         action_var = "choice", n_iter = 500L, n_chains = 2L)
prior_spec <- make_prior("cost", "normal", mean = 0, sd = 1)
fit_mean   <- as.ddcm(fit_bayes)   # posterior-mean ddcm object

# SBI helpers (requires torch)
T_obs    <- compute_summary_stats(dt, n_states = 10L)
fit_sbi  <- ddcm_sbi(dgp = dgp, prior = list(make_prior("cost", "normal", mean = 0, sd = 1),
                                               make_prior("RC",   "normal", mean = -9, sd = 3)),
                       n_simulations = 500L, n_agents = 200L, n_periods = 60L,
                       burn_in = 30L, seed = 42L)
draws    <- sbi_predict(fit_sbi, dt, n_samples = 2000L, seed = 99L)
sim_data <- sbi_simulate(dgp = dgp, prior = list(...), n_simulations = 200L, seed = 1L)
```

------------------------------------------------------------------------

## Package structure

    src/
    ├── bellman.cpp     # 12 C++ inner-loop solvers (VFI, Howard, Aitken, Steffensen,
    │                   # SQUAREM, Anderson, epsilon, Newton-MPI, SOR, randomised,
    │                   # multigrid, concave-monotone) + prebuilt-transition cache
    ├── loglik.cpp      # C++ vectorised log-likelihood
    ├── emax.cpp        # Standalone Emax functions (EV1 and normal errors)
    ├── mpec.cpp        # MPEC C++ hot-path: Bellman residual + analytical V gradient
    ├── hmm_filter.cpp  # HMM forward / backward / smoothing / Viterbi kernels
    └── RcppExports.cpp # Auto-generated Rcpp registration (do not edit)
    R/
    ├── ddcm.R          # Main entry point — ddcm() and formula parser
    ├── dispatch.R      # Algorithm selection and finite/infinite-horizon solvers
    ├── solver_nfxp.R   # NFXP: contraction mapping + MLE
    ├── solver_ccp.R    # CCP/NPL: Hotz-Miller + pseudo-likelihood
    ├── solver_mpec.R   # MPEC: Su & Judd (2012) constrained MLE via nloptr SLSQP
    ├── solver_smm.R    # SMM/GMM: likelihood-free estimators;
    │                   #   smm_solve() — forward simulation + L-BFGS-B (auto-scales n_sim,
    │                   #     ndeps=0.01 for piecewise-constant objective);
    │                   #   gmm_solve() — analytic ergodic moments, support-restricted W;
    │                   #   compute_moments(), hac_weight(), optimal_weight()
    ├── solver_bellman.R# 12 pure-R inner-loop algorithms; bellman_operator() dispatch;
    │                   # engine resolution; bellman_finite(); emax_logsum()
    ├── simulator.R     # Non-separable shock generators and panel simulation:
    │                   # draw_shocks(), simulate_path_nonsep()
    ├── hmm.R           # Latent-state HMM helpers: new_hmm_obs(), ddcm_hmm(),
    │                   # hmm_filter(), hmm_smoother(), hmm_viterbi(), hmm_loglik()
    ├── transition_model.R # Joint-transition helpers: new_transition_model(),
    │                   # build_P_from_gamma(), gamma_dim(), gamma_names_default(),
    │                   # precompute_mnl_features(), and transition log-likelihood tools
    ├── mixture.R           # Finite-mixture estimation: ddcm_mixture() (MLE-NFXP + EM-NFXP),
    │                   # new_mixture_dgp(), indiv_loglik(), em_mixture_loop(),
    │                   # select_n_types() (BIC type-count selection)
    ├── methods_mixture.R   # S3 methods for "ddcm_mixture": print, summary, coef (which=, type=),
    │                   # logLik, vcov, predict (posterior/prob), nobs, as_dgp,
    │                   # print.ddcm_type_selection
    ├── approx_vf.R     # approx_bellman_iterate(), make_vf_approximator(), predict_vf(),
    │                   # check_approx_vf(); four backends: linear, GAM (mgcv),
    │                   # GP (DiceKriging), neural-network (torch)
    ├── bayes.R         # ddcm_bayes(): IJC sampler; make_prior(); as.ddcm.ddcm_bayes();
    │                   # warm-start NFXP initialisation
    ├── methods_bayes.R # S3 methods for "ddcm_bayes": print, summary, plot
    │                   # (trace + density via bayesplot, base-R fallback)
    ├── sbi.R           # Simulation-based inference: ddcm_sbi() (train), sbi_simulate()
    │                   # (generate training pairs), sbi_predict() (posterior draws);
    │                   # two flow architectures: conditional Gaussian and RealNVP
    │                   # affine-coupling; requires torch
    ├── summary_stats.R # compute_summary_stats(): action frequencies, state occupancies,
    │                   # transition moments — fixed-length feature vector for SBI
    ├── methods_sbi.R   # S3 methods for "ddcm_sbi": print, summary, coef, vcov, plot;
    │                   # print for "ddcm_sbi_simdata" and "ddcm_sbi_samples"
    ├── state_space.R   # build_state_space(), discretize(), impute_panel()
    ├── transitions.R   # estimate_transitions() → sparse dgCMatrix list
    ├── methods.R       # S3: print, summary, coef, logLik, predict, simulate,
    │                   #     vcov, nobs, residuals, plot, and ddcm_sim methods
    ├── domain.R        # value_function(), policy_function(), update()
    ├── em_types.R      # Finite-mixture EM helper: em_iterate() and ddcm_em_types methods
    ├── utils.R         # Input validation helpers
    ├── utility.R       # Utility specification: check_util_spec(), make_util_fn();
    │                   # converts function / formula / named-list specs to a standard
    │                   # function(theta, S, K) → S×K matrix
    ├── errors.R        # Generalised error distributions: make_error_dist(),
    │                   # emax_fn(), ccp_fn(), and distribution-specific helpers
    ├── dgp.R           # Structural synthetic-data lab: new_dgp(), solve_dgp(),
    │                   # simulate_dgp(), perturb_dgp(), monte_carlo_study(), as_dgp()
    ├── globals.R       # utils::globalVariables() for data.table CMD check
    ├── RcppExports.R   # Auto-generated R wrappers for C++ functions (do not edit)
    └── zzz.R           # Engine detection (.ddcm_rcpp_loaded()) and .onAttach()

------------------------------------------------------------------------

## Vignettes

**Bus engine replacement** — full Rust (1987) replication: data
preparation, utility specification (all three styles: function, formula
list, single formula), NFXP, CCP, **MPEC** (Su & Judd 2012),
finite-horizon estimation, computation engine section, post-estimation
comparisons, and **SMM/GMM** likelihood-free estimators
(`compute_moments`, one-step SMM, two-step efficient SMM, GMM,
[`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md) integration,
delta-method [`vcov()`](https://rdrr.io/r/stats/vcov.html)).

``` r
vignette("bus-replacement", package = "ddcm")
```

**Bellman solvers** — mathematical foundations, convergence theory,
paper citations, and selection guidance for all 12 inner-loop
algorithms.

``` r
vignette("bellman-solvers", package = "ddcm")
```

**Error distributions** — dedicated guide to `error_dist`, including
EV1, Normal (probit), GEV / nested-logit, custom Emax/CCP closures, and
the non-separable / correlated-shock path.

``` r
vignette("error-distributions", package = "ddcm")
```

**Synthetic-data lab** — structural DGP declaration, Bellman solution,
synthetic panel generation, perturbation design, Monte Carlo estimator
comparison workflows, and a non-separable-error example where standard
separable estimation fails but MSL succeeds.

``` r
vignette("synthetic-data-lab", package = "ddcm")
```

**Hidden state / HMM filtering** — partially observed-state DDC
estimation via
[`ddcm_hmm()`](https://zvez-t.github.io/ddcm/reference/ddcm_hmm.md),
emission-model specification with
[`new_hmm_obs()`](https://zvez-t.github.io/ddcm/reference/new_hmm_obs.md),
exact forward filtering, backward smoothing, Viterbi decoding, and
belief-weighted prediction.

``` r
vignette("hidden-state", package = "ddcm")
```

**Joint estimation of utility and transitions** — parametric
`P(s'|s,a;gamma)` models via
[`new_transition_model()`](https://zvez-t.github.io/ddcm/reference/new_transition_model.md),
two-step vs joint NFXP comparison, coefficient extraction with
`coef(which = "gamma")`, and full joint
[`vcov()`](https://rdrr.io/r/stats/vcov.html) /
[`logLik()`](https://rdrr.io/r/stats/logLik.html) reporting.

``` r
vignette("joint-estimation", package = "ddcm")
```

**Finite-mixture estimation** — K-type heterogeneous agents via
[`ddcm_mixture()`](https://zvez-t.github.io/ddcm/reference/ddcm_mixture.md):
declaring a mixture DGP with
[`new_mixture_dgp()`](https://zvez-t.github.io/ddcm/reference/new_mixture_dgp.md),
simulating heterogeneous populations, MLE-NFXP and EM-NFXP fitting,
posterior type assignments from
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`summary()`](https://rdrr.io/r/base/summary.html) /
[`coef()`](https://rdrr.io/r/stats/coef.html) /
[`vcov()`](https://rdrr.io/r/stats/vcov.html) methods, K=1
degenerate-mixture limit, BIC type-count selection with
[`select_n_types()`](https://zvez-t.github.io/ddcm/reference/select_n_types.md),
and converting a fitted mixture back to a solved DGP with
[`as_dgp()`](https://zvez-t.github.io/ddcm/reference/as_dgp.md).

``` r
vignette("finite-mixture", package = "ddcm")
```

**Dynamic games / Markov Perfect Equilibrium** — two-firm dynamic
duopoly example using
[`new_game()`](https://zvez-t.github.io/ddcm/reference/new_game.md),
`ddcm_game(..., algorithm = "npl_game")`,
`ddcm_game(..., algorithm = "bbl")`,
[`equilibrium_ccps()`](https://zvez-t.github.io/ddcm/reference/equilibrium_ccps.md),
[`check_equilibrium()`](https://zvez-t.github.io/ddcm/reference/check_equilibrium.md),
and
[`compute_mpe()`](https://zvez-t.github.io/ddcm/reference/compute_mpe.md)
for counterfactuals.

``` r
vignette("dynamic-game", package = "ddcm")
```

**Approximate value function iteration** — approximate dynamic
programming for large state spaces via
[`approx_bellman_iterate()`](https://zvez-t.github.io/ddcm/reference/approx_bellman_iterate.md)
and
[`make_vf_approximator()`](https://zvez-t.github.io/ddcm/reference/make_vf_approximator.md);
linear interpolation, GAM, Gaussian process, and neural-network
backends; sampling strategies; timing comparisons against exact VFI;
value-function accuracy diagnostics.

``` r
vignette("approx-vf", package = "ddcm")
```

**Bayesian DDC estimation** — full posterior inference via
[`ddcm_bayes()`](https://zvez-t.github.io/ddcm/reference/ddcm_bayes.md):
prior specification with
[`make_prior()`](https://zvez-t.github.io/ddcm/reference/make_prior.md),
IJC Metropolis-within-Gibbs sampler, HMC via Stan (formula `util_fn`
design), warm-start NFXP initialisation, Rhat / ESS convergence
diagnostics, posterior predictive checks, and comparison with NFXP point
estimates.

``` r
vignette("bayesian", package = "ddcm")
```

**Simulation-based inference / neural posterior estimation** — amortised
Bayesian DDC via
[`ddcm_sbi()`](https://zvez-t.github.io/ddcm/reference/ddcm_sbi.md):
prior specification with
[`make_prior()`](https://zvez-t.github.io/ddcm/reference/make_prior.md),
summary statistic extraction with
[`compute_summary_stats()`](https://zvez-t.github.io/ddcm/reference/compute_summary_stats.md),
offline training with a conditional Gaussian or RealNVP affine-coupling
flow, posterior draws via
[`sbi_predict()`](https://zvez-t.github.io/ddcm/reference/sbi_predict.md),
comparison of SBI vs MCMC, and multi-dataset amortised inference.

``` r
vignette("sbi", package = "ddcm")
```

**Adding a solver** — developer guide showing how to integrate a new
solver into [`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md),
the dispatch layer, tests, documentation, and optional C++ hot-path.

``` r
vignette("adding-a-solver", package = "ddcm")
```

**Domain showcase — labour economics** — McCall job search model,
employment transition data from the CPS Basic Monthly panel; state-space
construction, NFXP and CCP estimation, and counterfactual wage-offer
policy comparisons.

``` r
vignette("domain-labor", package = "ddcm")
```

**Domain showcase — industrial organisation** — establishment entry/exit
model with County Business Patterns (NAICS 722, Midwest) data; sunk-cost
estimation and counterfactual entry-threshold analysis.

``` r
vignette("domain-io", package = "ddcm")
```

**Domain showcase — household finance** — mortgage refinancing timing
model with HMDA 2020 Illinois origination data; rate-gap state space,
NPL estimation, and refinancing-cost counterfactuals.

``` r
vignette("domain-finance", package = "ddcm")
```

**Domain showcase — banking** — community bank liquidity adjustment
model with FDIC Call Report panel data; jointly estimated transition
model for loan-to-deposit ratio; capital-ratio shock counterfactuals.

``` r
vignette("domain-banking", package = "ddcm")
```

**Domain showcase — energy economics** — residential heating equipment
upgrade model with EIA RECS 2020 microdata; finite-mixture estimation
for household heterogeneity; equipment-cost subsidy counterfactuals.

``` r
vignette("domain-energy", package = "ddcm")
```

------------------------------------------------------------------------

## References

**Estimators** - Rust, J. (1987). Optimal replacement of GMC bus
engines: An empirical model of Harold Zurcher. *Econometrica*, 55(5),
999–1033. - Hotz, V. J., & Miller, R. A. (1993). Conditional choice
probabilities and the estimation of dynamic models. *Review of Economic
Studies*, 60(3), 497–529. - Aguirregabiria, V., & Mira, P. (2002).
Swapping the nested fixed point algorithm: A class of estimators for
discrete Markov decision models. *Econometrica*, 70(4), 1519–1543. -
Aguirregabiria, V., & Mira, P. (2007). Sequential estimation of dynamic
discrete games. *Econometrica*, 75(1), 1–53. - Bajari, P., Benkard, C.
L., & Levin, J. (2007). Estimating dynamic models of imperfect
competition. *Econometrica*, 75(5), 1331–1370. - Imai, S., Jain, N., &
Ching, A. (2009). Bayesian estimation of dynamic discrete choice models.
*Econometrica*, 77(6), 1865–1899. - Cranmer, K., Brehmer, J., & Louppe,
G. (2020). The frontier of simulation-based inference. *Proceedings of
the National Academy of Sciences*, 117(48), 30055–30062. - Dinh, L.,
Sohl-Dickstein, J., & Bengio, S. (2017). Density estimation using
Real-valued Non-Volume Preserving (Real NVP) transformations. *ICLR
2017*. - Stan Development Team. (2023). *Stan Modeling Language Users
Guide and Reference Manual*. <https://mc-stan.org> - Carpenter, B., et
al. (2017). Stan: A probabilistic programming language. *Journal of
Statistical Software*, 76(1), 1–32.

**Inner-loop solvers** - Anderson, D. G. (1965). Iterative procedures
for nonlinear integral equations. *Journal of the ACM*, 12(4),
547–560. - Blackwell, D. (1965). Discounted dynamic programming. *Annals
of Mathematical Statistics*, 36(1), 226–235. - Brandt, A. (1977).
Multi-level adaptive solutions to boundary-value problems. *Mathematics
of Computation*, 31(138), 333–390. - Howard, R. A. (1960). *Dynamic
Programming and Markov Processes*. MIT Press. - Puterman, M. L., & Shin,
M. C. (1978). Modified policy iteration algorithms for discounted Markov
decision problems. *Management Science*, 24(11), 1127–1137. - Shanks, D.
(1955). Non-linear transformations of divergent and slowly convergent
sequences. *Journal of Mathematics and Physics*, 34(1), 1–42. -
Varadhan, R., & Roland, C. (2008). Simple and globally convergent
methods for accelerating the convergence of any EM algorithm.
*Scandinavian Journal of Statistics*, 35(2), 335–353. - Walker, H. F., &
Ni, P. (2011). Anderson acceleration for fixed-point iterations. *SIAM
Journal on Numerical Analysis*, 49(4), 1715–1735. - Wynn, P. (1956). On
a device for computing the eₘ(Sₙ) transformation. *Mathematical Tables
and Other Aids to Computation*, 10(54), 91–96.

------------------------------------------------------------------------

## Roadmap

Extensions 1–12 and all refactoring phases are now shipped on `main`.
The package covers the full structural DDC workflow from single-agent
Rust (1987) models through multi-agent dynamic games, Bayesian and
simulation-based inference, approximate dynamic programming, and
cross-domain showcase vignettes for labour, IO, household finance,
banking, and energy economics.

------------------------------------------------------------------------

## License

MIT © Zvezdomir Todorov. See
[LICENSE](https://zvez-t.github.io/ddcm/LICENSE) for details.
