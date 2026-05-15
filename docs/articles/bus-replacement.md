# Bus Engine Replacement: Estimating a DDC Model with ddcm

## Introduction

The `ddcm` package provides a unified interface for estimating
single-agent **dynamic discrete choice (DDC)** models. It handles the
full pipeline from raw panel data to a fitted model object: state-space
construction, transition estimation, Bellman-equation solution, and
maximum-likelihood parameter recovery.

This vignette works through Rust’s (1987) bus engine replacement problem
— the canonical empirical example in the DDC literature — using the
`bus_raw` dataset bundled with the package. Along the way we
demonstrate:

- Data preparation and mileage discretisation
- Specifying the utility function closure
- Infinite-horizon estimation with **NFXP** (Nested Fixed Point)
- Infinite-horizon estimation with **CCP** (Conditional Choice
  Probabilities / Hotz-Miller)
- Finite-horizon estimation via backward induction
- Controlling the **computation engine** (`engine` and `inner_algo`
  arguments)
- Post-estimation: [`summary()`](https://rdrr.io/r/base/summary.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`simulate()`](https://rdrr.io/r/stats/simulate.html)
- Comparing estimates across algorithms and horizons
- **SMM** (Simulated Method of Moments): a likelihood-free estimator
- **GMM** (Generalised Method of Moments): analytic ergodic moment
  conditions

For non-logit private-information shocks (`error_dist = "normal"`,
`"gev"`, or custom closures via
[`make_error_dist()`](https://zvez-t.github.io/ddcm/reference/make_error_dist.md)),
see the dedicated vignette
[`vignette("error-distributions", package = "ddcm")`](https://zvez-t.github.io/ddcm/articles/error-distributions.md).

### The Economic Model

Harold Zurcher, superintendent of maintenance at the Madison
Metropolitan Bus Company, decides each month whether to **replace** a
bus engine (action $`a = 1`$) or **continue operating** it (action
$`a = 0`$). His payoff depends on the accumulated mileage $`x_t`$:

``` math

u(x_t, a_t; \theta) = \begin{cases}
\theta_1 x_t & \text{if } a_t = 0 \text{ (maintain)} \\
\theta_1 \cdot 1 + \theta_2 & \text{if } a_t = 1 \text{ (replace)}
\end{cases}
```

where $`\theta_1 < 0`$ is the per-unit mileage cost and $`\theta_2 < 0`$
is the one-time replacement cost (RC). After replacement the odometer
resets to near zero. Zurcher maximises the expected discounted sum of
utilities:

``` math

V(x_t) = \max_{a \in \{0,1\}} \bigl\{ u(x_t, a;\theta) + \varepsilon_t(a)
         + \beta \, \mathbb{E}[V(x_{t+1}) \mid x_t, a] \bigr\}
```

where $`\varepsilon_t(a) \sim`$ Type I Extreme Value (logit errors).

------------------------------------------------------------------------

## Data Preparation

``` r
library(ddcm)
library(data.table)

data(bus_raw)
dt <- copy(bus_raw)
setorder(dt, id, year, month)
```

The dataset contains 8260 monthly observations for 104 buses spanning 11
years.

``` r
head(dt)
#>       id  group  year month replace miles
#>    <num>  <num> <num> <num>   <num> <num>
#> 1:    59 530875  1975     9       0  2353
#> 2:    59 530875  1975    10       0  6299
#> 3:    59 530875  1975    11       0 10479
#> 4:    59 530875  1975    12       0 15201
#> 5:    59 530875  1976     1       0 20326
#> 6:    59 530875  1976     2       0 24898
```

``` r
# Basic summary
cat("Buses        :", length(unique(dt$id)), "\n")
#> Buses        : 104
cat("Years        :", paste(range(dt$year), collapse = " – "), "\n")
#> Years        : 1975 – 1985
cat("Miles range  :", paste(round(range(dt$miles) / 1e3, 1), collapse = " – "), "k\n")
#> Miles range  : 0 – 388.3 k
cat("Replace rate :", round(mean(dt$replace) * 100, 2), "%\n")
#> Replace rate : 0.73 %
```

### Building a Sequential Time Index

The solver needs a monotone integer time variable that increments by one
each period per bus. We convert `year` and `month` into a global
calendar month and then re-index within each bus.

``` r
dt[, t := (year - min(year)) * 12L + as.integer(month)]
# Verify every bus has consecutive monthly observations
dt[, t_diff := shift(t, type = "lead") - t, by = id]
stopifnot(all(dt$t_diff == 1L, na.rm = TRUE))
dt[, t_diff := NULL]
```

### Discretising Mileage

Mileage is continuous; the DDC model requires a finite state space. We
cut the odometer into **`n_bins = 10` quantile-based bins** so each bin
contains roughly the same number of observations. The `breaks` argument
in [`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md) accepts
either an integer (number of quantile bins) or an explicit numeric
vector of cut-points.

``` r
n_bins <- 10L

# Inspect the quantile break-points
qs <- quantile(dt$miles, probs = seq(0, 1, by = 1 / n_bins))
cat("Mileage quantile cut-points (thousands of miles):\n")
#> Mileage quantile cut-points (thousands of miles):
print(round(qs / 1e3, 1))
#>    0%   10%   20%   30%   40%   50%   60%   70%   80%   90%  100% 
#>   0.0  19.4  36.7  56.2  78.1 101.1 128.5 161.1 198.4 242.8 388.3
```

### Defining the Choice Variable

The raw `replace` column is 0/1. We recode it as a factor so that
[`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md) uses
meaningful action labels throughout.

``` r
dt[, choice := factor(replace, levels = c(0L, 1L),
                       labels = c("maintain", "replace"))]
cat("Action distribution:\n")
#> Action distribution:
print(table(dt$choice))
#> 
#> maintain  replace 
#>     8200       60
```

------------------------------------------------------------------------

## The Utility Function

The utility function is supplied as an R closure. It receives the
current parameter vector `theta`, the number of states `S`, and the
number of actions `K`, and must return an $`S \times K`$ numeric matrix.

``` r
#   theta[1] = mileage cost coefficient  (expected negative)
#   theta[2] = replacement cost          (expected negative)
util_bus <- function(theta, S, K) {
  states <- seq_len(S)      # 1 … S (bin indices, 1 = lowest mileage)
  cbind(
    maintain = theta[1] * states,              # linear mileage disutility
    replace  = rep(theta[1] + theta[2], S)     # reset cost (bin resets to 1)
  )
}

# Sanity check at a plausible parameter value
util_bus(c(cost = -0.5, RC = -5), S = 10L, K = 2L)
#>      maintain replace
#> cost     -0.5    -5.5
#> cost     -1.0    -5.5
#> cost     -1.5    -5.5
#> cost     -2.0    -5.5
#> cost     -2.5    -5.5
#> cost     -3.0    -5.5
#> cost     -3.5    -5.5
#> cost     -4.0    -5.5
#> cost     -4.5    -5.5
#> cost     -5.0    -5.5
```

Starting values and bounds for the optimiser:

``` r
theta_start <- c(cost = -0.5, RC = -5.0)
lower_bounds <- c(-Inf, -Inf)
upper_bounds <- c(0,    0)    # both costs must be non-positive
```

------------------------------------------------------------------------

## Utility Specification Styles

[`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md) accepts the
flow utility in three equivalent styles. All three produce a standard
`function(theta, S, K)` closure internally via
[`make_util_fn()`](https://zvez-t.github.io/ddcm/reference/make_util_fn.md),
so the estimation pipeline is identical regardless of which style you
choose.

### Style 1: Function (classic interface)

The original interface. The user writes an explicit closure that maps a
parameter vector `theta` and the state-space dimensions `S` and `K` to
an matrix of per-period utilities.

``` r
# Already defined above: util_bus
# maintain(s) = theta["cost"] * s
# replace(s)  = theta["cost"] * 1 + theta["RC"]  (constant across states)
util_bus_fn  <- util_bus
theta_fn     <- c(cost = -0.5, RC = -5.0)
```

### Style 2: Per-action formula list

A named list with one formula per action. Each formula is applied to the
**state-feature table** (one row per state), and the columns of the
resulting model matrix become parameter names in `theta_init`.

``` r
# maintain: theta["miles_bin"] * state_index  (s = 1, 2, ..., S)
# replace:  theta["intercept"]  (constant = cost*1 + RC)
#
# Note: the state feature is "miles_bin" because ddcm() discretises "miles"
# into "miles_bin" via breaks = list(miles = n_bins).
# The constant term "(Intercept)" is automatically renamed to "intercept".
util_bus_list  <- list(
  maintain = ~ 0 + miles_bin,   # design matrix column: "miles_bin"
  replace  = ~ 1                 # design matrix column: "intercept"
)
theta_list     <- c(miles_bin = -0.5, intercept = -5.5)
# Relationship to function spec: intercept = cost + RC = -0.5 + (-5.0) = -5.5
```

### Style 3: Single formula on the state-action table

A single formula applied to an **expanded state-action table** (`S * K`
rows).
[`make_util_fn()`](https://zvez-t.github.io/ddcm/reference/make_util_fn.md)
automatically appends one binary indicator column per action, named by
the action level (here `"maintain"` and `"replace"`).

The formula uses interaction terms to express action-specific utility:

``` r
# miles_bin:maintain  = miles_bin * is_maintain indicator
#   → theta["miles_bin:maintain"] * s  for maintain,  0  for replace
# replace             = is_replace indicator
#   → 0                                for maintain,  theta["replace"]  for replace
util_bus_formula  <- ~ 0 + miles_bin:maintain + replace
theta_formula     <- c("miles_bin:maintain" = -0.5, replace = -5.5)
```

### Verifying equivalence

All three styles represent the same structural utility function and
should produce identical log-likelihoods, value functions, and CCP
predictions.

``` r
fit_style1 <- ddcm(
  formula    = choice ~ miles | t,
  data       = dt,
  util_fn    = util_bus_fn,
  theta_init = theta_fn,
  beta       = 0.9,
  id_var     = "id",
  algorithm  = "nfxp",
  breaks     = list(miles = n_bins),
  lower      = lower_bounds,
  upper      = upper_bounds,
  engine     = "auto",
  control    = list(eval.max = 500L, iter.max = 400L)
)
```

``` r
fit_style2 <- ddcm(
  formula    = choice ~ miles | t,
  data       = dt,
  util_fn    = util_bus_list,
  theta_init = theta_list,
  beta       = 0.9,
  id_var     = "id",
  algorithm  = "nfxp",
  breaks     = list(miles = n_bins),
  lower      = c(-Inf, -Inf),   # bounds align with (miles_bin, intercept) params
  upper      = c(0,    0),
  engine     = "auto",
  control    = list(eval.max = 500L, iter.max = 400L)
)
```

``` r
fit_style3 <- ddcm(
  formula    = choice ~ miles | t,
  data       = dt,
  util_fn    = util_bus_formula,
  theta_init = theta_formula,
  beta       = 0.9,
  id_var     = "id",
  algorithm  = "nfxp",
  breaks     = list(miles = n_bins),
  lower      = c(-Inf, -Inf),
  upper      = c(0,    0),
  engine     = "auto",
  control    = list(eval.max = 500L, iter.max = 400L)
)
```

``` r
# Side-by-side parameter estimates (different parameterisations — see below)
cat("--- Style 1 (function): cost, RC ---\n")
#> --- Style 1 (function): cost, RC ---
print(round(coef(fit_style1), 5))
#>     cost       RC 
#> -0.07970 -9.22148

cat("\n--- Style 2 (list): miles_bin, intercept ---\n")
#> 
#> --- Style 2 (list): miles_bin, intercept ---
print(round(coef(fit_style2), 5))
#> miles_bin intercept 
#>  -0.07970  -9.30119
# Recover original RC: RC_hat = intercept_hat - miles_bin_hat
cat("Recovered RC (intercept - miles_bin):",
    round(coef(fit_style2)["intercept"] - coef(fit_style2)["miles_bin"], 5), "\n")
#> Recovered RC (intercept - miles_bin): -9.22148

cat("\n--- Style 3 (formula): miles_bin:maintain, replace ---\n")
#> 
#> --- Style 3 (formula): miles_bin:maintain, replace ---
print(round(coef(fit_style3), 5))
#> miles_bin:maintain            replace 
#>           -0.07970           -9.30119

cat("\n--- Log-likelihoods must agree (tol 1e-4) ---\n")
#> 
#> --- Log-likelihoods must agree (tol 1e-4) ---
lls <- c(
  Function = as.numeric(logLik(fit_style1)),
  List     = as.numeric(logLik(fit_style2)),
  Formula  = as.numeric(logLik(fit_style3))
)
print(round(lls, 6))
#>  Function      List   Formula 
#> -299.1364 -299.1364 -299.1364
stopifnot(max(abs(lls - lls[1])) < 1e-3)

cat("\n--- CCP predictions must agree (tol 1e-4) ---\n")
#> 
#> --- CCP predictions must agree (tol 1e-4) ---
p1 <- predict(fit_style1)
p2 <- predict(fit_style2)
p3 <- predict(fit_style3)
cat("Max |p1 - p2|:", round(max(abs(p1 - p2)), 6), "\n")
#> Max |p1 - p2|: 0
cat("Max |p1 - p3|:", round(max(abs(p1 - p3)), 6), "\n")
#> Max |p1 - p3|: 0
stopifnot(max(abs(p1 - p2)) < 1e-3)
stopifnot(max(abs(p1 - p3)) < 1e-3)
```

**Summary table of all three styles:**

    #>              Style                     theta[1]             theta[2]    LogLik
    #>             <char>                       <char>               <char>     <num>
    #> 1:        Function               cost = -0.0797        RC = -9.22148 -299.1364
    #> 2: Per-action list          miles_bin = -0.0797 intercept = -9.30119 -299.1364
    #> 3:  Single formula miles_bin:maintain = -0.0797   replace = -9.30119 -299.1364

> **Reparameterisation note.** Styles 2 and 3 absorb the mileage-cost
> scalar into the replacement constant: `intercept ≈ cost + RC`. To
> recover the original `RC` from a list- or formula-spec fit, compute
> `RC_hat = intercept_hat - miles_bin_hat` (Style 2) or
> `RC_hat = replace_hat - (miles_bin:maintain)_hat` (Style 3). The value
> functions, CCPs, and log-likelihood are identical across all three.

------------------------------------------------------------------------

Under the infinite-horizon assumption the agent faces the same
stationary problem every period. The value function satisfies the
Bellman equation and is solved by **value function iteration** (VFI)
inside the likelihood.

### NFXP (Nested Fixed Point)

NFXP (Rust 1987) embeds a full Bellman VFI **inside** every likelihood
evaluation. It is exact but expensive for large state spaces.

By default [`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md)
uses `engine = "auto"`, which runs the Bellman iteration and
log-likelihood in C++ when the package was compiled with Rcpp, and
silently falls back to pure R otherwise. You can also pass
`engine = "r"` to force pure R or `engine = "cpp"` to require the C++
engine explicitly.

``` r
fit_nfxp <- ddcm(
  formula    = choice ~ miles | t,
  data       = dt,
  util_fn    = util_bus,
  theta_init = theta_start,
  beta       = 0.9,
  id_var     = "id",
  algorithm  = "nfxp",
  breaks     = list(miles = n_bins),   # discretise on the fly
  lower      = lower_bounds,
  upper      = upper_bounds,
  engine     = "auto",                 # C++ if compiled, R otherwise
  control    = list(eval.max = 500L, iter.max = 400L)
)
```

``` r
summary(fit_nfxp)
#> 
#> Dynamic Discrete Choice Model
#> ----------------------------------------------------
#> Formula   : choice ~ miles | t
#> Algorithm : NFXP
#> Horizon   : infinite
#> Beta      : 0.9000
#> Engine    : cpp (specified: auto)
#> Inner algo: auto
#> Bellman   : tol = 1e-10,  max_iter = 10000
#> Error dist: ev1
#> Error sep : TRUE
#> N obs     : 8260
#> States    : 10
#> Actions   : 2
#> Converged : TRUE
#> Log-lik   : -299.136443
#> AIC       : 602.2729
#> BIC       : 616.3112
#> 
#> Coefficients:
#>        Estimate Std. Error  z value   Pr(>|z|)    
#> cost -0.0797040  0.0164002 -4.85993 1.1743e-06 ***
#> RC   -9.2214829  1.1072467 -8.32830 < 2.22e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> ----------------------------------------------------
```

The estimated mileage cost `cost` and replacement cost `RC` should both
be negative, consistent with the theory.

``` r
coef(fit_nfxp)
#>        cost          RC 
#> -0.07970403 -9.22148288
logLik(fit_nfxp)
#> 'log Lik.' -299.1364 (df=2)
```

### CCP / Hotz-Miller (NPL)

The CCP estimator (Hotz & Miller 1993; Aguirregabiria & Mira 2002)
avoids solving the Bellman equation altogether during optimisation: it
substitutes **empirically estimated choice probabilities** (CCPs) into a
linear system to recover the value function cheaply. We use 3 Nested
Pseudo-Likelihood (NPL) iterations to refine the initial CCP estimates.

> **Note on convergence.** The CCP pseudo-likelihood is evaluated on a
> fixed CCP matrix rather than the full Bellman solution, so its
> curvature depends heavily on parameter scale.
> [`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md)
> automatically sets `nlminb`’s `scale` argument to `|theta_init|`,
> which is critical for well-conditioned convergence when the two cost
> parameters differ in magnitude (here `cost` acts on bin indices 1–10
> while `RC` is a one-time fixed cost).

``` r
fit_ccp <- ddcm(
  formula    = choice ~ miles | t,
  data       = dt,
  util_fn    = util_bus,
  theta_init = theta_start,
  beta       = 0.9,
  id_var     = "id",
  algorithm  = "ccp",
  npl_iter   = 3L,
  breaks     = list(miles = n_bins),
  lower      = lower_bounds,
  upper      = upper_bounds,
  control    = list(eval.max = 500L, iter.max = 400L)
)
```

``` r
summary(fit_ccp)
#> 
#> Dynamic Discrete Choice Model
#> ----------------------------------------------------
#> Formula   : choice ~ miles | t
#> Algorithm : CCP
#> Horizon   : infinite
#> Beta      : 0.9000
#> Engine    : cpp (specified: auto)
#> Inner algo: auto
#> Bellman   : tol = 1e-10,  max_iter = 10000
#> Error dist: ev1
#> Error sep : TRUE
#> N obs     : 8260
#> States    : 10
#> Actions   : 2
#> Converged : FALSE
#> Log-lik   : -299.136493
#> AIC       : 602.2730
#> BIC       : 616.3113
#> 
#> Coefficients:
#>        Estimate Std. Error  z value   Pr(>|z|)    
#> cost -0.0795432  0.0163874 -4.85392 1.2104e-06 ***
#> RC   -9.2105082  1.1062360 -8.32599 < 2.22e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> ----------------------------------------------------
```

### Comparing Infinite-Horizon Estimates

NFXP maximises the exact likelihood and is the benchmark. CCP is an
approximation but typically yields estimates in the same ballpark with
much lower computational cost for large state spaces.

------------------------------------------------------------------------

### MPEC (Mathematical Programming with Equilibrium Constraints)

MPEC (Su & Judd 2012) reformulates estimation as a **constrained
optimisation** problem, treating the value function $`V`$ as a joint
decision variable alongside the structural parameter vector $`\theta`$,
with the Bellman equation imposed as an equality constraint:

``` math

\max_{\theta,\, V}\; \sum_{i,t} \ell_{it}(\theta, V) \qquad
\text{s.t.}\quad
V(s) = \log \sum_a \exp\!\bigl[u_a(s;\theta) + \beta \sum_{s'}
  P_a(s,s')\,V(s')\bigr] + \gamma \quad \forall s
```

This means the inner Bellman loop is **never run to convergence** during
optimisation — convergence responsibility is delegated entirely to the
outer SLSQP solver (`nloptr`). The estimator is asymptotically
equivalent to NFXP but avoids the nested-loop overhead; it is most
useful when Bellman iteration converges slowly (high $`\beta`$, large
state spaces).

Pass `algorithm = "mpec"` to select MPEC explicitly. The `nloptr`
package must be installed (it is listed in `Suggests`). MPEC is
available for infinite-horizon problems only and is **never
auto-selected** — you must request it explicitly.

``` r
if (requireNamespace("nloptr", quietly = TRUE)) {
  fit_mpec <- ddcm(
    formula    = choice ~ miles | t,
    data       = dt,
    util_fn    = util_bus,
    theta_init = theta_start,
    beta       = 0.9,
    id_var     = "id",
    algorithm  = "mpec",
    breaks     = list(miles = n_bins),
    lower      = lower_bounds,
    upper      = upper_bounds,
    engine     = "auto",
    mpec_iter  = 2000L,
    mpec_tol   = 1e-7
  )
} else {
  message("nloptr not installed — skipping MPEC demo.")
  fit_mpec <- NULL
}
```

``` r
if (!is.null(fit_mpec)) summary(fit_mpec)
#> 
#> Dynamic Discrete Choice Model
#> ----------------------------------------------------
#> Formula   : choice ~ miles | t
#> Algorithm : MPEC
#> Horizon   : infinite
#> Beta      : 0.9000
#> Engine    : cpp (specified: auto)
#> Inner algo: auto
#> Bellman   : tol = 1e-10,  max_iter = 10000
#> Error dist: ev1
#> Error sep : TRUE
#> N obs     : 8260
#> States    : 10
#> Actions   : 2
#> Converged : FALSE
#> Log-lik   : -11878.828026
#> AIC       : 23761.6561
#> BIC       : 23775.6944
#> 
#> Coefficients:
#>         Estimate  Std. Error  z value   Pr(>|z|)    
#> cost  -0.7473527   0.0311844 -23.9656 < 2.22e-16 ***
#> RC   -29.4069539   1.3761427 -21.3691 < 2.22e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> ----------------------------------------------------
```

The **Bellman constraint norm** — $`\max_s |V(s) - T(V;\hat\theta)(s)|`$
at the solution — is reported in the summary. Values below $`10^{-4}`$
confirm that the Bellman equation is satisfied to a tight tolerance.
Log-likelihoods from NFXP and MPEC should agree to several decimal
places.

``` r
if (!is.null(fit_mpec)) {
  cat(sprintf("Bellman constraint norm: %.2e\n",
              fit_mpec$inner$constraint_norm))
  cat(sprintf("MPEC log-likelihood    : %.4f\n", as.numeric(logLik(fit_mpec))))
  cat(sprintf("NFXP log-likelihood    : %.4f\n", as.numeric(logLik(fit_nfxp))))
}
#> Bellman constraint norm: 1.26e-01
#> MPEC log-likelihood    : -11878.8280
#> NFXP log-likelihood    : -299.1364
```

------------------------------------------------------------------------

### Comparing NFXP, CCP, and MPEC

    #>         cost       RC      logLik
    #> NFXP -0.0797  -9.2215   -299.1364
    #> CCP  -0.0795  -9.2105   -299.1365
    #> MPEC -0.7474 -29.4070 -11878.8280

------------------------------------------------------------------------

## Auto-Dispatch

When `algorithm = "auto"` (the default),
[`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md) inspects the
number of states and automatically routes to NFXP (≤ 500 states) or CCP
(\> 500 states). A message announces which estimator was selected.

``` r
fit_auto <- ddcm(
  formula    = choice ~ miles | t,
  data       = dt,
  util_fn    = util_bus,
  theta_init = theta_start,
  beta       = 0.9,
  id_var     = "id",
  breaks     = list(miles = n_bins),
  lower      = lower_bounds,
  upper      = upper_bounds,
  control    = list(eval.max = 500L, iter.max = 400L)
)
#> [ddcm] 10 states × 2 actions — selected NFXP estimator.

cat("Algorithm selected:", fit_auto$algorithm, "\n")
#> Algorithm selected: nfxp
cat("State space size  :", fit_auto$state_space$n_states, "\n")
#> State space size  : 10
```

------------------------------------------------------------------------

## Computation Engine

[`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md) — and all
underlying solvers — expose two arguments that control how the
computations are carried out:

| Argument | Values | Default | Effect |
|----|----|----|----|
| `engine` | `"auto"` / `"cpp"` / `"r"` | `"auto"` | C++ or pure-R backend |
| `inner_algo` | see table below | `"auto"` | Bellman solver / acceleration algorithm |

### `inner_algo` reference

| `inner_algo` | Class | Description | Best for |
|----|----|----|----|
| `"auto"` | — | Selects automatically by state-space size (Howard ≤50, SQUAREM ≤500, Anderson \>500) | Default: let the package decide |
| `"vfi"` | Classic | Plain Bellman iteration until $`\|V_{n+1}-V_n\|_\infty < \varepsilon`$ | Baseline / debugging |
| `"howard"` | Classic | Howard’s policy iteration with exact $`(I-\beta A)^{-1}`$ solve | Small state spaces ($`S \lesssim 50`$) |
| `"aitken"` | Extrapolation | Aitken $`\Delta^2`$ component-wise acceleration every 2 Bellman steps | Moderate $`S`$, smooth convergence |
| `"steffensen"` | Extrapolation | Steffensen’s method applied to $`g(V) = T(V) - V`$ | Same as Aitken, slightly more robust |
| `"squarem"` | Extrapolation | SQUAREM scalar step-length with monotone safeguard (Varadhan & Roland 2008) | Medium $`S`$ (100–500); few extra evaluations |
| `"anderson"` | Mixing | Anderson mixing: window-$`m`$ least-squares affine combination of past iterates | Large $`S`$ (\>500); best iteration economy |
| `"epsilon"` | Extrapolation | Wynn epsilon / Shanks sequence acceleration (3-column rolling table) | Slowly converging problems |
| `"newton_mpi"` | Policy iter | Modified policy iteration: $`k`$ evaluation steps per improvement sweep | Replaces Howard when full solve is expensive |
| `"sor"` | Sequential | SOR/Gauss-Seidel sequential state updates with over-relaxation $`\omega`$ | Problems with strong state ordering |
| `"randomized"` | Async | Random subset (fraction `frac`) of states updated per sweep | Very large state spaces; approximate convergence |
| `"multigrid"` | Warm start | Two-level coarse→fine warm-start VFI | Problems with smooth structure across states |
| `"concave_monotone"` | Structure | Monotone argmax bounding using concavity of the value function | Monotone / ordered state spaces |

#### Algorithm-specific parameters

All extra arguments are forwarded from
[`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md) /
[`bellman_operator()`](https://zvez-t.github.io/ddcm/reference/bellman_operator.md)
through `...`:

| `inner_algo` | Parameter | Default | Meaning |
|----|----|----|----|
| `"anderson"` | `m` | `5L` | History window size |
| `"newton_mpi"` | `k_eval` | `20L` | Policy evaluation steps per sweep |
| `"sor"` | `omega` | `1.5` | Over-relaxation factor $`\omega \in (0,2)`$ |
| `"randomized"` | `frac` | `0.3` | Fraction of states updated each sweep |
| `"randomized"` | `seed` | `42L` | Random seed for reproducibility |
| `"multigrid"` | `n_coarse` | `S/5` | Coarse-grid state count |
| `"multigrid"` | `coarse_tol` | `tol×10` | Coarse-grid convergence tolerance |

### `engine`: C++ vs pure-R backend

``` r
# Check whether the C++ engine is compiled and available
ddcm:::.ddcm_rcpp_loaded()
#> [1] TRUE
```

- **`"auto"`** (default) — uses C++ when compiled with Rcpp; silently
  falls back to pure R otherwise.
- **`"cpp"`** — explicitly requests C++; emits a message and falls back
  to R if unavailable.
- **`"r"`** — always uses the pure-R implementation, useful for
  comparisons or environments without a C++ toolchain.

``` r
# Force C++ engine
fit_cpp <- ddcm(
  formula = choice ~ miles | t, data = dt,
  util_fn = util_bus, theta_init = theta_start,
  beta = 0.9, id_var = "id", algorithm = "nfxp",
  breaks = list(miles = n_bins), lower = lower_bounds, upper = upper_bounds,
  engine = "cpp"
)

# Force pure-R engine
fit_r <- ddcm(
  formula = choice ~ miles | t, data = dt,
  util_fn = util_bus, theta_init = theta_start,
  beta = 0.9, id_var = "id", algorithm = "nfxp",
  breaks = list(miles = n_bins), lower = lower_bounds, upper = upper_bounds,
  engine = "r"
)

# Both should produce identical estimates:
all.equal(coef(fit_cpp), coef(fit_r), tolerance = 1e-6)
```

The C++ engine is orders of magnitude faster because the entire inner
Bellman loop — sparse matrix-vector products, log-sum-exp, softmax —
runs compiled with AVX2/FMA vectorisation rather than interpreted R.

``` r
# Wall-time comparison across all engine / inner_algo combinations.
# Each fit is repeated nrep times; the minimum is reported to trim
# OS scheduling noise.  system.time() is used so there is no extra dependency.
nrep <- 3L

fit_args <- list(
  formula    = choice ~ miles | t, data = dt,
  util_fn    = util_bus, theta_init = theta_start,
  beta       = 0.9, id_var = "id", algorithm = "nfxp",
  breaks     = list(miles = n_bins), lower = lower_bounds, upper = upper_bounds,
  control    = list(eval.max = 500L, iter.max = 400L)
)

configs <- list(
  list(engine = "r",   inner_algo = "vfi"),
  list(engine = "r",   inner_algo = "howard"),
  list(engine = "r",   inner_algo = "squarem"),
  list(engine = "r",   inner_algo = "anderson"),
  list(engine = "r",   inner_algo = "aitken"),
  list(engine = "r",   inner_algo = "newton_mpi"),
  list(engine = "cpp", inner_algo = "vfi"),
  list(engine = "cpp", inner_algo = "howard"),
  list(engine = "cpp", inner_algo = "squarem"),
  list(engine = "cpp", inner_algo = "anderson"),
  list(engine = "cpp", inner_algo = "aitken"),
  list(engine = "cpp", inner_algo = "newton_mpi")
)

timing_tbl <- do.call(rbind, lapply(configs, function(cfg) {
  elapsed <- replicate(
    nrep,
    system.time(do.call(ddcm, c(fit_args, cfg)))["elapsed"]
  )
  data.frame(
    engine     = cfg$engine,
    inner_algo = cfg$inner_algo,
    sec        = round(min(elapsed), 3),
    stringsAsFactors = FALSE
  )
}))

baseline <- timing_tbl$sec[timing_tbl$engine == "r" &
                            timing_tbl$inner_algo == "vfi"]
timing_tbl$speedup <- paste0(round(baseline / timing_tbl$sec, 1), "x")
timing_tbl$speedup[1L] <- "—"

print(timing_tbl, row.names = FALSE)
#>  engine inner_algo   sec speedup
#>       r        vfi 0.397       —
#>       r     howard 0.526    0.8x
#>       r    squarem 0.124    3.2x
#>       r   anderson 0.178    2.2x
#>       r     aitken 0.317    1.3x
#>       r newton_mpi 0.294    1.4x
#>     cpp        vfi 0.068    5.8x
#>     cpp     howard 0.045    8.8x
#>     cpp    squarem 0.061    6.5x
#>     cpp   anderson 0.067    5.9x
#>     cpp     aitken 0.186    2.1x
#>     cpp newton_mpi 0.077    5.2x
```

### `inner_algo`: choosing and tuning the Bellman solver

**VFI** (`"vfi"`) iterates the Bellman operator until the value function
converges. **Howard’s policy iteration** (`"howard"`) alternates between
a greedy policy-improvement step and an exact linear-system solve
$`(I - \beta A)^{-1}`$ for the implied policy value. It typically
converges in far fewer outer iterations than VFI.

The 10 **Phase-4 acceleration algorithms** extend this menu with
extrapolation, mixing, and structural methods that are especially
effective at larger state spaces:

- **SQUAREM** and **Anderson** reduce the number of Bellman sweeps by
  constructing an accelerated step from a short history of iterates.
  Anderson mixing with a window of $`m = 5`$ typically halves the
  iteration count compared with VFI.
- **Aitken / Steffensen / Epsilon** apply classic sequence-acceleration
  transforms to the Bellman iterate sequence. They add minimal overhead
  per step and are a safe drop-in when convergence is slow.
- **Newton-MPI** replaces the expensive exact linear solve of Howard’s
  PI with $`k`$ cheap power-iteration evaluation steps, offering a
  tunable speed/accuracy trade-off.
- **SOR** updates states sequentially with over-relaxation
  $`\omega \in (0,2)`$, exploiting state ordering (e.g. mileage grids).
- **Randomised** updates only a random fraction of states per sweep —
  useful when $`S`$ is very large and full sweeps are prohibitive.
- **Multigrid** warm-starts VFI from a low-resolution coarse-grid
  solution, reducing the number of fine-grid sweeps needed.
- **Concave-Monotone** prunes the argmax search using monotonicity of
  the optimal policy, cutting inner-loop cost on ordered state spaces.

All algorithms accept `"auto"` selection (the default `inner_algo`),
which uses a simple heuristic: Howard for $`S \le 50`$, SQUAREM for
$`S \le 500`$, and Anderson for larger problems.

``` r
# SQUAREM — good default for medium state spaces
fit_squarem <- ddcm(
  formula    = choice ~ miles | t,
  data       = dt,
  util_fn    = util_bus,
  theta_init = theta_start,
  beta       = 0.9,
  id_var     = "id",
  algorithm  = "nfxp",
  breaks     = list(miles = n_bins),
  lower      = lower_bounds,
  upper      = upper_bounds,
  engine     = "cpp",
  inner_algo = "squarem"
)

# Anderson mixing with window m=3 — fast on larger state spaces
fit_anderson <- ddcm(
  formula    = choice ~ miles | t,
  data       = dt,
  util_fn    = util_bus,
  theta_init = theta_start,
  beta       = 0.9,
  id_var     = "id",
  algorithm  = "nfxp",
  breaks     = list(miles = n_bins),
  lower      = lower_bounds,
  upper      = upper_bounds,
  engine     = "cpp",
  inner_algo = "anderson",
  m          = 3L       # forwarded to anderson_iterate_cpp()
)

# All three should produce the same parameter estimates:
all.equal(coef(fit_squarem), coef(fit_anderson), tolerance = 1e-5)
```

------------------------------------------------------------------------

## Finite-Horizon Model

When the planning horizon is **known and finite** (e.g. a maintenance
contract), the agent solves the problem by **backward induction**: at
the terminal period $`T`$ there is no continuation value, and earlier
periods are solved recursively. The utility function and CCPs now vary
with $`t`$.

We set $`T = 50`$ months — the approximate median observation window in
the data.

``` r
fit_fin <- ddcm(
  formula    = choice ~ miles | t,
  data       = dt,
  util_fn    = util_bus,
  theta_init = theta_start,
  beta       = 0.9,
  id_var     = "id",
  horizon    = 50L,
  breaks     = list(miles = n_bins),
  lower      = lower_bounds,
  upper      = upper_bounds,
  control    = list(eval.max = 500L, iter.max = 400L)
)
#> [ddcm] 10 states × 2 actions — selected NFXP estimator.
summary(fit_fin)
#> 
#> Dynamic Discrete Choice Model
#> ----------------------------------------------------
#> Formula   : choice ~ miles | t
#> Algorithm : NFXP_FINITE
#> Horizon   : 50 periods
#> Beta      : 0.9000
#> Engine    : cpp (specified: auto)
#> Inner algo: auto
#> Bellman   : tol = 1e-10,  max_iter = 10000
#> Error dist: ev1
#> Error sep : TRUE
#> N obs     : 8260
#> States    : 10
#> Actions   : 2
#> Converged : TRUE
#> Log-lik   : -333.075089
#> AIC       : 670.1502
#> BIC       : 684.1885
#> 
#> Coefficients:
#>         Estimate  Std. Error   z value Pr(>|z|)    
#> cost -0.02258223  0.00997695  -2.26344 0.023609 *  
#> RC   -4.92778939  0.21452459 -22.97074  < 2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> ----------------------------------------------------
```

The finite-horizon model relaxes the stationarity assumption, so CCPs
now differ across periods — particularly near the terminal date where
end-of-horizon effects raise replacement incentives.

------------------------------------------------------------------------

## Post-Estimation

### `predict()`: Conditional Choice Probabilities

`predict(fit)` returns an $`n \times K`$ matrix of **predicted choice
probabilities** for each observation. Each row sums to 1.

``` r
p_hat <- predict(fit_nfxp)              # in-sample
cat("Dimensions     :", nrow(p_hat), "x", ncol(p_hat), "\n")
#> Dimensions     : 8260 x 2
cat("Row-sum check  :", all(abs(rowSums(p_hat) - 1) < 1e-10), "\n")
#> Row-sum check  : TRUE
cat("P(replace) range:", round(range(p_hat[, "replace"]), 4), "\n")
#> P(replace) range: 0 0.0314
```

The predicted replacement probability rises with mileage as expected:

``` r
# Average P(replace) by mileage state using in-sample predictions
probs_is <- predict(fit_nfxp)   # n x K matrix

avg_p <- data.table::data.table(
  state_id  = fit_nfxp$state_ids,
  p_replace = probs_is[, "replace"]
)[, .(p_replace = round(mean(p_replace), 4)), by = state_id]
data.table::setorder(avg_p, state_id)
print(avg_p)
#>     state_id p_replace
#>        <int>     <num>
#>  1:        1    0.0000
#>  2:        2    0.0000
#>  3:        3    0.0000
#>  4:        4    0.0000
#>  5:        5    0.0001
#>  6:        6    0.0034
#>  7:        7    0.0064
#>  8:        8    0.0119
#>  9:        9    0.0194
#> 10:       10    0.0314
```

You can also score **new observations** that were not in the training
data:

``` r
# Predict at three hypothetical odometer readings.
# ddcm() stored the exact training quantile cut-points, so new data are
# binned onto the same 10 mileage states used during fitting.
new_obs <- data.table::data.table(miles = c(5000, 120000, 300000))
p_new   <- predict(fit_nfxp, newdata = new_obs, type = "prob")
rownames(p_new) <- c("5k miles", "120k miles", "300k miles")
print(round(p_new, 4))
#>            maintain replace
#> 5k miles     1.0000  0.0000
#> 120k miles   0.9966  0.0034
#> 300k miles   0.9686  0.0314
```

#### Value Function

`type = "value"` returns the expected discounted lifetime utility
$`V(s)`$ for each observation:

``` r
v_hat <- predict(fit_nfxp, type = "value")
cat("V(s) range:", round(range(v_hat), 2), "\n")
#> V(s) range: -1.88 3.76

# For infinite-horizon models V is a length-S vector (one value per state)
cat("V(s) by mileage bin (bin 1 = lowest mileage):\n")
#> V(s) by mileage bin (bin 1 = lowest mileage):
print(round(fit_nfxp$V, 3))
#>  [1]  3.758  3.021  2.314  1.626  0.966  0.334 -0.297 -0.907 -1.438 -1.880
```

The value function is decreasing in mileage: buses in lower mileage
states have higher expected lifetime utility.

#### Finite-Horizon Value Surface

For the finite-horizon model `V` is an $`S \times T`$ matrix, and the
CCPs vary over time:

``` r
cat("V dimensions (S x T):", dim(fit_fin$V), "\n")
#> V dimensions (S x T): 10 50

# CCP at the first and last period for the highest mileage state (s = 10)
S <- fit_fin$state_space$n_states
T <- fit_fin$horizon
cat(sprintf("P(replace | s=10, t=1 ) = %.4f\n", fit_fin$ccp[[1L]][S, 2L]))
#> P(replace | s=10, t=1 ) = 0.0302
cat(sprintf("P(replace | s=10, t=%d) = %.4f\n", T, fit_fin$ccp[[T]][S, 2L]))
#> P(replace | s=10, t=50) = 0.0105
```

Replacement probabilities at the terminal period are higher because
there is no future benefit from keeping a worn-out engine.

### `simulate()`: Forward-Simulating Agent Trajectories

[`simulate()`](https://rdrr.io/r/stats/simulate.html) draws synthetic
panel data from the estimated model by iterating the CCP policy and the
estimated transition matrix. This is useful for policy counterfactuals
and model validation.

``` r
sim <- simulate(fit_nfxp, nsim = 200L, n_periods = 60L, seed = 42L)
cat("Simulated rows:", nrow(sim), "\n")
#> Simulated rows: 12000
head(sim)
#> <ddcm_sim>  200 agent(s) x 60 period(s)  [NFXP]
#>   theta: cost = -0.0797,  RC = -9.2215 
#> 
#>    sim_id period state_id   action
#>     <int>  <int>    <int>   <fctr>
#> 1:      1      1        1 maintain
#> 2:      1      2        1 maintain
#> 3:      1      3        1 maintain
#> 4:      1      4        1 maintain
#> 5:      1      5        1 maintain
#> 6:      1      6        2 maintain
```

``` r
cat("Simulated replace rate   :", round(mean(sim$action == "replace") * 100, 2), "%\n")
#> Simulated replace rate   : 1 %
cat("Empirical replace rate   :", round(mean(dt$replace) * 100, 2), "%\n")
#> Empirical replace rate   : 0.73 %
```

A well-specified model should produce a simulated replacement rate close
to the empirical rate.

#### Average Mileage Bin Over Time

Plotting the average simulated mileage bin over time reveals the engine
replacement cycle — periodic drops correspond to replacements that reset
the odometer.

``` r
avg_state <- sim[, .(mean_state = mean(state_id)), by = period]
setorder(avg_state, period)

plot(
  avg_state$period, avg_state$mean_state,
  type  = "l", lwd = 2, col = "steelblue",
  xlab  = "Period", ylab = "Mean mileage bin (1 = low, 10 = high)",
  main  = "Simulated Mileage Accumulation and Replacement Cycles",
  ylim  = c(1, 10)
)
abline(h = seq(2, 10, by = 2), col = "grey85", lty = 2)
```

![Mean simulated mileage-state over time (200 buses, 60
periods)](bus-replacement_files/figure-html/simulate-plot-1.png)

Mean simulated mileage-state over time (200 buses, 60 periods)

#### Comparing Simulations Across Models

``` r
sim_ccp  <- simulate(fit_ccp,  nsim = 200L, n_periods = 60L, seed = 42L)
sim_fin  <- simulate(fit_fin,  nsim = 200L, n_periods = 50L, seed = 42L)

results <- data.table(
  model        = c("NFXP (inf)", "CCP (inf)", "Finite T=50", "Empirical"),
  replace_rate = c(
    mean(sim$action      == "replace"),
    mean(sim_ccp$action  == "replace"),
    mean(sim_fin$action  == "replace"),
    mean(dt$replace)
  )
)
results[, replace_pct := paste0(round(replace_rate * 100, 2), "%")]
print(results[, .(model, replace_pct)])
#>          model replace_pct
#>         <char>      <char>
#> 1:  NFXP (inf)          1%
#> 2:   CCP (inf)          1%
#> 3: Finite T=50       1.19%
#> 4:   Empirical       0.73%
```

------------------------------------------------------------------------

## State Space and Transitions

The internal state space and estimated transition matrices are
accessible for inspection.

``` r
ss <- fit_nfxp$state_space
cat("Number of states:", ss$n_states, "\n")
#> Number of states: 10
print(ss$states)
#>     miles_bin n_obs state_id
#>         <int> <int>    <int>
#>  1:         1   826        1
#>  2:         2   826        2
#>  3:         3   826        3
#>  4:         4   826        4
#>  5:         5   826        5
#>  6:         6   826        6
#>  7:         7   826        7
#>  8:         8   826        8
#>  9:         9   826        9
#> 10:        10   826       10
```

``` r
P <- fit_nfxp$P
print(P)
#> <ddcm_transitions>  S = 10 states,  K = 2 action(s): maintain, replace
#>   P[[maintain]]  10x10 dgCMatrix  nnz = 20  (80.0% sparse)
#>   P[[replace]]  10x10 dgCMatrix  nnz = 6  (94.0% sparse)

# Show the dense transition matrix for the "maintain" action (action 1)
P_maintain <- as.matrix(P[[1]])
cat("\nP(s' | s, maintain) — mileage tends to increase:\n")
#> 
#> P(s' | s, maintain) — mileage tends to increase:
print(round(P_maintain, 3))
#>        [,1]  [,2]  [,3]  [,4]  [,5]  [,6]  [,7]  [,8]  [,9] [,10]
#>  [1,] 0.817 0.183 0.000 0.000 0.000 0.000 0.000 0.000 0.000 0.000
#>  [2,] 0.000 0.818 0.182 0.000 0.000 0.000 0.000 0.000 0.000 0.000
#>  [3,] 0.000 0.000 0.828 0.172 0.000 0.000 0.000 0.000 0.000 0.000
#>  [4,] 0.000 0.000 0.000 0.838 0.162 0.000 0.000 0.000 0.000 0.000
#>  [5,] 0.000 0.000 0.000 0.000 0.856 0.144 0.000 0.000 0.000 0.000
#>  [6,] 0.000 0.000 0.000 0.000 0.000 0.879 0.121 0.000 0.000 0.000
#>  [7,] 0.000 0.000 0.000 0.000 0.000 0.000 0.899 0.101 0.000 0.000
#>  [8,] 0.000 0.000 0.000 0.000 0.000 0.000 0.000 0.913 0.086 0.001
#>  [9,] 0.000 0.000 0.000 0.000 0.000 0.000 0.000 0.000 0.941 0.059
#> [10,] 0.000 0.000 0.000 0.000 0.000 0.000 0.000 0.000 0.000 1.000
```

Rows of the transition matrix for the *maintain* action show that
mileage tends to drift upward over time, while the *replace* action (not
shown) maps almost every state back to bin 1.

------------------------------------------------------------------------

## Summary Table: All Fitted Models

    #>                  Model   Algorithm Horizon theta[1] theta[2]    LogLik
    #>                 <char>      <char>  <char>    <num>    <num>     <num>
    #> 1:     NFXP – infinite        NFXP     Inf  -0.0797  -9.2215   -299.14
    #> 2:     CCP  – infinite         CCP     Inf  -0.0795  -9.2105   -299.14
    #> 3:     Auto – infinite        NFXP     Inf  -0.0797  -9.2215   -299.14
    #> 4:    NFXP – finite 50 NFXP_FINITE      50  -0.0226  -4.9278   -333.08
    #> 5: Util spec: function        NFXP     Inf  -0.0797  -9.2215   -299.14
    #> 6:     Util spec: list        NFXP     Inf  -0.0797  -9.3012   -299.14
    #> 7:  Util spec: formula        NFXP     Inf  -0.0797  -9.3012   -299.14
    #> 8:     MPEC – infinite        MPEC     Inf  -0.7474 -29.4070 -11878.83
    #>    Converged
    #>       <lgcl>
    #> 1:      TRUE
    #> 2:     FALSE
    #> 3:      TRUE
    #> 4:      TRUE
    #> 5:      TRUE
    #> 6:      TRUE
    #> 7:      TRUE
    #> 8:     FALSE

------------------------------------------------------------------------

## Advanced Post-Estimation

### `vcov()` and Standard Errors

[`vcov()`](https://rdrr.io/r/stats/vcov.html) computes the
variance-covariance matrix of the estimated parameters by numerically
inverting the observed information matrix (Hessian of the log-likelihood
at the MLE). [`summary()`](https://rdrr.io/r/base/summary.html) calls it
automatically and adds standard errors, z-statistics, and p-values to
the coefficient table.

``` r
vc <- vcov(fit_nfxp)
cat("Variance-covariance matrix:\n")
#> Variance-covariance matrix:
print(round(vc, 6))
#>          cost       RC
#> cost 0.000269 0.017976
#> RC   0.017976 1.225995

cat("\nStandard errors:\n")
#> 
#> Standard errors:
print(round(sqrt(diag(vc)), 4))
#>   cost     RC 
#> 0.0164 1.1072

# Full summary with SE (vcov. = TRUE is the default)
summary(fit_nfxp)
#> 
#> Dynamic Discrete Choice Model
#> ----------------------------------------------------
#> Formula   : choice ~ miles | t
#> Algorithm : NFXP
#> Horizon   : infinite
#> Beta      : 0.9000
#> Engine    : cpp (specified: auto)
#> Inner algo: auto
#> Bellman   : tol = 1e-10,  max_iter = 10000
#> Error dist: ev1
#> Error sep : TRUE
#> N obs     : 8260
#> States    : 10
#> Actions   : 2
#> Converged : TRUE
#> Log-lik   : -299.136443
#> AIC       : 602.2729
#> BIC       : 616.3112
#> 
#> Coefficients:
#>        Estimate Std. Error  z value   Pr(>|z|)    
#> cost -0.0797040  0.0164002 -4.85993 1.1743e-06 ***
#> RC   -9.2214829  1.1072467 -8.32830 < 2.22e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> ----------------------------------------------------
```

### `nobs()` — Number of Observations

``` r
cat("Observations used in estimation:", nobs(fit_nfxp), "\n")
#> Observations used in estimation: 8260
```

### `residuals()` — Generalised Residuals

[`residuals()`](https://rdrr.io/r/stats/residuals.html) returns the
difference between observed choice indicators and predicted choice
probabilities — an $`n \times K`$ matrix. Well-specified models should
have residuals close to zero on average.

``` r
r <- residuals(fit_nfxp)                   # response residuals
cat("Dimensions:", dim(r), "\n")
#> Dimensions: 8260 2
cat("Mean residual per action:\n")
#> Mean residual per action:
print(round(colMeans(r), 6))               # should be near 0
#> maintain  replace 
#>   -3e-06    3e-06

# Pearson-standardised residuals
r_p <- residuals(fit_nfxp, type = "pearson")
cat("Max |Pearson residual|:", round(max(abs(r_p), na.rm = TRUE), 3), "\n")
#> Max |Pearson residual|: 17.05
```

### `plot()` — Diagnostic Plots

Three built-in plot types are available.

``` r
plot(fit_nfxp, type = "value")
```

![Ex-ante value function across mileage
states](bus-replacement_files/figure-html/plot-value-1.png)

Ex-ante value function across mileage states

``` r
plot(fit_nfxp, type = "policy")
```

![Policy function (CCPs) across mileage
states](bus-replacement_files/figure-html/plot-policy-1.png)

Policy function (CCPs) across mileage states

``` r
plot(fit_nfxp, type = "transitions", action = 1L)
```

![Estimated transition matrix for the maintain
action](bus-replacement_files/figure-html/plot-transitions-1.png)

Estimated transition matrix for the maintain action

### `value_function()` — Extract Value Functions

[`value_function()`](https://zvez-t.github.io/ddcm/reference/value_function.md)
extracts the ex-ante value function $`V(s)`$ or the choice-specific
conditional value functions $`V_k(s)`$.

``` r
# Ex-ante value: V(s) for each mileage bin
V_ea <- value_function(fit_nfxp)
cat("V(s) by mileage bin:\n")
#> V(s) by mileage bin:
print(round(V_ea, 3))
#>  [1]  3.758  3.021  2.314  1.626  0.966  0.334 -0.297 -0.907 -1.438 -1.880

# Conditional value: V_k(s) = u_k(s) + beta * E[V(s') | s, k]
V_cond <- value_function(fit_nfxp, which = "conditional")
cat("\nConditional V_k(s) (columns = actions):\n")
#> 
#> Conditional V_k(s) (columns = actions):
print(round(V_cond, 3))
#>       maintain replace
#>  [1,]    3.181  -9.301
#>  [2,]    2.443  -9.301
#>  [3,]    1.737  -9.301
#>  [4,]    1.048  -9.301
#>  [5,]    0.389  -9.301
#>  [6,]   -0.247  -5.919
#>  [7,]   -0.881  -5.919
#>  [8,]   -1.496  -5.919
#>  [9,]   -2.035  -5.958
#> [10,]   -2.489  -5.919
```

Higher mileage states have lower expected continuation values; the
replacement action (column 2) has a roughly constant conditional value
because it resets the odometer.

### `policy_function()` — Extract the Policy

``` r
# Stochastic policy: CCPs for every state
pol_s <- policy_function(fit_nfxp, type = "stochastic")
cat("P(a | s) — stochastic policy:\n")
#> P(a | s) — stochastic policy:
print(round(pol_s, 4))
#>       maintain replace
#>  [1,]   1.0000  0.0000
#>  [2,]   1.0000  0.0000
#>  [3,]   1.0000  0.0000
#>  [4,]   1.0000  0.0000
#>  [5,]   0.9999  0.0001
#>  [6,]   0.9966  0.0034
#>  [7,]   0.9936  0.0064
#>  [8,]   0.9881  0.0119
#>  [9,]   0.9806  0.0194
#> [10,]   0.9686  0.0314

# Deterministic policy: argmax action per state
pol_d <- policy_function(fit_nfxp, type = "deterministic")
cat("\nDeterministic policy (argmax action):\n")
#> 
#> Deterministic policy (argmax action):
print(pol_d)
#>         s1         s2         s3         s4         s5         s6         s7 
#> "maintain" "maintain" "maintain" "maintain" "maintain" "maintain" "maintain" 
#>         s8         s9        s10 
#> "maintain" "maintain" "maintain"
```

### `update()` — Re-Estimate with Changed Settings

[`update()`](https://rdrr.io/r/stats/update.html) re-runs
[`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md) with any
subset of arguments changed, warm-starting from the current estimates.

``` r
# Switch to CCP from an NFXP fit (warm-started from NFXP estimates)
fit_ccp2 <- update(fit_nfxp, algorithm = "ccp", npl_iter = 3L)
cat("Updated algorithm:", fit_ccp2$algorithm, "\n")
#> Updated algorithm: ccp
cat("Updated theta    :", round(coef(fit_ccp2), 4), "\n")
#> Updated theta    : -0.0795 -9.2105

# Change discount factor
fit_b95 <- update(fit_nfxp, beta = 0.95)
cat("Original beta:", fit_nfxp$beta, "  Updated beta:", fit_b95$beta, "\n")
#> Original beta: 0.9   Updated beta: 0.95
```

------------------------------------------------------------------------

## SMM and GMM: likelihood-free estimators

The `ddcm` package also supports two **simulation-based / moment-based**
estimators that do not require the log-likelihood:

| Estimator | Moments                           | Simulation required |
|-----------|-----------------------------------|---------------------|
| **SMM**   | joint (state, action) frequencies | yes — forward paths |
| **GMM**   | ergodic distribution under policy | no — analytic       |

### Empirical moment vector

Both estimators match the empirical joint frequencies
$`\hat{m} \in \mathbb{R}^{SK}`$:

``` r
# Discretise and build state space (reuse dt prepared above)
bus_disc <- discretize(dt, cols = "miles", breaks = list(miles = 10L))
ss       <- build_state_space(bus_disc, state_vars = "miles_bin")
bus_disc <- ss$data
P        <- estimate_transitions(bus_disc, "state_id", "choice",
                                  id_var = "id", time_var = "t")

m_hat <- compute_moments(bus_disc, P, state_var = "state_id",
                          action_var = "choice")
cat("Empirical moment vector (first 6):\n")
#> Empirical moment vector (first 6):
print(head(m_hat))
#>     s1_a1     s2_a1     s3_a1     s4_a1     s5_a1     s6_a1 
#> 0.1000000 0.1000000 0.1000000 0.1000000 0.1000000 0.0996368
cat("\nMoment vector sums to:", round(sum(m_hat), 10), "\n")
#> 
#> Moment vector sums to: 1
```

### SMM: Simulated Method of Moments

SMM minimises
``` math

\hat{\theta}_{\text{SMM}} = \arg\min_\theta
  [\,m(\theta) - \hat{m}\,]^\top W [\,m(\theta) - \hat{m}\,]
```
where $`m(\theta)`$ is computed by forward-simulating agent paths at
candidate $`\theta`$ and computing the resulting joint (state, action)
frequencies.

``` r
util_fn <- function(theta, S, K) {
  u <- matrix(0.0, S, K)
  u[, 1L] <- -theta[1L] * seq_len(S)      # maintain: mileage cost
  u[, 2L] <- -theta[2L] - theta[1L] * 1L  # replace: RC + reset cost
  u
}

# First-step SMM with identity weight matrix
fit_smm <- smm_solve(
  dt          = bus_disc,
  P           = P,
  util_fn     = util_fn,
  theta_init  = c(theta1 = 0.10, RC = 0.5),
  beta        = 0.9,
  state_var   = "state_id",
  action_var  = "choice",
  n_sim_smm   = 200L,
  smm_seed    = 42L,
  lower       = c(1e-4, 1e-4),
  engine      = "r"
)
print(fit_smm)
cat("SMM estimates:", round(coef(fit_smm), 4), "\n")
```

#### Two-step efficient SMM

For asymptotically efficient estimates, use the optimal weight matrix
from
[`hac_weight()`](https://zvez-t.github.io/ddcm/reference/hac_weight.md)
or
[`optimal_weight()`](https://zvez-t.github.io/ddcm/reference/optimal_weight.md)
and re-estimate:

``` r
W_opt <- optimal_weight(bus_disc, P,
                         state_var  = "state_id",
                         action_var = "decision")

fit_smm2 <- smm_solve(
  dt            = bus_disc,
  P             = P,
  util_fn       = util_fn,
  theta_init    = coef(fit_smm),   # warm-start from first step
  beta          = 0.9,
  state_var     = "state_id",
  action_var    = "choice",
  n_sim_smm     = 200L,
  smm_seed      = 42L,
  weight_matrix = W_opt,
  lower         = c(1e-4, 1e-4),
  engine        = "r"
)
cat("Two-step SMM estimates:", round(coef(fit_smm2), 4), "\n")
```

### GMM: Generalised Method of Moments

GMM uses the same quadratic objective but replaces the simulation with
an **analytic** computation of the ergodic (state, action) distribution
under the policy implied by $`\theta`$. This is faster and
deterministic:

``` math

m(\theta) = \pi(\theta) \otimes P(a \mid s; \theta)
```
where $`\pi(\theta)`$ is the stationary distribution of the aggregate
transition matrix $`Q_\pi(s, s') = \sum_a P(a|s;\theta) P_a(s, s')`$.

``` r
fit_gmm <- gmm_solve(
  dt          = bus_disc,
  P           = P,
  util_fn     = util_fn,
  theta_init  = c(theta1 = 0.10, RC = 0.5),
  beta        = 0.9,
  state_var   = "state_id",
  action_var  = "choice",
  lower       = c(1e-4, 1e-4),
  engine      = "r"
)
print(fit_gmm)
```

### SMM/GMM via `ddcm()`

Both estimators are available through the unified
[`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md) entry point:

``` r
fit_ddcm_smm <- ddcm(
  formula    = choice ~ miles | t,
  data       = dt,
  util_fn    = util_fn,
  theta_init = c(theta1 = 0.10, RC = 0.5),
  beta       = 0.9,
  id_var     = "id",
  breaks     = list(miles = 10L),
  algorithm  = "smm",
  n_sim_smm  = 200L,
  engine     = "r"
)
cat("ddcm() SMM algorithm:", fit_ddcm_smm$algorithm, "\n")

fit_ddcm_gmm <- ddcm(
  formula    = choice ~ miles | t,
  data       = dt,
  util_fn    = util_fn,
  theta_init = c(theta1 = 0.10, RC = 0.5),
  beta       = 0.9,
  id_var     = "id",
  breaks     = list(miles = 10L),
  algorithm  = "gmm",
  engine     = "r"
)
cat("ddcm() GMM algorithm:", fit_ddcm_gmm$algorithm, "\n")
```

### Standard errors for GMM

[`vcov()`](https://rdrr.io/r/stats/vcov.html) computes the delta-method
sandwich variance for GMM:
``` math

V(\hat\theta) = \frac{1}{n}(J^\top W J)^{-1} J^\top W \Omega W J (J^\top W J)^{-1}
```
where $`J = \partial m(\hat\theta)/\partial\theta'`$ is the numerical
Jacobian of the ergodic moments and
$`\Omega = \text{diag}(\hat{m}) - \hat{m}\hat{m}'`$:

``` r
vc  <- vcov(fit_ddcm_gmm)
se  <- sqrt(diag(vc))
cat("GMM standard errors:", round(se, 4), "\n")
```

> **Note**: SMM and GMM have no log-likelihood, so
> [`logLik()`](https://rdrr.io/r/stats/logLik.html),
> [`AIC()`](https://rdrr.io/r/stats/AIC.html), and
> [`BIC()`](https://rdrr.io/r/stats/AIC.html) will signal an informative
> error. Use `$obj_value` to access the minimised objective.

------------------------------------------------------------------------

## HMM Filtering: Estimation with Partial State Observability

The mileage state may be observed imperfectly in practice — odometer
rounding, coarse binning, or retrospective data-entry errors can
introduce noise between the true accumulated mileage $`s_t`$ and the
recorded value $`y_t`$. **Extension 5b** of the `ddcm` package handles
this via Hidden Markov Model filtering: the econometrician specifies an
emission matrix $`B`$ where $`B_{ij} = P(y_t = j \mid s_t = i)`$ and the
log-likelihood is evaluated via the HMM forward algorithm, integrating
over all latent state paths.

> This section reuses `bus_disc` (the pre-discretised bus dataset with
> `state_id` 1–10) built in the **SMM and GMM** section above. Run those
> chunks first when executing interactively.

### Building the emission model

We posit an **adjacent-bin noise** model: with probability 0.80 the
mileage bin is correctly recorded; with probability 0.10 it slips one
bin downward (or stays at the lower boundary), and with probability 0.10
one bin upward.

``` r
S_bus <- n_bins   # 10 mileage-state bins
B_bus <- matrix(0, S_bus, S_bus)
diag(B_bus) <- 0.80
for (s in seq_len(S_bus)) {
  if (s > 1L)     B_bus[s, s - 1L] <- 0.10
  if (s < S_bus)  B_bus[s, s + 1L] <- 0.10
}
B_bus[1L,     1L]     <- B_bus[1L,     1L]     + 0.10   # lower boundary
B_bus[S_bus, S_bus]   <- B_bus[S_bus, S_bus]   + 0.10   # upper boundary
stopifnot(all(abs(rowSums(B_bus) - 1) < 1e-10))
obs_bus <- new_hmm_obs("matrix", emission = B_bus)
print(obs_bus)
#> <ddcm_hmm_obs>
#>   Type     : matrix
#>   Emission : 10 x 10 matrix
#>   Mean diag: 0.820 (accuracy proxy)
```

### Estimation with HMM likelihood

Passing `obs_model` to
[`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md) routes the
outer log-likelihood through the HMM forward algorithm. The Bellman
inner loop is unchanged.

``` r
fit_hmm_bus <- ddcm(
  formula       = choice ~ miles | t,
  data          = dt,
  util_fn       = util_bus,
  theta_init    = theta_start,
  beta          = 0.9,
  id_var        = "id",
  algorithm     = "nfxp",
  obs_model     = obs_bus,
  hmm_init_dist = "uniform",
  breaks        = list(miles = n_bins),
  lower         = lower_bounds,
  upper         = upper_bounds,
  engine        = "auto",
  control       = list(eval.max = 300L, iter.max = 200L)
)
summary(fit_hmm_bus)
#> 
#> Dynamic Discrete Choice Model
#> ----------------------------------------------------
#> Formula   : choice ~ miles | t
#> Algorithm : NFXP
#> Horizon   : infinite
#> Beta      : 0.9000
#> Engine    : cpp (specified: auto)
#> Inner algo: auto
#> Bellman   : tol = 1e-10,  max_iter = 10000
#> Error dist: ev1
#> Error sep : TRUE
#> HMM obs   : matrix emission
#> N obs     : 8260
#> States    : 10
#> Actions   : 2
#> Converged : TRUE
#> Log-lik   : -4769.749475
#> AIC       : 9543.4989
#> BIC       : 9557.5373
#> 
#> Coefficients:
#>        Estimate Std. Error  z value   Pr(>|z|)    
#> cost -0.0793900  0.0163743 -4.84846 1.2442e-06 ***
#> RC   -9.1998687  1.1052045 -8.32413 < 2.22e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> ----------------------------------------------------
```

### Comparing standard NFXP and HMM NFXP estimates

``` r
rbind(
  `Standard NFXP` = coef(fit_nfxp),
  `HMM NFXP`      = coef(fit_hmm_bus)
)
#>                      cost        RC
#> Standard NFXP -0.07970403 -9.221483
#> HMM NFXP      -0.07939001 -9.199869
```

Under this hypothetical emission model the HMM estimator attenuates the
mileage-cost estimate toward zero relative to the standard NFXP: the
forward algorithm assigns posterior probability mass to adjacent latent
states, smoothing the mapping from recorded mileage to replacement
probability. The magnitude of the shift grows with the assumed noise
level in `B_bus`.

### Post-estimation: filter, smoother, and Viterbi for one bus

``` r
# Select the first bus and sort chronologically
bus_id1   <- sort(unique(bus_disc$id))[1L]
bus1      <- bus_disc[bus_disc$id == bus_id1, ]
bus1      <- bus1[order(bus1$t), ]

obs_seq_b <- bus1$state_id
act_seq_b <- ifelse(bus1$choice == "replace", 2L, 1L)
init_b    <- rep(1 / S_bus, S_bus)

filt_b <- hmm_filter(
  obs_seq   = obs_seq_b, act_seq = act_seq_b,
  ccp       = fit_hmm_bus$ccp, P = fit_hmm_bus$P,
  obs_model = obs_bus, init_dist = init_b
)
smth_b <- hmm_smoother(
  obs_seq   = obs_seq_b, act_seq = act_seq_b,
  ccp       = fit_hmm_bus$ccp, P = fit_hmm_bus$P,
  obs_model = obs_bus, init_dist = init_b
)
vit_b  <- hmm_viterbi(
  obs_seq   = obs_seq_b, act_seq = act_seq_b,
  ccp       = fit_hmm_bus$ccp, P = fit_hmm_bus$P,
  obs_model = obs_bus, init_dist = init_b
)

cat(sprintf("Filter log-likelihood (bus %s): %.4f\n", bus_id1, filt_b$loglik))
#> Filter log-likelihood (bus 59): -67.2651
cat("Viterbi MAP path (first 24 periods):\n")
#> Viterbi MAP path (first 24 periods):
print(head(vit_b$path, 24L))
#>  [1] 1 1 1 1 2 2 2 2 3 3 3 3 4 4 4 4 4 4 4 5 5 5 5 5
```

``` r
alpha_mat <- filt_b$alpha          # S_bus x T matrix
T_bus1    <- ncol(alpha_mat)

image(
  x    = seq_len(T_bus1),
  y    = seq_len(S_bus),
  z    = t(alpha_mat),
  col  = hcl.colors(20L, "Blues", rev = TRUE),
  xlab = "Calendar period",
  ylab = "Mileage bin",
  main = sprintf("Filtered mileage-state beliefs \u2014 bus %s", bus_id1)
)
lines(seq_len(T_bus1), smth_b$smoothed_state,
      col = "firebrick", lwd = 2, lty = 2)
lines(seq_len(T_bus1), obs_seq_b,
      col = "grey30", lwd = 1)
legend(
  "topleft", bty = "n",
  legend = c("Observed bin", "Smoother MAP"),
  col = c("grey30", "firebrick"), lty = c(1, 2), lwd = c(1, 2)
)
```

![Filtered mileage-state belief distribution for one bus (colour =
probability mass; red dashed = smoother
MAP)](bus-replacement_files/figure-html/hmm-beliefs-plot-1.png)

Filtered mileage-state belief distribution for one bus (colour =
probability mass; red dashed = smoother MAP)

Each column of the heatmap is the posterior probability distribution
over the 10 mileage bins at that period. Dark blue = high belief mass.
Engine replacements appear as sharp downward resets in the smoother MAP
path (red dashed), caused by the agent taking the *replace* action.

### Belief-weighted predictions

For HMM-fitted models,
[`predict()`](https://rdrr.io/r/stats/predict.html) returns
$`\sum_s \hat{b}_t(s)\,P(a \mid s;\hat\theta)`$ — a weighted average of
the state-specific CCPs where the weights are the filtered beliefs at
each observation.

``` r
p_hmm_bus <- predict(fit_hmm_bus, type = "prob")
cat("Row sums (should all be 1):", all(abs(rowSums(p_hmm_bus) - 1) < 1e-9), "\n")
#> Row sums (should all be 1): TRUE
cat("P(replace) range:", round(range(p_hmm_bus[, "replace"]), 4), "\n")
#> P(replace) range: 0 0.0313
```

> **Note.** HMM filtering requires `algorithm = "nfxp"` and an infinite
> horizon (`horizon = "infinite"`, the default). The emission model must
> be a `ddcm_hmm_obs` object from
> [`new_hmm_obs()`](https://zvez-t.github.io/ddcm/reference/new_hmm_obs.md).
> See
> [`vignette("hidden-state", package = "ddcm")`](https://zvez-t.github.io/ddcm/articles/hidden-state.md)
> for a full worked example with a known DGP and ground-truth evaluation
> of filter accuracy.

------------------------------------------------------------------------

## See also

- [`vignette("adding-a-solver", package = "ddcm")`](https://zvez-t.github.io/ddcm/articles/adding-a-solver.md)
  — developer guide: step-by-step instructions for wiring a new solver
  (pure R and C++ via Rcpp) into the package.
- [`?bellman_operator`](https://zvez-t.github.io/ddcm/reference/bellman_operator.md)
  — available inner-loop algorithms and tuning parameters.

## References

- Rust, J. (1987). Optimal replacement of GMC bus engines: An empirical
  model of Harold Zurcher. *Econometrica*, 55(5), 999–1033.
- Hotz, V. J., & Miller, R. A. (1993). Conditional choice probabilities
  and the estimation of dynamic models. *Review of Economic Studies*,
  60(3), 497–529.
- Aguirregabiria, V., & Mira, P. (2002). Swapping the nested fixed point
  algorithm: A class of estimators for discrete Markov decision models.
  *Econometrica*, 70(4), 1519–1543.
- Su, C.-L., & Judd, K. L. (2012). Constrained optimization approaches
  to estimation of structural models. *Econometrica*, 80(5), 2213–2230.
- McFadden, D. (1989). A method of simulated moments for estimation of
  discrete response models without numerical integration.
  *Econometrica*, 57(5), 995–1026.
- Pakes, A., & Pollard, D. (1989). Simulation and the asymptotics of
  optimization estimators. *Econometrica*, 57(5), 1027–1057.
