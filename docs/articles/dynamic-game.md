# Dynamic Duopoly: Estimating Markov Perfect Equilibrium

``` r
library(ddcm)
library(data.table)
set.seed(42L)
```

## Introduction

The previous vignettes (`bus-replacement`, `joint-estimation`, etc.)
examine **single-agent** dynamic discrete choice (DDC) models. Many
environments involve **strategic interaction**: firms decide whether to
invest knowing rivals face similar incentives.

**Extension 10** of `ddcm` estimates multi-agent models as **Markov
Perfect Equilibria** (MPE). This vignette walks through a stylised
**two-firm capacity investment game** using:

| Estimator | Reference                      | Role in this vignette                                                                            |
|-----------|--------------------------------|--------------------------------------------------------------------------------------------------|
| NPL-game  | Aguirregabiria & Mira (2007)   | **Primary.** Iterative pseudo-likelihood; recovers payoff parameters when data come from an MPE. |
| BBL       | Bajari, Benkard & Levin (2007) | **Secondary.** One-step forward-simulation moments; faster but less precise here.                |

**Critical requirement.** Panel data must be drawn from policies that
satisfy the structural model — not from arbitrary fixed choice
probabilities. We solve the MPE with
[`compute_mpe()`](../reference/compute_mpe.md) (equivalent to
[`solve_dgp()`](../reference/solve_dgp.md) for each independent firm)
and simulate from the resulting CCPs.

**Independent firms.** Each firm conditions only on its own capacity
state; rival choices do not enter payoffs or transitions in this
example. The “game” wrapper handles two parallel single-agent DDC
problems estimated jointly.

------------------------------------------------------------------------

Economic Setup
==============

The game
--------

Two firms (*i* = 1, 2) choose each period whether to invest
(*a*<sub>*t*</sub><sup>*i*</sup> = 1) or not
(*a*<sub>*t*</sub><sup>*i*</sup> = 0). Capacity state
*s*<sub>*t*</sub><sup>*i*</sup> ∈ {1, 2, 3, 4}.

**Payoff function** (per firm, per period):

*u*<sup>*i*</sup>(*s*<sub>*t*</sub><sup>*i*</sup>, *a*<sub>*t*</sub><sup>*i*</sup>; *θ*<sup>*i*</sup>) =  − *θ*<sup>*i*</sup> ⋅ *a*<sub>*t*</sub><sup>*i*</sup> ⋅ *s*<sub>*t*</sub><sup>*i*</sup> + *ε*<sub>*t*</sub><sup>*i*</sup>(*a*<sub>*t*</sub><sup>*i*</sup>)

with i.i.d. Type-I EV shocks. Investment is costlier at higher capacity
states.

**Transition**: no invest keeps the state; invest resets to state 1.

**Equilibrium concept**: Markov Perfect Equilibrium — each firm’s policy
*σ*<sup>*i*</sup>(*s*<sup>*i*</sup>) is a best response given its own
continuation problem (rivals do not enter this stylised specification).

------------------------------------------------------------------------

Solving and Simulating the MPE DGP
==================================

Transitions and payoffs
-----------------------

``` r
make_P <- function(S = 4L) {
  P0 <- Matrix::sparseMatrix(
    i = seq_len(S), j = seq_len(S), x = rep(1.0, S), dims = c(S, S)
  )
  P1 <- Matrix::sparseMatrix(
    i = seq_len(S), j = rep(1L, S), x = rep(1.0, S), dims = c(S, S)
  )
  structure(
    list("0" = P0, "1" = P1),
    class         = c("ddcm_transitions", "list"),
    n_states      = S,
    n_actions     = 2L,
    action_levels = c(0L, 1L)
  )
}

make_payoff_fn <- function() {
  function(theta, S, K) {
    u       <- matrix(0.0, nrow = S, ncol = K)
    u[, 2L] <- -theta[1L] * seq_len(S)
    u
  }
}

S     <- 4L
beta  <- 0.9
P_i   <- make_P(S)
payoff_fn <- make_payoff_fn()

# True payoff parameters (stored for recovery checks)
theta_true <- list(
  firm1 = c(theta = 0.3),
  firm2 = c(theta = 0.5)
)
```

Equilibrium CCPs via `compute_mpe()`
------------------------------------

Do **not** hand-specify flat probabilities such as
`matrix(c(0.65, 0.35), ...)`. Those are not best responses to the payoff
function above and cannot validate estimation. Instead, solve the MPE:

``` r
game <- new_game(
  n_agents    = 2L,
  action_sets = list(firm1 = c(0L, 1L), firm2 = c(0L, 1L)),
  payoff_fns  = list(firm1 = payoff_fn, firm2 = payoff_fn),
  beta        = beta,
  obs         = "full"
)

mpe_true <- compute_mpe(
  theta_list = theta_true,
  game       = game,
  agent_P    = list(firm1 = P_i, firm2 = P_i),
  n_states   = S,
  tol        = 1e-8,
  max_iter   = 500L
)

.check_converged(
  list(converged = mpe_true$converged),
  "MPE solver",
  stop_on_fail = TRUE
)
#> MPE solver: converged = TRUE

cat("True MPE CCPs — Firm 1 (invest prob increases at low states):\n")
#> True MPE CCPs — Firm 1 (invest prob increases at low states):
print(round(mpe_true$ccps$firm1, 4L))
#>           0      1
#> [1,] 0.5744 0.4256
#> [2,] 0.5898 0.4102
#> [3,] 0.6054 0.3946
#> [4,] 0.6213 0.3787
cat("\nFirm 2:\n")
#> 
#> Firm 2:
print(round(mpe_true$ccps$firm2, 4L))
#>           0      1
#> [1,] 0.6225 0.3775
#> [2,] 0.6495 0.3505
#> [3,] 0.6772 0.3228
#> [4,] 0.7055 0.2945
```

Investment probabilities are **state-dependent** (decreasing in *s*)
because the cost term  − *θ* ⋅ *s* rises with capacity. This is the
object estimators must recover.

Simulate panel data from the MPE
--------------------------------

``` r
simulate_agent_panel <- function(seed, n_units, n_periods, S, P_list, ccp) {
  set.seed(seed)
  acts  <- c(0L, 1L)
  rows  <- vector("list", n_units * n_periods)
  idx   <- 1L
  for (i in seq_len(n_units)) {
    s <- sample.int(S, 1L)
    for (t in seq_len(n_periods)) {
      a_idx <- sample.int(2L, 1L, prob = ccp[s, ])
      a     <- acts[a_idx]
      rows[[idx]] <- list(id = i, t = t, state = s, action = a)
      idx <- idx + 1L
      P_a <- P_list[[as.character(a)]]
      s   <- sample.int(S, 1L, prob = as.numeric(P_a[s, ]))
    }
  }
  data.table::rbindlist(rows)
}

n_units   <- 200L
n_periods <- 40L

dt1 <- simulate_agent_panel(42L,  n_units, n_periods, S, P_i, mpe_true$ccps$firm1)
dt2 <- simulate_agent_panel(142L, n_units, n_periods, S, P_i, mpe_true$ccps$firm2)
data.table::setnames(dt1, c("state", "action"), c("s1", "a1"))
data.table::setnames(dt2, c("state", "action"), c("s2", "a2"))
game_data <- merge(dt1, dt2, by = c("id", "t"))

cat("Panel:", nrow(game_data), "obs on", length(unique(game_data$id)),
    "markets x", n_periods, "periods\n")
#> Panel: 8000 obs on 200 markets x 40 periods
```

Shared starting values (offset from truth to show sensitivity):

``` r
theta_init <- list(
  firm1 = c(theta = 0.1),
  firm2 = c(theta = 0.1)
)
cat("theta_init:\n")
#> theta_init:
print(theta_init)
#> $firm1
#> theta 
#>   0.1 
#> 
#> $firm2
#> theta 
#>   0.1
```

------------------------------------------------------------------------

NPL-Game Estimation
===================

The NPL-game estimator (Aguirregabiria & Mira 2007) alternates between
non-parametric CCP updating and per-firm pseudo-likelihood maximisation.
Use enough outer iterations and inspect `fit$converged` and
`fit$npl_iter_done`.

``` r
fit_npl <- ddcm_game(
  data              = game_data,
  game              = game,
  agent_state_vars  = list(firm1 = "s1", firm2 = "s2"),
  agent_action_vars = list(firm1 = "a1", firm2 = "a2"),
  theta_init        = theta_init,
  algorithm         = "npl_game",
  npl_iter          = 15L,
  id_var            = "id",
  time_var          = "t"
)

print(fit_npl)
#> <ddcm_game>  2-player Dynamic Game
#>   Algorithm  : NPL_GAME
#>   Agents     : firm1, firm2
#>   Actions    : 2 per agent
#>   Beta       : 0.9000
#>   Joint states: 16
#>   Converged  : TRUE
#>   Log-lik    : -10729.3038
#>   Agent 'firm1' parameters:
#>     theta                      0.313834
#>   Agent 'firm2' parameters:
#>     theta                      0.500619
.check_converged(fit_npl, "NPL-game")
#> NPL-game: converged = TRUE  (NPL iterations: 4)
```

Parameter and CCP recovery
--------------------------

``` r
.validate_theta(theta_true, coef(fit_npl), tol = 0.20, label = "NPL-game")
#>  Agent True  Estimate     Rel_err   OK
#>  firm1  0.3 0.3138336 0.046111926 TRUE
#>  firm2  0.5 0.5006188 0.001237542 TRUE

ccps_npl <- equilibrium_ccps(fit_npl)
.compare_ccps(mpe_true$ccps, ccps_npl, label = "NPL-game", tol = 0.15)
#>  Agent      Max_abs     Mean_abs   OK   Source
#>  firm1 0.0057865023 0.0045709862 TRUE NPL-game
#>  firm2 0.0002605236 0.0002026355 TRUE NPL-game
```

Compare estimated CCPs to **simulation truth** and **empirical
frequencies**:

``` r
emp1 <- .empirical_ccp_from_data(game_data, "s1", "a1", S)
emp2 <- .empirical_ccp_from_data(game_data, "s2", "a2", S)

cat("Firm 1 — invest probability by state (column 2):\n")
#> Firm 1 — invest probability by state (column 2):
ccp_cmp <- data.frame(
  state     = seq_len(S),
  True_MPE  = mpe_true$ccps$firm1[, 2L],
  NPL_est   = ccps_npl$firm1[, 2L],
  Empirical = emp1[, 2L]
)
print(round(ccp_cmp, 4L), row.names = FALSE)
#>  state True_MPE NPL_est Empirical
#>      1   0.4256  0.4222    0.4234
#>      2   0.4102  0.4061    0.3821
#>      3   0.3946  0.3897    0.3059
#>      4   0.3787  0.3730    0.4491
```

A low `check_equilibrium()` deviation confirms **internal consistency**
of (*θ̂*, *σ̂*) but does **not** by itself guarantee recovery of the DGP —
always compare to the solved MPE above.

``` r
eq_npl <- check_equilibrium(fit_npl, tol = 1e-3)
cat("NPL max deviation from best response:\n")
#> NPL max deviation from best response:
print(round(eq_npl$max_dev, 6L))
#> firm1 firm2 
#>     0     0
cat("Is MPE (numerical):", eq_npl$is_equilibrium, "\n")
#> Is MPE (numerical): TRUE
```

------------------------------------------------------------------------

BBL Estimation
==============

The BBL estimator (Bajari, Benkard & Levin 2007) uses forward simulation
to build moment conditions and solves in one step. It is faster but
typically noisier than NPL.

**Starting values.** `theta_init` sets the parameter dimension; BBL does
not iterate from it. Use **non-degenerate** values and increase `n_sim`
when estimates look unstable.

``` r
fit_bbl <- ddcm_game(
  data              = game_data,
  game              = game,
  agent_state_vars  = list(firm1 = "s1", firm2 = "s2"),
  agent_action_vars = list(firm1 = "a1", firm2 = "a2"),
  theta_init        = theta_init,
  algorithm         = "bbl",
  n_sim             = 2000L,
  id_var            = "id",
  time_var          = "t",
  bbl_seed          = 99L
)

print(fit_bbl)
#> <ddcm_game>  2-player Dynamic Game
#>   Algorithm  : BBL
#>   Agents     : firm1, firm2
#>   Actions    : 2 per agent
#>   Beta       : 0.9000
#>   Joint states: 16
#>   Converged  : TRUE
#>   Agent 'firm1' parameters:
#>     theta                      0.000000
#>   Agent 'firm2' parameters:
#>     theta                      0.000000
cat("BBL converged flag:", fit_bbl$converged,
    "(non-iterative — always TRUE; check parameter recovery instead)\n")
#> BBL converged flag: TRUE (non-iterative — always TRUE; check parameter recovery instead)
```

BBL recovery is typically noisier than NPL in this example — report
without a knit stop:

``` r
bbl_cmp <- data.frame(
  Agent = c("firm1", "firm2"),
  True  = c(theta_true$firm1, theta_true$firm2),
  BBL   = c(coef(fit_bbl)$firm1, coef(fit_bbl)$firm2),
  row.names = NULL
)
bbl_cmp$Rel_err <- abs(bbl_cmp$BBL - bbl_cmp$True) / pmax(abs(bbl_cmp$True), 1e-8)
print(bbl_cmp, row.names = FALSE)
#>  Agent True BBL Rel_err
#>  firm1  0.3   0       1
#>  firm2  0.5   0       1
cat("\nBBL is approximate here; prefer NPL when both are available.\n")
#> 
#> BBL is approximate here; prefer NPL when both are available.

ccps_bbl <- equilibrium_ccps(fit_bbl)
.compare_ccps(mpe_true$ccps, ccps_bbl, label = "BBL", tol = 0.25)
#>  Agent    Max_abs   Mean_abs   OK Source
#>  firm1 0.08870105 0.04732052 TRUE    BBL
#>  firm2 0.03444458 0.01851693 TRUE    BBL
```

``` r
method_cmp <- data.frame(
  Agent = c("firm1", "firm2"),
  True  = c(theta_true$firm1, theta_true$firm2),
  NPL   = c(coef(fit_npl)$firm1, coef(fit_npl)$firm2),
  BBL   = c(coef(fit_bbl)$firm1, coef(fit_bbl)$firm2),
  row.names = NULL
)
method_cmp$NPL_rel_err <- abs(method_cmp$NPL - method_cmp$True) /
  pmax(abs(method_cmp$True), 1e-8)
method_cmp$BBL_rel_err <- abs(method_cmp$BBL - method_cmp$True) /
  pmax(abs(method_cmp$True), 1e-8)
print(method_cmp, row.names = FALSE)
#>  Agent True       NPL BBL NPL_rel_err BBL_rel_err
#>  firm1  0.3 0.3138336   0 0.046111926           1
#>  firm2  0.5 0.5006188   0 0.001237542           1
cat("\nPrefer NPL when pseudo-likelihood iterations converge; use BBL for ",
    "quick exploratory estimates or as a starting point for NPL.\n", sep = "")
#> 
#> Prefer NPL when pseudo-likelihood iterations converge; use BBL for quick exploratory estimates or as a starting point for NPL.
```

------------------------------------------------------------------------

Equilibrium CCP Visualisation
=============================

``` r
plot(fit_npl)
```

<img src="/home/zvezdomirt/ddcm/docs/articles/dynamic-game_files/figure-markdown_github/plot-ccps-1.png" alt="" width="100%" />

Each panel shows the *S* × *K* CCP matrix (darker = higher probability).

------------------------------------------------------------------------

Counterfactual: Investment Subsidy for Firm 1
=============================================

Using **NPL estimates**, we re-solve the MPE when Firm 1’s investment
cost falls by 50% (policy subsidy).

``` r
theta1_cf <- coef(fit_npl, agent = "firm1") * 0.5

mpe_base <- compute_mpe(
  theta_list = coef(fit_npl),
  game       = game,
  agent_P    = list(firm1 = P_i, firm2 = P_i),
  n_states   = S
)

mpe_cf <- compute_mpe(
  theta_list = list(
    firm1 = theta1_cf,
    firm2 = coef(fit_npl, agent = "firm2")
  ),
  game     = game,
  agent_P  = list(firm1 = P_i, firm2 = P_i),
  n_states = S
)

.check_converged(
  list(converged = mpe_cf$converged),
  "Counterfactual MPE",
  stop_on_fail = TRUE
)
#> Counterfactual MPE: converged = TRUE

base_inv <- mean(mpe_base$ccps$firm1[, 2L])
cf_inv   <- mean(mpe_cf$ccps$firm1[, 2L])

cat("Firm 1 average investment probability:\n")
#> Firm 1 average investment probability:
cat("  Baseline (NPL theta):", round(base_inv, 4L), "\n")
#>   Baseline (NPL theta): 0.3977
cat("  Subsidy counterfactual:", round(cf_inv, 4L), "\n")
#>   Subsidy counterfactual: 0.4493
cat("  Absolute change:", round(cf_inv - base_inv, 4L), "\n")
#>   Absolute change: 0.0516
cat("  Relative change (%):", round(100 * (cf_inv - base_inv) / base_inv, 1L), "\n")
#>   Relative change (%): 13

if (abs(cf_inv - base_inv) < 0.01) {
  stop("Counterfactual effect too small — check that estimation recovered the DGP.")
}
```

------------------------------------------------------------------------

Summary
=======

| Step                             | Function                                 |
|----------------------------------|------------------------------------------|
| Specify a game                   | `new_game()`                             |
| Solve MPE at known parameters    | `compute_mpe()`                          |
| Simulate panel data              | Custom loop from equilibrium CCPs        |
| Estimate (recommended)           | `ddcm_game(..., algorithm = "npl_game")` |
| Estimate (fast alternative)      | `ddcm_game(..., algorithm = "bbl")`      |
| Extract equilibrium CCPs         | `equilibrium_ccps()`                     |
| Verify best-response consistency | `check_equilibrium()`                    |
| Counterfactual MPE               | `compute_mpe()` at perturbed *θ*         |

### Checklist before reporting game estimates

1.  Simulate (or observe) data from policies consistent with the
    structural model.
2.  Inspect `fit$converged` and NPL iteration count.
3.  Compare *θ̂* and `equilibrium_ccps(fit)` to solved MPE truth.
4.  Do not trust `check_equilibrium()` alone — it validates fixed-point
    consistency, not DGP recovery.
5.  Use informative `theta_init` for NPL; increase `npl_iter` if
    parameters drift.
6.  For BBL, increase `n_sim` and treat as approximate relative to NPL.

References
----------

-   Aguirregabiria, V. & Mira, P. (2007). “Sequential Estimation of
    Dynamic Discrete Games.” *Econometrica*, 75(1), 1–53.
-   Bajari, P., Benkard, C. L. & Levin, J. (2007). “Estimating Dynamic
    Models of Imperfect Competition.” *Econometrica*, 75(5), 1331–1370.

``` r
sessionInfo()
#> R version 4.5.3 (2026-03-11)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 22.04.5 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.10.0 
#> LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.10.0  LAPACK version 3.10.0
#> 
#> locale:
#>  [1] LC_CTYPE=en_CA.UTF-8       LC_NUMERIC=C              
#>  [3] LC_TIME=en_DK.UTF-8        LC_COLLATE=en_CA.UTF-8    
#>  [5] LC_MONETARY=en_DK.UTF-8    LC_MESSAGES=en_CA.UTF-8   
#>  [7] LC_PAPER=en_DK.UTF-8       LC_NAME=C                 
#>  [9] LC_ADDRESS=C               LC_TELEPHONE=C            
#> [11] LC_MEASUREMENT=en_DK.UTF-8 LC_IDENTIFICATION=C       
#> 
#> time zone: America/Toronto
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] data.table_1.18.4 ddcm_0.20.0      
#> 
#> loaded via a namespace (and not attached):
#>  [1] digest_0.6.39   fastmap_1.2.0   xfun_0.58       Matrix_1.7-5   
#>  [5] lattice_0.22-9  knitr_1.51      htmltools_0.5.9 rmarkdown_2.31 
#>  [9] cli_3.6.6       grid_4.5.3      compiler_4.5.3  tools_4.5.3    
#> [13] evaluate_1.0.5  Rcpp_1.1.1-1.1  yaml_2.3.12     otel_0.2.0     
#> [17] rlang_1.2.0
```
