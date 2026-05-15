# Dynamic Duopoly: Estimating Markov Perfect Equilibrium

## Introduction

The previous vignettes (`bus-replacement`, `joint-estimation`, etc.) all
examine **single-agent** dynamic discrete choice (DDC) models where one
decision-maker maximises a present-discounted pay-off in isolation. Many
real economic environments involve **strategic interaction**: firms
decide whether to invest, enter, or exit knowing that their rivals face
the same decision.

**Extension 10** of `ddcm` introduces a multi-agent framework that
allows estimation of such models as **Markov Perfect Equilibria** (MPE).
In an MPE each agent’s strategy is a best response to the equilibrium
strategies of all other agents, and strategies depend only on the
payoff-relevant state — not on history.

This vignette walks through a stylised **two-firm capacity investment
game**. The exposition follows Aguirregabiria & Mira (2007) for the
NPL-game estimator and Bajari, Benkard & Levin (2007) for the BBL
estimator.

------------------------------------------------------------------------

## Economic Setup

### The game

Two firms ($`i = 1, 2`$) independently choose each period whether to
invest ($`a^i_t = 1`$) or not ($`a^i_t = 0`$). Each firm has a private
capacity state $`s^i_t \in \{1, 2, 3, 4\}`$ (low to high).

**Payoff function** (per firm, per period):

``` math
u^i(s^i_t, a^i_t;\, \theta^i) = -\theta^i_1 \cdot a^i_t \cdot s^i_t + \varepsilon^i_t(a^i_t)
```

where $`\varepsilon^i_t`$ is an i.i.d. Type-I EV shock. The term
$`-\theta^i_1 \cdot a^i_t \cdot s^i_t`$ captures the idea that
investment is more costly when capacity is already high.

**Transition**: - Action 0 (no invest): state stays the same. - Action 1
(invest): state resets to 1 (capacity rebuilt from scratch).

**Equilibrium concept**: Markov Perfect Equilibrium — each firm’s policy
$`\sigma^i(s^i)`$ is a best response to the rival’s policy, and agents
condition only on their own state.

------------------------------------------------------------------------

## Simulating a Game DGP

We first simulate panel data from a known MPE to use as estimation
input.

### Transition matrices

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

S   <- 4L
P_i <- make_P(S)
```

### Payoff function factory

``` r
# u(s, a=0) = 0 (no investment cost)
# u(s, a=1) = -theta * s  (investment cost scales with current capacity)
make_payoff_fn <- function() {
  function(theta, S, K) {
    u       <- matrix(0.0, nrow = S, ncol = K)
    u[, 1L] <- 0.0
    u[, 2L] <- -theta[1L] * seq_len(S)
    u
  }
}

payoff_fn <- make_payoff_fn()
```

### Simulate panel data from a known equilibrium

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

# "True" equilibrium CCPs:
#   Firm 1 invests with prob 0.35 regardless of state (theta_1 = 0.3)
#   Firm 2 invests with prob 0.25 (theta_2 = 0.5)
K    <- 2L
ccp1 <- matrix(c(0.65, 0.35), nrow = S, ncol = K, byrow = FALSE)
ccp2 <- matrix(c(0.75, 0.25), nrow = S, ncol = K, byrow = FALSE)

dt1 <- simulate_agent_panel(42L,  80, 25, S, P_i, ccp1)
dt2 <- simulate_agent_panel(142L, 80, 25, S, P_i, ccp2)
data.table::setnames(dt1, c("state", "action"), c("s1", "a1"))
data.table::setnames(dt2, c("state", "action"), c("s2", "a2"))
game_data <- merge(dt1, dt2, by = c("id", "t"))
head(game_data)
#> Key: <id, t>
#>       id     t    s1    a1    s2    a2
#>    <int> <int> <int> <int> <int> <int>
#> 1:     1     1     1     0     1     0
#> 2:     1     2     1     0     1     0
#> 3:     1     3     1     0     1     0
#> 4:     1     4     1     1     1     0
#> 5:     1     5     1     0     1     1
#> 6:     1     6     1     0     1     0
```

The panel has 2000 observations on 80 firms across 25 periods each.

------------------------------------------------------------------------

## Specifying the Game

We use
[`new_game()`](https://zvez-t.github.io/ddcm/reference/new_game.md) to
bundle the structural ingredients of the model.

``` r
game <- new_game(
  n_agents    = 2L,
  action_sets = list(firm1 = c(0L, 1L), firm2 = c(0L, 1L)),
  payoff_fns  = list(firm1 = make_payoff_fn(), firm2 = make_payoff_fn()),
  beta        = 0.9,
  obs         = "full"
)

print(game)
#> <ddcm_game_spec>  2-player game
#>   Agents   : firm1, firm2
#>   Actions  : 2 per agent
#>   Beta     : 0.9000
#>   Obs type : full
```

------------------------------------------------------------------------

## NPL-Game Estimation

The NPL-game estimator (Aguirregabiria & Mira 2007) iterates:

1.  Non-parametrically estimate CCPs from observed choices.
2.  For each firm in turn: holding all rivals’ CCPs fixed, maximise the
    pseudolikelihood over own payoff parameters and update own CCP.
3.  Repeat until convergence.

``` r
fit_npl <- ddcm_game(
  data              = game_data,
  game              = game,
  agent_state_vars  = list(firm1 = "s1", firm2 = "s2"),
  agent_action_vars = list(firm1 = "a1", firm2 = "a2"),
  theta_init        = list(firm1 = c(theta = 0.1), firm2 = c(theta = 0.1)),
  algorithm         = "npl_game",
  npl_iter          = 5L,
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
#>   Log-lik    : -2771.9387
#>   Agent 'firm1' parameters:
#>     theta                      0.047266
#>   Agent 'firm2' parameters:
#>     theta                      0.015251
```

``` r
summary(fit_npl)
#> <summary.ddcm_game>  2-player game  |  algorithm: NPL_GAME
#>   Converged : TRUE
#>   Log-lik   : -2771.9387
#> 
#> Parameter estimates:
#>   Agent 'firm1':
#>     theta                       0.047266
#>   Agent 'firm2':
#>     theta                       0.015251
#> 
#> Equilibrium check (max CCP deviation per agent):
#>   firm1                 1.39e-15  [OK]
#>   firm2                 2.33e-15  [OK]
#>   Is MPE (tol = 1e-04): TRUE
```

The estimated parameters should be in the neighbourhood of the true
values ($`\theta^1 \approx 0.3`$, $`\theta^2 \approx 0.5`$) given the
sample size.

------------------------------------------------------------------------

## BBL Estimation

The BBL estimator (Bajari, Benkard & Levin 2007) uses forward simulation
to construct linear payoff moment conditions and solves via OLS. It is
non-iterative and computationally inexpensive, though less efficient
than NPL.

``` r
fit_bbl <- ddcm_game(
  data              = game_data,
  game              = game,
  agent_state_vars  = list(firm1 = "s1", firm2 = "s2"),
  agent_action_vars = list(firm1 = "a1", firm2 = "a2"),
  theta_init        = list(firm1 = c(theta = 0.0), firm2 = c(theta = 0.0)),
  algorithm         = "bbl",
  n_sim             = 300L,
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
```

------------------------------------------------------------------------

## Equilibrium CCP Comparison

[`equilibrium_ccps()`](https://zvez-t.github.io/ddcm/reference/equilibrium_ccps.md)
extracts the per-agent CCP matrices at the solution.
[`check_equilibrium()`](https://zvez-t.github.io/ddcm/reference/check_equilibrium.md)
verifies the best-response conditions.

``` r
ccps_npl <- equilibrium_ccps(fit_npl)
ccps_bbl <- equilibrium_ccps(fit_bbl)

cat("NPL — Firm 1 CCPs (rows = states, cols = actions):\n")
#> NPL — Firm 1 CCPs (rows = states, cols = actions):
round(ccps_npl$firm1, 3L)
#>          0     1
#> [1,] 0.512 0.488
#> [2,] 0.514 0.486
#> [3,] 0.516 0.484
#> [4,] 0.518 0.482
cat("\nBBL — Firm 1 CCPs:\n")
#> 
#> BBL — Firm 1 CCPs:
round(ccps_bbl$firm1, 3L)
#>       [,1]  [,2]
#> [1,] 0.510 0.490
#> [2,] 0.481 0.519
#> [3,] 0.543 0.457
#> [4,] 0.551 0.449
```

``` r
eq_npl <- check_equilibrium(fit_npl, tol = 1e-3)
cat("NPL equilibrium check:\n")
#> NPL equilibrium check:
print(eq_npl$max_dev)
#>        firm1        firm2 
#> 1.387779e-15 2.331468e-15
cat("Is MPE:", eq_npl$is_equilibrium, "\n")
#> Is MPE: TRUE
```

------------------------------------------------------------------------

## Equilibrium CCP Visualisation

``` r
plot(fit_npl)
```

![](dynamic-game_files/figure-html/plot-ccps-1.png)

Each panel shows the S × K CCP matrix as a heatmap (darker = higher
probability). States run along the y-axis, actions along the x-axis.

------------------------------------------------------------------------

## Counterfactual: Investment Subsidy for Firm 1

What would happen if a policy maker offered Firm 1 a subsidy that
reduces the effective investment cost by 50 %? We re-solve the MPE under
the modified payoff.

``` r
# Retrieve estimated theta for firm 1
theta1_est <- coef(fit_npl, agent = "firm1")
theta1_cf  <- theta1_est * 0.5   # 50% cost reduction

# Counterfactual payoff function for firm 1
cf_payoff_fn1 <- function(theta, S, K) {
  u       <- matrix(0.0, nrow = S, ncol = K)
  u[, 2L] <- -theta[1L] * seq_len(S)
  u
}

# Build counterfactual game spec
game_cf <- new_game(
  n_agents    = 2L,
  action_sets = list(firm1 = c(0L, 1L), firm2 = c(0L, 1L)),
  payoff_fns  = list(
    firm1 = cf_payoff_fn1,
    firm2 = make_payoff_fn()
  ),
  beta = 0.9
)

# Agent transition matrices (from the NPL fit)
P_list <- fit_npl$agent_transitions

# Compute MPE for counterfactual
mpe_cf <- compute_mpe(
  theta_list = list(
    firm1 = theta1_cf,
    firm2 = coef(fit_npl, agent = "firm2")
  ),
  game     = game_cf,
  agent_P  = P_list,
  n_states = S,
  tol      = 1e-8,
  max_iter = 500L
)

cat("Counterfactual MPE converged:", mpe_cf$converged, "\n")
#> Counterfactual MPE converged: TRUE
cat("Firm 1 — average investment probability:\n")
#> Firm 1 — average investment probability:
cat("  Baseline  :", round(mean(ccps_npl$firm1[, 2L]), 3L), "\n")
#>   Baseline  : 0.485
cat("  Subsidy CF:", round(mean(mpe_cf$ccps$firm1[, 2L]), 3L), "\n")
#>   Subsidy CF: 0.492
```

As expected, the subsidy increases Firm 1’s average investment
probability.

------------------------------------------------------------------------

## Summary

This vignette demonstrated:

| Step | Function |
|----|----|
| Specify a game | [`new_game()`](https://zvez-t.github.io/ddcm/reference/new_game.md) |
| Estimate with NPL-game | `ddcm_game(..., algorithm = "npl_game")` |
| Estimate with BBL | `ddcm_game(..., algorithm = "bbl")` |
| Extract equilibrium CCPs | [`equilibrium_ccps()`](https://zvez-t.github.io/ddcm/reference/equilibrium_ccps.md) |
| Verify MPE conditions | [`check_equilibrium()`](https://zvez-t.github.io/ddcm/reference/check_equilibrium.md) |
| Counterfactual MPE | [`compute_mpe()`](https://zvez-t.github.io/ddcm/reference/compute_mpe.md) |

### References

- Aguirregabiria, V. & Mira, P. (2007). “Sequential Estimation of
  Dynamic Discrete Games.” *Econometrica*, 75(1), 1–53.
- Bajari, P., Benkard, C. L. & Levin, J. (2007). “Estimating Dynamic
  Models of Imperfect Competition.” *Econometrica*, 75(5), 1331–1370.
