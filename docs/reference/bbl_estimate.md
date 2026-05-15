# BBL forward-simulation estimator for dynamic games

Implements the Bajari, Benkard & Levin (2007) estimator for dynamic
games.

Algorithm:

1.  Estimate equilibrium CCPs non-parametrically from the data (same
    empirical CCP as NPL initialisation).

2.  Forward-simulate payoffs from each state under the equilibrium
    policy and under a grid of deviation policies.

3.  Construct linear (in theta) moment conditions from the equilibrium
    inequalities: expected equilibrium payoff ≥ expected deviation
    payoff.

4.  Solve for theta via OLS on the stacked moment conditions.

## Usage

``` r
bbl_estimate(
  data,
  game,
  agent_ss,
  agent_P,
  agent_state_vars,
  agent_action_vars,
  theta_init,
  n_sim = 500L,
  lower = list(),
  upper = list(),
  seed = 42L
)
```

## Arguments

- data:

  A \`data.table\`.

- game:

  A \`ddcm_game_spec\`.

- agent_ss:

  Named list of \`ddcm_space\` objects.

- agent_P:

  Named list of \`ddcm_transitions\` objects.

- agent_state_vars:

  Named list of state variable column names.

- agent_action_vars:

  Named list of action column names.

- theta_init:

  Named list of starting parameter vectors (used only for
  dimensionality; BBL does not iterate from theta_init).

- n_sim:

  Number of forward-simulation draws. Default \`500L\`.

- lower, upper:

  Per-agent bounds (not used in OLS, but stored for reference in the
  returned object).

- seed:

  Random seed. Default \`42L\`.

## Value

A list with fields \`theta\`, \`ccps\`, \`loglik\` (\`NA\`),
\`converged\` (\`TRUE\` always — BBL is not iterative), \`bbl_moments\`.
