# Simulate panel paths under draw-specific non-separable utilities

Forward-simulates agent paths by drawing a latent shock vector in each
period, evaluating the utility for every action at that shock
realisation, and selecting the utility-maximising action.

## Usage

``` r
simulate_path_nonsep(
  P,
  util_fn,
  theta,
  beta,
  V,
  nsim = 100L,
  n_periods = 50L,
  start_state = NULL,
  shock_process = NULL,
  seed = NULL,
  action_levels = NULL,
  return_shocks = FALSE
)
```

## Arguments

- P:

  A \`ddcm_transitions\` object.

- util_fn:

  Utility function. Either the standard \`function(theta, S, K)\`
  deterministic utility, or a non-separable closure \`function(theta, S,
  K, shocks)\` returning an \`S x K x R\` array.

- theta:

  Structural parameter vector.

- beta:

  Discount factor.

- V:

  Value function used to form continuation values.

- nsim:

  Positive integer. Number of agents to simulate.

- n_periods:

  Positive integer. Number of periods.

- start_state:

  Optional integer vector of starting states.

- shock_process:

  Optional shock-process specification. When \`NULL\`, a default iid
  Normal process is used.

- seed:

  Optional integer seed.

- action_levels:

  Optional action labels.

- return_shocks:

  Logical. If \`TRUE\`, the returned table includes one \`shock\_\<k\>\`
  column per action dimension.

## Value

A \`data.table\` with columns \`sim_id\`, \`period\`, \`state_id\`, and
\`action\`, plus \`shock\_\<k\>\` columns when \`return_shocks = TRUE\`.
