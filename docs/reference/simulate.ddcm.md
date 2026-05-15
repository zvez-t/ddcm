# Forward-simulate agent trajectories from a fitted DDC model

Simulates \`nsim\` independent agents for \`n_periods\` periods by
drawing actions from the estimated CCPs and next states from the
estimated transition matrices.

## Usage

``` r
# S3 method for class 'ddcm'
simulate(
  object,
  nsim = 100L,
  seed = NULL,
  n_periods = 50L,
  start_state = NULL,
  shock_process = NULL,
  return_shocks = FALSE,
  ...
)
```

## Arguments

- object:

  A \`"ddcm"\` object.

- nsim:

  Positive integer. Number of agents/paths to simulate. Default
  \`100L\`.

- seed:

  Optional integer seed passed to \[set.seed()\] for reproducibility.

- n_periods:

  Positive integer. Number of time periods per agent. For finite-horizon
  models this is capped at the horizon length. Default \`50L\`.

- start_state:

  Optional integer vector of length \`nsim\` giving the initial state
  index (1-based) for each agent. If \`NULL\` (default), starting states
  are drawn uniformly from \`1:n_states\`.

- shock_process:

  Optional shock-process specification. When provided, simulation uses
  draw-specific latent shocks even if the fitted model was estimated
  under separable errors.

- return_shocks:

  Logical. If \`TRUE\`, one \`shock\_\<k\>\` column per action dimension
  is appended to the returned simulation table.

- ...:

  Ignored.

## Value

A \`data.table\` with \`nsim \* n_periods\` rows and columns:

- \`sim_id\`:

  Integer agent identifier (1 to \`nsim\`).

- \`period\`:

  Integer period (1 to \`n_periods\`).

- \`state_id\`:

  Integer state index at the start of the period.

- \`action\`:

  Action taken, labelled with the original action levels.

## Details

Transition rows that sum to zero (states never observed transitioning
under a particular action in the training data) fall back to a uniform
distribution over all states.
