# Simulate (theta, summary-statistic) training pairs for SBI

Draws \`n_simulations\` parameter vectors from the prior, re-solves the
Bellman equation for each, simulates a synthetic panel, and computes
summary statistics. The resulting dataset is the training corpus for
\[ddcm_sbi()\].

## Usage

``` r
sbi_simulate(
  dgp,
  prior,
  n_simulations = 500L,
  n_agents = 200L,
  n_periods = 60L,
  burn_in = 50L,
  summary_stats_fn = NULL,
  action_var = "action",
  state_var = "state_id",
  seed = NULL,
  verbose = FALSE
)
```

## Arguments

- dgp:

  A \`"ddcm_dgp"\` object created by \[new_dgp()\]. May be solved or
  unsolved; \[solve_dgp()\] is called automatically for each sampled
  theta.

- prior:

  A list of \[make_prior()\] objects, one per parameter. Must cover
  every name in \`names(dgp\$theta)\`.

- n_simulations:

  Positive integer. Number of (theta, data) pairs to draw. Default
  \`500L\`.

- n_agents:

  Positive integer. Agents per simulated panel. Default \`200L\`.

- n_periods:

  Positive integer. Periods per agent per simulation. Default \`60L\`.

- burn_in:

  Non-negative integer. Burn-in periods per agent. Default \`50L\`.

- summary_stats_fn:

  Optional function with signature \`function(dt, n_states, action_var,
  state_var, action_levels)\` returning a numeric vector. Defaults to
  \[compute_summary_stats()\].

- action_var:

  Character scalar. Action column name. Default \`"action"\`.

- state_var:

  Character scalar. State column name. Default \`"state_id"\`.

- seed:

  Optional integer seed for reproducibility.

- verbose:

  Logical. Print progress. Default \`FALSE\`.

## Value

An object of class \`"ddcm_sbi_simdata"\` with fields:

- \`thetas\`:

  Numeric matrix \\n\_\text{sim} \times p\\ of sampled parameters.

- \`stats\`:

  Numeric matrix \\n\_\text{sim} \times d\\ of summary statistics.

- \`param_names\`:

  Names of the \`p\` parameters.

- \`n_states\`:

  Number of states.

- \`n_actions\`:

  Number of actions.

- \`action_levels\`:

  Action level labels.

- \`action_var\`,\`state_var\`:

  Column names used.

## See also

\[ddcm_sbi()\], \[compute_summary_stats()\]
