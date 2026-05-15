# Generate synthetic panel data from a structural DGP

Forward-simulates \`n_agents\` independent agents over \`burn_in +
n_periods\` periods by drawing actions from the structural CCP and next
states from the structural transition matrices. An optional
observation-layer (\`obs_design\`) can inject measurement error, action
misclassification, or missing data to produce datasets that violate the
maintained assumptions of the structural estimator.

## Usage

``` r
simulate_dgp(
  dgp,
  n_agents = 200L,
  n_periods = 60L,
  burn_in = 50L,
  obs_design = NULL,
  seed = NULL,
  verbose = FALSE
)
```

## Arguments

- dgp:

  A \`"ddcm_dgp"\` object. If \`dgp\$solved == FALSE\`, \[solve_dgp()\]
  is called automatically.

- n_agents:

  Positive integer. Number of agents to simulate. Default \`200L\`.

- n_periods:

  Positive integer. Number of periods to record per agent (after
  burn-in). Default \`60L\`.

- burn_in:

  Non-negative integer. Number of periods to discard before recording
  begins (initialises the chain near its stationary distribution).
  Default \`50L\`.

- obs_design:

  Optional named list of observation-layer perturbations. Overrides
  \`dgp\$obs_design\` when non-\`NULL\`. Supported fields:

  \`measurement_error\`

  :   Numeric in \[0, 1). Each recorded state is shifted by +/-1 with
      this probability (bounded to \\\[1, S\]\\).

  \`action_misclass\`

  :   \\K \times K\\ matrix. Row \\k\\ gives the conditional
      distribution of the observed action given the true action is
      \\k\\.

  \`missing_rate\`

  :   Numeric in \[0, 1). Each agent-period row is independently dropped
      with this probability.

  \`unmodelled_hetero\`

  :   Numeric \\\geq 0\\. Standard deviation of iid Gaussian shocks
      added to each action's log-value before the action draw,
      generating agent-level preference heterogeneity not captured by
      the structural model.

- seed:

  Optional integer seed for reproducibility.

- verbose:

  Logical. Print simulation progress. Default \`FALSE\`.

## Value

A \`data.table\` with class \`c("ddcm_dgp_sim", "data.table",
"data.frame")\` and columns:

- \`agent_id\`:

  Integer agent identifier.

- \`period\`:

  Integer period (1 to \`n_periods\`).

- \`state_id\`:

  Integer true-state index (1 to S).

- \`action\`:

  True action label.

- \`obs_state_id\`:

  Observed state (may differ when \`measurement_error \> 0\`; otherwise
  equals \`state_id\`).

- \`obs_action\`:

  Observed action (may differ when \`action_misclass\` is supplied;
  otherwise equals \`action\`).

Rows with \`missing_rate \> 0\` are omitted entirely. The returned
object carries metadata as attributes: \`n_agents\`, \`n_periods\`,
\`theta\`, \`error_dist\`, \`obs_design\`.

## See also

\[new_dgp()\], \[solve_dgp()\], \[monte_carlo_study()\]
