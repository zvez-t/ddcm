# Nested Fixed Point solver with HMM likelihood (internal)

Same interface as \[nfxp_solve()\] but the outer log-likelihood is
computed via the HMM forward algorithm instead of the standard CCP
log-likelihood. Called by \[ddcm_solve_infinite()\] when \`obs_model\`
is non-null.

## Usage

``` r
nfxp_solve_hmm(
  dt,
  P,
  util_fn,
  theta_init,
  beta,
  state_var = "state_id",
  action_var,
  obs_model,
  id_var = NULL,
  time_var = NULL,
  hmm_init_dist = "uniform",
  lower = -Inf,
  upper = Inf,
  control = list(),
  opts = bellman_opts()
)
```

## Arguments

- dt:

  Data table with state and action columns.

- P:

  \`ddcm_transitions\` object.

- util_fn:

  Utility function.

- theta_init:

  Starting parameter values.

- beta:

  Discount factor.

- state_var:

  Name of the observed-state column (1-indexed state ids).

- action_var:

  Name of the action column.

- obs_model:

  A \`"ddcm_hmm_obs"\` object.

- id_var:

  Agent id column name (or \`NULL\` for single sequence).

- time_var:

  Time column name (or \`NULL\`).

- hmm_init_dist:

  Initial state distribution specification.

- lower, upper:

  Parameter bounds.

- control:

  \`nlminb\` control list.

- opts:

  A \[bellman_opts()\] object bundling all Bellman tuning parameters
  (tolerance, iterations, algorithm, engine, error distribution).

## Value

S3 object of class \`"ddcm_nfxp"\` (same as \[nfxp_solve()\]).
