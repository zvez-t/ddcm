# Finite-horizon DDC estimator via backward induction + MLE

Uses \[bellman_finite()\] as the inner solver inside a negative
log-likelihood minimisation. The outer optimiser is \[stats::nlminb()\].
Choice-specific value functions and CCPs vary across periods.

## Usage

``` r
ddcm_solve_finite(
  dt,
  P,
  util_fn,
  theta_init,
  beta,
  T,
  state_var,
  action_var,
  time_var,
  lower,
  upper,
  control,
  engine = "auto",
  error_dist = "ev1"
)
```

## Arguments

- dt:

  data.table with \`state_var\`, \`action_var\`, and \`time_var\`
  columns.

- P:

  A \`ddcm_transitions\` object.

- util_fn:

  Utility closure \`function(theta, S, K)\` returning an \\S \times K\\
  matrix of flow utilities.

- theta_init:

  Numeric starting values.

- beta:

  Discount factor.

- T:

  Integer horizon length (number of periods).

- state_var:

  Name of the state-id column.

- action_var:

  Name of the choice column.

- time_var:

  Name of the time/period column.

- lower, upper:

  Parameter bounds for \`nlminb\`.

- control:

  \`nlminb\` control list.

- engine:

  Compute engine, \`"auto"\`, \`"cpp"\`, or \`"r"\`.

## Value

A list with elements:

- \`theta\`:

  Estimated parameter vector.

- \`loglik\`:

  Maximised log-likelihood.

- \`V\`:

  S x T value function matrix.

- \`ccp\`:

  List of T S x K CCP matrices.

- \`optimizer\`:

  Raw \`nlminb\` output.

- \`converged\`:

  Logical convergence flag.
