# Update weight matrix using the efficient two-step GMM formula

Given an initial SMM/GMM fit, computes the efficient weight matrix
\\W^\* = \hat\Omega^{-1}\\ where \\\hat\Omega\\ is the variance of the
empirical moments, and returns it for use in a second-step
re-estimation.

## Usage

``` r
optimal_weight(
  dt,
  P,
  state_var = "state_id",
  action_var,
  time_var = NULL,
  bw = NULL
)
```

## Arguments

- dt:

  A \`data.table\` of observations.

- P:

  A \`ddcm_transitions\` object.

- state_var:

  Name of the integer state-id column.

- action_var:

  Name of the action column.

- time_var:

  Optional period column for Newey-West correction.

- bw:

  Bartlett bandwidth; \`NULL\` (default) = auto.

## Value

An \\SK \times SK\\ optimal weight matrix.
