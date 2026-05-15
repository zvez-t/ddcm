# Newey-West HAC weight matrix for SMM/GMM

Estimates the optimal \\(SK \times SK)\\ weight matrix as the
pseudo-inverse of the heteroscedasticity-and-autocorrelation-consistent
(HAC) variance-covariance matrix of the empirical moment vector
\\\hat{m}\\.

## Usage

``` r
hac_weight(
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

  Name of the integer state-id column. Default \`"state_id"\`.

- action_var:

  Name of the action column.

- time_var:

  Optional character. Name of a period/time column for Newey-West
  autocorrelation correction. \`NULL\` (default) uses the HC0
  (cross-sectional) estimator.

- bw:

  Bandwidth for the Bartlett kernel (number of lags). Default \`NULL\`
  auto-selects as \`floor(4 \* (n/100)^(2/9))\`.

## Value

An \\SK \times SK\\ positive semi-definite numeric matrix.

## Details

For independent observations the long-run variance reduces to \\\Omega =
\text{diag}(\hat{m}) - \hat{m}\hat{m}'\\ (standard multinomial
variance). A Newey-West correction (Bartlett kernel, bandwidth \`bw\`)
is applied for panel data when \`time_var\` is supplied.

The returned matrix is the \*\*weight matrix\*\* \\W = \hat\Omega^+\\
(pseudoinverse), not the variance-covariance itself. Pass it directly to
\`weight_matrix\` in \[smm_solve()\] or \[gmm_solve()\].
