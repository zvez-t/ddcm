# Draw posterior samples from a trained SBI model

Computes summary statistics from the observed dataset \`dt\`,
standardises them using the training-time statistics, and draws
\`n_samples\` samples from the amortised posterior \\q\_\phi(\theta \mid
T(\mathbf{x}\_\text{obs}))\\.

## Usage

``` r
sbi_predict(
  fit,
  dt,
  n_samples = 1000L,
  action_var = NULL,
  state_var = NULL,
  seed = NULL
)
```

## Arguments

- fit:

  A \`"ddcm_sbi"\` object returned by \[ddcm_sbi()\].

- dt:

  The observed dataset. Must have state and action columns matching
  those used during training.

- n_samples:

  Positive integer. Number of posterior draws. Default \`1000L\`.

- action_var:

  Character scalar. Action column name; defaults to \`fit\$action_var\`.

- state_var:

  Character scalar. State column name; defaults to \`fit\$state_var\`.

- seed:

  Optional integer seed.

## Value

A numeric matrix of class \`"ddcm_sbi_samples"\` with dimensions
\`n_samples × p\`. Column names are the structural parameter names. Use
\`colMeans()\` for the posterior mean, \`apply(..., 2, quantile)\` for
credible intervals.

## See also

\[ddcm_sbi()\], \[sbi_simulate()\]

## Examples

``` r
if (FALSE) { # \dontrun{
if (requireNamespace("torch", quietly = TRUE) &&
    isTRUE(tryCatch({ torch::torch_tensor(1); TRUE }, error = function(e) FALSE))) {
  # (after training fit via ddcm_sbi())
  draws <- sbi_predict(fit, obs_data, n_samples = 1000L)
  round(colMeans(draws), 3)
}
} # }
```
