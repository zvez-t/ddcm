# Draw latent shocks for non-separable and correlated-error models

Generates latent shock draws for four common processes: iid shocks,
correlated multivariate Normal shocks, serially correlated AR(1) shocks,
and persistent finite-mixture latent types.

## Usage

``` r
draw_shocks(
  n_draws,
  n_actions,
  n_periods = 1L,
  process = c("iid", "correlated", "ar1", "latent_types"),
  dist = c("normal", "ev1"),
  sigma = 1,
  rho = 0,
  corr = NULL,
  type_weights = NULL,
  type_means = NULL,
  type_sds = NULL,
  antithetic = TRUE,
  quasi = FALSE,
  seed = NULL,
  return_types = FALSE
)
```

## Arguments

- n_draws:

  Positive integer. Number of independent draw paths.

- n_actions:

  Positive integer. Number of actions / shock dimensions.

- n_periods:

  Positive integer. Number of time periods per draw path. Default \`1L\`
  returns current-period draws only.

- process:

  Character. One of \`"iid"\`, \`"correlated"\`, \`"ar1"\`, or
  \`"latent_types"\`.

- dist:

  Character. Base innovation family: \`"normal"\` (default) or
  \`"ev1"\`. Correlated and AR(1) processes currently require
  \`"normal"\`.

- sigma:

  Positive numeric scale parameter. Default \`1.0\`.

- rho:

  Numeric scalar in (-1, 1). AR(1) persistence parameter. Used when
  \`process = "ar1"\`.

- corr:

  Optional \`n_actions x n_actions\` correlation matrix. Used when
  \`process = "correlated"\` or \`"ar1"\`.

- type_weights:

  Numeric vector of mixture weights. Used when \`process =
  "latent_types"\`.

- type_means:

  Numeric matrix with one row per latent type and one column per action.
  Used when \`process = "latent_types"\`.

- type_sds:

  Numeric vector of type-specific standard deviations. Length 1 or
  number of types. Used when \`process = "latent_types"\`.

- antithetic:

  Logical. Use antithetic variates when possible. Default \`TRUE\`.

- quasi:

  Logical. Use a simple quasi-Monte Carlo quantile grid instead of
  pseudo-random draws. Default \`FALSE\`.

- seed:

  Optional integer seed for reproducibility.

- return_types:

  Logical. When \`TRUE\`, latent-type draws attach the sampled type id
  vector as an attribute.

## Value

\* If \`n_periods = 1L\`, a numeric matrix with \`n_draws\` rows and
\`n_actions\` columns. \* Otherwise, a numeric array with dimensions
\`c(n_draws, n_periods, n_actions)\`.

The return value carries attributes \`shock_process\` and, for
latent-type draws when \`return_types = TRUE\`, \`type_id\`.
