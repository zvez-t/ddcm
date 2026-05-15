# Inject controlled assumption violations into a DGP

Returns a new \`"ddcm_dgp"\` object that is identical to \`dgp\` except
that its \`obs_design\` field is populated (or updated) with the
specified perturbations. When the returned DGP is passed to
\[simulate_dgp()\], the generated data will reflect the violations,
enabling misspecification experiments where the researcher estimates an
unperturbed structural model on data generated under the perturbed DGP.

## Usage

``` r
perturb_dgp(
  dgp,
  measurement_error = 0,
  action_misclass = NULL,
  missing_rate = 0,
  unmodelled_hetero = 0
)
```

## Arguments

- dgp:

  A \`"ddcm_dgp"\` object.

- measurement_error:

  Numeric in \[0, 1). Probability that a recorded state is shifted by
  +/-1. Default \`0\` (no perturbation).

- action_misclass:

  \\K \times K\\ numeric matrix or \`NULL\`. Row \\k\\ gives the
  conditional distribution of the observed action given the true action
  is \\k\\. \`NULL\` leaves the field unchanged.

- missing_rate:

  Numeric in \[0, 1). Per-observation dropout probability. Default
  \`0\`.

- unmodelled_hetero:

  Non-negative numeric. Standard deviation of iid Gaussian utility
  shifts generating agent-level heterogeneity in the true DGP. Default
  \`0\`.

## Value

A \`"ddcm_dgp"\` object identical to \`dgp\` except for the updated
\`obs_design\` field.

## See also

\[new_dgp()\], \[simulate_dgp()\], \[monte_carlo_study()\]

## Examples

``` r
if (FALSE) { # \dontrun{
dgp_clean   <- solve_dgp(my_dgp)
dgp_noisy   <- perturb_dgp(dgp_clean, measurement_error = 0.1)
syn_clean   <- simulate_dgp(dgp_clean,  n_agents = 300, n_periods = 60)
syn_noisy   <- simulate_dgp(dgp_noisy,  n_agents = 300, n_periods = 60)
} # }
```
