# Run a repeated generate-and-estimate Monte Carlo study

For each replication, generates a fresh synthetic panel from \`dgp\`
using \[simulate_dgp()\], then runs every estimator in \`estimators\` on
the generated data via \[ddcm()\]. Collects the parameter estimates,
log- likelihoods, and convergence flags for summary comparison.

## Usage

``` r
monte_carlo_study(
  dgp,
  n_reps = 100L,
  estimators = list(nfxp = list(algorithm = "nfxp"), ccp = list(algorithm = "ccp")),
  n_agents = 200L,
  n_periods = 60L,
  burn_in = 50L,
  seed = 42L,
  theta_init = NULL,
  verbose = TRUE,
  ...
)
```

## Arguments

- dgp:

  A \`"ddcm_dgp"\` object (must be solved; \[solve_dgp()\] is called
  automatically if needed).

- n_reps:

  Positive integer. Number of Monte Carlo replications. Default
  \`100L\`.

- estimators:

  A named list. Each element is itself a named list of arguments to
  override in the \[ddcm()\] call for that estimator. At minimum you
  must specify \`algorithm\` (and possibly a misspecified \`beta\` or
  \`util_fn\`). Arguments not overridden take their value from \`dgp\`
  or the shared defaults. Example: “\`r estimators = list( nfxp =
  list(algorithm = "nfxp"), ccp = list(algorithm = "ccp"), wrong_beta =
  list(algorithm = "nfxp", beta = 0.95) ) “\`

- n_agents:

  Positive integer. Agents per synthetic panel. Default \`200L\`.

- n_periods:

  Positive integer. Periods per agent. Default \`60L\`.

- burn_in:

  Non-negative integer. Burn-in periods before recording. Default
  \`50L\`.

- seed:

  Integer base seed. Replication \\r\\ uses \`set.seed(seed + r)\`.
  Default \`42L\`.

- theta_init:

  Named numeric starting values for \`ddcm()\`. Defaults to
  \`dgp\$theta\` (the true values – an informative but non-cheating
  start since the data are stochastic).

- verbose:

  Logical. Print progress across replications. Default \`TRUE\`.

- ...:

  Additional \`ddcm()\` arguments applied to \*\*all\*\* estimators
  (e.g. \`bellman_tol\`, \`control\`). Per-estimator entries in
  \`estimators\` take precedence.

## Value

An object of class \`"ddcm_mc_study"\` with elements:

- \`results\`:

  \`data.table\` with one row per (rep, estimator, parameter): columns
  \`rep\`, \`estimator\`, \`param\`, \`true_value\`, \`estimate\`,
  \`bias\`, \`loglik\`, \`converged\`.

- \`dgp\`:

  The (possibly solved) DGP object.

- \`estimators\`:

  The \`estimators\` list.

- \`n_reps\`:

  Number of completed replications.

- \`n_agents\`, \`n_periods\`:

  Simulation design dimensions.

## See also

\[new_dgp()\], \[solve_dgp()\], \[simulate_dgp()\], \[perturb_dgp()\],
\[summary.ddcm_mc_study()\]
