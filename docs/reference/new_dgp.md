# Declare a structural DGP for synthetic data generation

Creates a named, validated structural Data-Generating Process (DGP)
specification from primitives: a utility function, true parameters,
transition law, discount factor, and error distribution. The DGP is
\*not\* solved until \[solve_dgp()\] is called; this keeps construction
cheap.

## Usage

``` r
new_dgp(
  util_fn,
  theta,
  transitions,
  beta,
  error_dist = "ev1",
  initial_dist = "ergodic",
  obs_design = NULL,
  error_sep = TRUE,
  n_sim_draws = 500L,
  shock_process = NULL,
  state_space = NULL
)
```

## Arguments

- util_fn:

  Per-period flow utility. The same three specification styles accepted
  by \[ddcm()\] are supported:

  Function

  :   \`function(theta, S, K)\` returning an S x K numeric matrix. This
      is the most natural form for structural DGPs.

  Formula

  :   A single formula (e.g. \`~ 0 + state_id\`). Requires
      \`state_space\` to be provided.

  Named list of per-action formulas

  :   e.g. \`list(maintain = ~ 0 + state_id, replace = ~ 1)\`. Requires
      \`state_space\`.

- theta:

  Named numeric vector of structural parameters – the "ground truth"
  used to generate data.

- transitions:

  A \`ddcm_transitions\` object (as returned by
  \[estimate_transitions()\]) or a named list of \\S \times S\\ matrices
  (sparse or dense), one per action.

- beta:

  Discount factor in \[0, 1).

- error_dist:

  Character scalar or \[make_error_dist()\] object. Controls the
  private-information shock distribution. Default \`"ev1"\`.

- initial_dist:

  Initial-state distribution used by \[simulate_dgp()\]. One of
  \`"ergodic"\` (default, draws from the CCP-induced stationary
  distribution), \`"uniform"\` (uniform over states), or a numeric
  probability vector of length S.

- obs_design:

  Optional named list specifying an observation-layer transformation
  applied to latent trajectories when \[simulate_dgp()\] is called. See
  \[simulate_dgp()\] for supported fields: \`measurement_error\`,
  \`action_misclass\`, \`missing_rate\`, \`unmodelled_hetero\`.

- error_sep:

  Logical. \`TRUE\` (default) assumes additive-separable utility.
  \`FALSE\` activates the non-separable Monte Carlo Bellman path.

- n_sim_draws:

  Positive integer. Simulation draws used by the non-separable Bellman
  path. Default \`500L\`.

- shock_process:

  Optional shock-process specification used when \`error_sep = FALSE\`.

- state_space:

  Optional list returned by \[build_state_space()\], required only when
  \`util_fn\` is a formula or named list of formulas. When \`util_fn\`
  is a plain function, \`state_space\` is ignored.

## Value

An unsolved object of class \`"ddcm_dgp"\`. Call \[solve_dgp()\] to
populate \`\$V\`, \`\$ccp\`, and \`\$stationary_dist\`.

## See also

\[solve_dgp()\], \[simulate_dgp()\], \[perturb_dgp()\],
\[monte_carlo_study()\], \[as_dgp()\]

## Examples

``` r
if (FALSE) { # \dontrun{
# Bus-replacement DGP: 10 mileage states, 2 actions.
P_maintain <- Matrix::bandSparse(10, 10, k = 1,       # always advance
  diagonals = list(c(rep(0.7, 9)), c(rep(0.3, 9))))
P_maintain[10, 10] <- 1
P_replace  <- Matrix::sparseMatrix(1:10, rep(1L, 10), dims = c(10, 10))
P_list <- list(maintain = P_maintain, replace = P_replace)

util_bus <- function(theta, S, K) {
  cbind(theta["cost"] * seq_len(S), rep(theta["cost"] + theta["RC"], S))
}

dgp <- new_dgp(
  util_fn    = util_bus,
  theta      = c(cost = -0.08, RC = -9.0),
  transitions = P_list,
  beta       = 0.9
)

dgp <- solve_dgp(dgp)
syn <- simulate_dgp(dgp, n_agents = 200, n_periods = 60)
} # }
```
