# Estimate a DDC model via Generalised Method of Moments (GMM)

Implements the \*\*Generalised Method of Moments\*\* (GMM) estimator
using analytic moment conditions based on the ergodic conditional choice
probability distribution — no forward simulation is required.

The moment conditions are: \$\$ m(\theta) - \hat{m} = 0 \$\$ where
\\m(\theta)\\ is the vector of joint (state, action) probabilities under
the ergodic distribution induced by the policy \\P(a \mid s;\theta)\\
(computed analytically from the stationary distribution), and
\\\hat{m}\\ is the empirical counterpart from the data.

## Usage

``` r
gmm_solve(
  dt,
  P,
  util_fn,
  theta_init,
  beta,
  state_var = "state_id",
  action_var,
  moments_fn = NULL,
  n_sim_smm = 200L,
  weight_matrix = NULL,
  smm_seed = 42L,
  lower = -Inf,
  upper = Inf,
  control = list(),
  opts = bellman_opts(),
  error_sep = TRUE,
  n_sim_draws = 500L,
  shock_process = NULL,
  approx_vf = NULL,
  state_features = NULL
)
```

## Arguments

- dt:

  A \`data.table\` of observations.

- P:

  A \`ddcm_transitions\` object.

- util_fn:

  Utility function \`function(theta, S, K)\` returning an \\S \times K\\
  matrix.

- theta_init:

  Numeric starting values.

- beta:

  Discount factor.

- state_var:

  Name of the state-id column (default \`"state_id"\`).

- action_var:

  Name of the action column.

- moments_fn:

  Optional function \`function(dt, P)\` returning a named numeric moment
  vector from a \`data.table\`. Default \`NULL\` uses joint (state,
  action) frequencies via \[compute_moments()\].

- n_sim_smm:

  Integer. Number of agents to simulate per candidate \\\theta\\.
  Default \`200L\`.

- weight_matrix:

  Optional \\(SK \times SK)\\ positive semi-definite weight matrix.
  Default \`NULL\` uses the identity matrix. Use \[hac_weight()\] or
  \[optimal_weight()\] to obtain the efficient weight.

- smm_seed:

  Integer random seed for the forward simulation. Default \`42L\`.

- lower, upper:

  Numeric. Parameter bounds passed to \`optim()\` (L-BFGS-B). Default
  \`±Inf\` (unconstrained).

- control:

  Named list of control options for \`optim()\`.

- opts:

  A \[bellman_opts()\] object bundling all Bellman tuning parameters
  (tolerance, iterations, algorithm, engine, error distribution, etc.).
  See \[bellman_opts()\] for full documentation and defaults.

- error_sep:

  Logical. \`FALSE\` activates the non-separable Monte Carlo Bellman
  path.

- n_sim_draws:

  Positive integer. Simulation draws used by the non-separable Bellman
  path.

- shock_process:

  Optional shock-process specification.

- approx_vf:

  Optional list produced by \[check_approx_vf()\] (or a raw spec that
  will be validated internally). When non-\`NULL\`, the inner Bellman
  fixed-point loop inside each objective evaluation is replaced by
  \[approx_bellman_iterate()\] using the supplied approximator settings.
  \`state_features\` must also be supplied. Not compatible with
  \`algorithm = "mpec"\`. Default \`NULL\` (exact VFI).

- state_features:

  Data frame with one row per state giving the features used by the
  approximator. Required when \`approx_vf\` is non-\`NULL\`. Default
  \`NULL\`.

## Value

A \`"ddcm_gmm"\` object with the same slots as \[smm_solve()\], plus:

- \`stationary_dist\`:

  Ergodic distribution \\\pi\\ at \\\hat\theta\\.

## See also

\[smm_solve()\], \[compute_moments()\], \[hac_weight()\], \[ddcm()\]
