# Estimate a DDC model via Simulated Method of Moments (SMM)

Implements the \*\*Simulated Method of Moments\*\* (SMM) estimator for
dynamic discrete choice models (McFadden 1989, Pakes & Pollard 1989).

At each candidate parameter vector \\\theta\\ the solver:

1.  Solves the Bellman equation to obtain the optimal CCP \\P(a \mid
    s;\theta)\\.

2.  Simulates \\R\\ agent paths of length \\T\\ from the ergodic
    distribution under those CCPs.

3.  Computes simulated moments \\m(\theta)\\ (joint state-action
    frequencies from the simulated panel).

4.  Returns the weighted distance \\\[m(\theta) - \hat{m}\]^\top W\\
    \[m(\theta) - \hat{m}\]\\.

The outer optimiser is \[stats::optim()\] with the L-BFGS-B method.

## Usage

``` r
smm_solve(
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

A \`"ddcm_smm"\` object — a list with elements:

- \`theta\`:

  Estimated parameter vector.

- \`loglik\`:

  \`NA_real\_\` (SMM has no likelihood).

- \`V\`:

  Value function vector at \\\hat\theta\\.

- \`ccp\`:

  Conditional choice probability matrix at \\\hat\theta\\.

- \`converged\`:

  Logical convergence flag.

- \`obj_value\`:

  Minimised SMM objective value.

- \`moments_hat\`:

  Empirical moment vector \\\hat{m}\\.

- \`moments_model\`:

  Model moment vector \\m(\hat\theta)\\.

- \`weight_matrix\`:

  Weight matrix \\W\\ used.

- \`optimizer\`:

  Raw \`optim\` output.

- \`S\`:

  Number of states.

- \`K\`:

  Number of actions.

- \`n_sim_smm\`:

  Agents simulated per evaluation.

- \`smm_seed\`:

  Random seed used.

## See also

\[gmm_solve()\], \[compute_moments()\], \[hac_weight()\], \[ddcm()\]
