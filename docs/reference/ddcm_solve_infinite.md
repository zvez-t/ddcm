# Route to the appropriate infinite-horizon solver

Wraps \[nfxp_solve()\] and \[ccp_solve()\] behind a common interface so
that \[ddcm()\] only needs to know which algorithm to use.

## Usage

``` r
ddcm_solve_infinite(
  dt,
  P,
  util_fn,
  theta_init,
  beta,
  algorithm,
  state_var,
  action_var,
  npl_iter,
  lower,
  upper,
  control,
  opts = bellman_opts(),
  V_init = NULL,
  mpec_tol = 1e-06,
  mpec_iter = 2000L,
  constraint_tol = 1e-06,
  grad_h = 1e-06,
  moments_fn = NULL,
  n_sim_smm = 200L,
  weight_matrix = NULL,
  smm_seed = 42L,
  error_sep = TRUE,
  n_sim_draws = 500L,
  shock_process = NULL,
  approx_vf = NULL,
  state_features = NULL,
  obs_model = NULL,
  hmm_init_dist = "uniform",
  id_var = NULL,
  time_var = NULL,
  transition_model = NULL,
  gamma_init = NULL,
  lower_gamma = -Inf,
  upper_gamma = Inf
)
```

## Arguments

- dt:

  data.table with state_var and action_var columns.

- P:

  ddcm_transitions object.

- util_fn:

  Utility closure \`function(theta, S, K)\`.

- theta_init:

  Numeric vector of starting values.

- beta:

  Discount factor.

- algorithm:

  Character, \`"nfxp"\` or \`"ccp"\`.

- state_var:

  Name of the state-id column in \`dt\`.

- action_var:

  Name of the action column in \`dt\`.

- npl_iter:

  NPL iterations (CCP only).

- lower, upper:

  Parameter bounds.

- control:

  \`nlminb\` control list.

- opts:

  A \[bellman_opts()\] object bundling Bellman tuning parameters
  (tolerance, max iterations, inner algorithm, compute engine, error
  distribution, etc.). See \[bellman_opts()\] for all options.

- V_init:

  Optional numeric vector (length S). MPEC warm-start value function.
  Default \`NULL\` (auto from Bellman at \`theta_init\`).

- mpec_tol:

  SLSQP convergence tolerance for MPEC. Default \`1e-6\`.

- mpec_iter:

  Max SLSQP iterations for MPEC. Default \`2000L\`.

- constraint_tol:

  Max allowed Bellman residual norm at the MPEC solution. Default
  \`1e-6\`.

- grad_h:

  Finite-difference step for MPEC theta gradients. Default \`1e-6\`.

- moments_fn:

  Optional function \`function(dt, P)\` for custom moment conditions.
  \`NULL\` (default) uses joint state-action frequencies. Passed to
  \[smm_solve()\] and \[gmm_solve()\].

- n_sim_smm:

  Integer. Agents simulated per SMM evaluation. Default \`200L\`.

- weight_matrix:

  Optional SMM/GMM weight matrix. Default \`NULL\` (identity). Use
  \[hac_weight()\] for the efficient weight.

- smm_seed:

  Integer random seed for SMM forward simulation. Default \`42L\`.

- error_sep:

  Logical. \`FALSE\` activates the non-separable / MSL Bellman path.

- n_sim_draws:

  Positive integer. Simulation draws used by MSL.

- shock_process:

  Optional shock-process specification used by the non-separable path.

- approx_vf:

  Validated \[check_approx_vf()\] list or \`NULL\`. When non-null, the
  inner Bellman is replaced by the approximate VFI from
  \[approx_bellman_iterate()\]. Supported for \`"nfxp"\`, \`"ccp"\`,
  \`"smm"\`, and \`"gmm"\` algorithms. Not supported for \`"mpec"\`
  (where the Bellman residual is an explicit algebraic constraint).

- state_features:

  Data frame with one row per state (length S) giving the numeric
  features fed to the function approximator. Computed automatically from
  \`ss\$states\` inside \`ddcm()\`.

## Value

A \`ddcm_nfxp\`, \`ddcm_ccp\`, \`ddcm_mpec\`, \`ddcm_smm\`, or
\`ddcm_gmm\` object.
