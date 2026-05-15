# Estimate a DDC model via the Nested Fixed Point algorithm

Maximises the conditional log-likelihood of observed discrete choices:
\$\$\ell(\theta) = \sum\_{i,t} \log P(a\_{it} \mid s\_{it};\\\theta)\$\$
where \\P(a \mid s;\\\theta)\\ is the logit CCP implied by solving the
Bellman fixed point at parameter \\\theta\\.

The inner Bellman loop is solved with \[bellman_operator()\], which
supports both the pure-R reference implementation and the compiled C++
engine.

## Usage

``` r
nfxp_solve(
  dt,
  P,
  util_fn,
  theta_init,
  beta,
  state_var = "state_id",
  action_var,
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

  A \`data.frame\` or \`data.table\` with columns \`state_var\` and
  \`action_var\`.

- P:

  A \`ddcm_transitions\` object from \[estimate_transitions()\].

- util_fn:

  A function \`(theta, S, K) -\> matrix(S, K)\` evaluating per-period
  utilities at the candidate parameter vector \`theta\`.

- theta_init:

  Numeric vector. Starting values for the optimizer.

- beta:

  Numeric scalar in \[0, 1). Discount factor.

- state_var:

  Character scalar. State index column. Default \`"state_id"\`.

- action_var:

  Character scalar. Observed choice column.

- lower:

  Numeric vector (or \`-Inf\`). Lower bounds passed to
  \[stats::nlminb()\].

- upper:

  Numeric vector (or \`+Inf\`). Upper bounds.

- control:

  Named list of control parameters forwarded to \[stats::nlminb()\].

- opts:

  A \[bellman_opts()\] object bundling all Bellman tuning parameters:
  convergence tolerance, maximum iterations, inner-loop algorithm,
  compute engine, error distribution, and algorithm-specific tuning
  (\`m\`, \`k_eval\`, \`omega\`, \`frac\`, \`seed\`, \`n_coarse\`,
  \`coarse_tol\`). See \[bellman_opts()\] for full documentation and
  defaults.

- error_sep:

  Logical. \`TRUE\` (default) assumes additive-separable utility.
  \`FALSE\` activates the non-separable Maximum Simulated Likelihood
  path.

- n_sim_draws:

  Positive integer. Number of Monte Carlo draws used by the
  non-separable Bellman / MSL path.

- shock_process:

  Optional shock-process specification passed to \[draw_shocks()\] when
  \`error_sep = FALSE\`.

- approx_vf:

  Optional named list enabling approximate value-function iteration. See
  \[check_approx_vf()\] and \[approx_bellman_iterate()\] for the full
  specification. Default \`NULL\` uses exact Bellman iteration.

- state_features:

  Data frame with one row per state (length S) giving the numeric
  features fed to the function approximator when \`approx_vf\` is
  non-null. Default \`NULL\`.

## Value

An S3 object of class \`"ddcm_nfxp"\` with elements:

- \`theta\`:

  Named numeric vector of estimated parameters.

- \`loglik\`:

  Scalar log-likelihood at the optimum.

- \`V\`:

  Converged value function (length S).

- \`ccp\`:

  S × K matrix of conditional choice probabilities.

- \`bellman\`:

  Full output of \[bellman_operator()\] at the optimum.

- \`optimizer\`:

  Raw \[stats::nlminb()\] output.

- \`converged\`:

  Logical — did both the inner and outer loops converge?

## Utility function convention

\`util_fn\` must accept \`(theta, S, K)\` and return an \*\*S × K\*\*
numeric matrix of per-period utilities, where \`S = attr(P,
"n_states")\` and \`K = attr(P, "n_actions")\`.

## See also

\[bellman_operator()\], \[ccp_solve()\], \[estimate_transitions()\]
