# Estimate a DDC model via the CCP / NPL algorithm

Implements the Nested Pseudo Likelihood (NPL) estimator of
Aguirregabiria & Mira (2002). Starting from empirical CCP estimates
\\\hat{P}^{(0)}(a \mid s)\\, each NPL iteration:

1.  Computes the value function \\V(s;\hat{P}^{(r)})\\ via the
    policy-value linear system.

2.  Updates the CCP estimate by maximising the pseudo log-likelihood
    \\\ell(\theta; \hat{P}^{(r)})\\ with respect to \\\theta\\.

3.  Sets \\\hat{P}^{(r+1)}\\ to the logit CCP implied by the new
    \\\hat{\theta}^{(r)}\\.

Setting \`npl_iter = 1\` recovers the one-step CCP / Hotz-Miller
estimator.

## Usage

``` r
ccp_solve(
  dt,
  P,
  util_fn,
  theta_init,
  beta,
  state_var = "state_id",
  action_var,
  npl_iter = 1L,
  lower = -Inf,
  upper = Inf,
  control = list(),
  policy_iterative = NULL,
  engine = c("auto", "cpp", "r"),
  error_dist = "ev1",
  opts = NULL,
  approx_vf = NULL,
  state_features = NULL
)
```

## Arguments

- dt:

  A \`data.frame\` or \`data.table\`.

- P:

  A \`ddcm_transitions\` object.

- util_fn:

  Function \`(theta, S, K) -\> matrix(S, K)\`.

- theta_init:

  Numeric vector of starting values.

- beta:

  Discount factor.

- state_var:

  State index column name. Default \`"state_id"\`.

- action_var:

  Observed choice column name.

- npl_iter:

  Number of NPL outer iterations. Default \`1L\` (one-step CCP /
  Hotz-Miller).

- lower:

  Lower bounds for \[stats::nlminb()\].

- upper:

  Upper bounds.

- control:

  Control list for \[stats::nlminb()\].

- policy_iterative:

  Passed to \[ccp_policy_value()\]. \`NULL\` means auto (direct for S
  \<= 500, iterative otherwise).

- engine:

  Character. Compute engine: \`"auto"\` (default), \`"cpp"\`, or
  \`"r"\`. When C++ is active, the pseudo log-likelihood extraction
  inside each NPL iteration delegates to \`ddcm_loglik_cpp()\` for a
  speed gain proportional to the number of observations. The
  policy-value linear solve in \[ccp_policy_value()\] always uses the
  pure-R path via \[Matrix::solve()\]. See \[bellman_operator()\] for
  full details.

- error_dist:

  Character scalar or object from \[make_error_dist()\]. Included for
  API consistency with \[ddcm()\] and \[nfxp_solve()\]. The CCP /
  Hotz-Miller estimator is only valid under Type I EV errors, so any
  value other than \`"ev1"\` triggers an informative error.

- opts:

  An optional \[bellman_opts()\] object providing defaults for
  \`engine\` and \`error_dist\`. Explicit arguments take precedence.

- approx_vf:

  Optional named list enabling approximate value-function iteration
  inside the CCP pseudo-likelihood. See \[check_approx_vf()\] for the
  specification. Default \`NULL\` uses the standard CCP policy-value
  computation.

- state_features:

  Data frame with one row per state giving the numeric features fed to
  the approximator when \`approx_vf\` is non-null. Default \`NULL\`.

## Value

An S3 object of class \`"ddcm_ccp"\` with elements:

- \`theta\`:

  Estimated parameter vector.

- \`loglik\`:

  Pseudo log-likelihood at the last iteration.

- \`V\`:

  Value function at convergence.

- \`ccp\`:

  S × K CCP matrix.

- \`ccp_init\`:

  Empirical CCP matrix used as starting point.

- \`npl_iter\`:

  Number of NPL iterations actually performed.

- \`optimizer\`:

  Raw \[stats::nlminb()\] output from the last iteration.

- \`converged\`:

  Logical.

## See also

\[nfxp_solve()\], \[bellman_operator()\], \[estimate_transitions()\]
