# Estimate a DDC model via MPEC (Su & Judd 2012)

Implements the \*\*Mathematical Programming with Equilibrium
Constraints\*\* (MPEC) estimator of Su & Judd (2012). Instead of solving
the Bellman equation to full convergence inside every likelihood
evaluation (as in NFXP), MPEC treats the value function \\V\\ as a free
variable alongside the structural parameter vector \\\theta\\ and
enforces the Bellman equation as a set of equality constraints passed to
an interior-point / SLSQP solver:

\$\$ \max\_{\theta,\\ V}\\ \sum\_{i,t} \ell\_{it}(\theta, V) \qquad
\text{s.t.}\quad V(s) = \log\sum_a \exp\\\bigl\[u_a(s;\theta) +
\beta\\\sum\_{s'} P_a(s,s')\\V(s')\bigr\] + \gamma \quad \forall s \$\$

The outer solver is NLOPT's SLSQP algorithm (\[nloptr::nloptr()\]).

## Usage

``` r
mpec_solve(
  dt,
  P,
  util_fn,
  theta_init,
  beta,
  state_var = "state_id",
  action_var,
  lower = -Inf,
  upper = Inf,
  V_init = NULL,
  mpec_tol = 1e-06,
  mpec_iter = 2000L,
  constraint_tol = 1e-06,
  engine = c("auto", "cpp", "r"),
  grad_h = 1e-06,
  opts = NULL
)
```

## Arguments

- dt:

  A \`data.frame\` or \`data.table\` with \`state_var\` and
  \`action_var\` columns.

- P:

  A \`ddcm_transitions\` object from \[estimate_transitions()\].

- util_fn:

  A function \`(theta, S, K) -\> matrix(S, K)\`.

- theta_init:

  Numeric starting values.

- beta:

  Discount factor; must satisfy \\0 \le \beta \< 1\\.

- state_var:

  State index column name. Default \`"state_id"\`.

- action_var:

  Observed choice column name.

- lower, upper:

  Parameter bounds for \\\theta\\. Default \`±Inf\`.

- V_init:

  Optional numeric vector of length S. Initial value function. Default
  \`NULL\` — warm-starts from a Bellman solution at \`theta_init\`.

- mpec_tol:

  SLSQP convergence tolerance (\`xtol_rel\`). Default \`1e-6\`.

- mpec_iter:

  Maximum SLSQP iterations (\`maxeval\`). Default \`2000L\`.

- constraint_tol:

  Tolerance for the final Bellman-constraint check: \`max\|V - T(V;
  theta)\| \< constraint_tol\`. Default \`1e-6\`.

- engine:

  Compute engine: \`"auto"\` (default), \`"cpp"\`, or \`"r"\`. When C++
  is available the Bellman residual and V gradient are computed by
  \[mpec_bellman_residual_cpp()\] and \[mpec_loglik_grad_V_cpp()\].

- grad_h:

  Forward finite-difference step for \\\theta\\ gradients. Default
  \`1e-6\`.

- opts:

  An optional \[bellman_opts()\] object providing a default for
  \`engine\`. The explicit \`engine\` argument takes precedence.

## Value

An S3 object of class \`"ddcm_mpec"\` with elements:

- \`theta\`:

  Named numeric vector of estimated parameters.

- \`loglik\`:

  Log-likelihood at the MPEC optimum.

- \`V\`:

  Value function at the solution (length S).

- \`ccp\`:

  S × K matrix of conditional choice probabilities.

- \`constraint_norm\`:

  \`max \|V - T(V; theta)\|\` at the solution.

- \`optimizer\`:

  Raw \[nloptr::nloptr()\] output list.

- \`converged\`:

  Logical — SLSQP converged AND constraint satisfied.

## Gradient strategy

- Objective — \\\nabla_V(-\ell)\\:

  Analytical: \\\beta \sum_a P_a^\top \cdot \text{score}(\cdot, a)\\
  where \\\text{score}(s,a) = C(s,a) - N(s)\hat P(a\|s)\\. Computed by
  \[mpec_loglik_grad_V_cpp()\] (C++ path) or by pure R.

- Objective — \\\nabla\_\theta(-\ell)\\:

  Forward finite differences (\\p\\ extra utility evaluations per call).

- Constraint Jacobian — \\\partial c / \partial V\\:

  Analytical: \\I - \beta A\_\pi\\ where \\A\_\pi(s,s') = \sum_a \hat
  P(a\|s)\\P_a(s,s')\\.

- Constraint Jacobian — \\\partial c / \partial \theta\\:

  Forward finite differences (\\p\\ extra Bellman residual evaluations
  per call).

## References

Su, C.-L., & Judd, K. L. (2012). Constrained optimization approaches to
estimation of structural models. \*Econometrica\*, 80(5), 2213–2230.

## See also

\[nfxp_solve()\], \[ccp_solve()\], \[bellman_operator()\]
