# Estimate a DDC model via NFXP with jointly estimated transition parameters

Maximises the \*\*joint\*\* conditional log-likelihood: \$\$\ell(\theta,
\gamma) = \sum\_{i,t} \bigl\[\log P(a\_{it} \mid s\_{it}; \theta,
\gamma) + \log P(s\_{i,t+1} \mid s\_{it}, a\_{it}; \gamma)\bigr\]\$\$
The transition matrix \\P(\cdot\mid\cdot;\gamma)\\ is rebuilt from the
parametric model at every outer-loop call so that both the choice
log-likelihood and the transition log-likelihood contribute to the
score.

## Usage

``` r
nfxp_solve_joint(
  dt,
  P,
  util_fn,
  theta_init,
  gamma_init,
  beta,
  transition_model,
  state_var = "state_id",
  action_var,
  id_var = NULL,
  time_var = NULL,
  lower = -Inf,
  upper = Inf,
  lower_gamma = -Inf,
  upper_gamma = Inf,
  control = list(),
  opts = bellman_opts()
)
```

## Arguments

- dt:

  data.table with state/action/(optional) id/time.

- P:

  A \`ddcm_transitions\` object used for dimensions and action labels.
  The actual transition probabilities used during estimation are
  determined by \`transition_model\` and \`gamma_init\`, not by \`P\`.

- util_fn:

  Utility closure \`function(theta, S, K) -\> matrix(S,K)\`.

- theta_init:

  Starting values for utility parameters.

- gamma_init:

  Starting values for transition parameters.

- beta:

  Discount factor.

- transition_model:

  A \`"ddcm_transition_model"\` from \[new_transition_model()\].

- state_var:

  Name of the integer state-index column.

- action_var:

  Name of the observed-action column.

- id_var:

  Panel unit identifier column, or \`NULL\`.

- time_var:

  Integer time-period column, or \`NULL\`.

- lower, upper:

  Bounds on \`theta\`.

- lower_gamma, upper_gamma:

  Bounds on \`gamma\`.

- control:

  \`nlminb\` control list.

- opts:

  A \[bellman_opts()\] object bundling all Bellman tuning parameters.
  See \[bellman_opts()\] for full documentation and defaults.

## Value

A \`"ddcm_nfxp"\` object. In addition to the standard fields returned by
\[nfxp_solve()\], the following are set:

- \`gamma\`:

  Estimated transition parameter vector \\\hat\gamma\\.

- \`P\`:

  Final fitted transition matrix \\P(\cdot\mid\cdot; \hat\gamma)\\.

- \`transition_model\`:

  The (possibly enriched) model spec.

- \`choice_loglik\`:

  Choice component of the total log-likelihood.

- \`transition_loglik\`:

  Transition component.

- \`trans_from\`,\`trans_action_id\`,\`trans_to\`:

  Observed consecutive transition triples used in the objective.

## Transition model

The \`transition_model\` argument must be a \`"ddcm_transition_model"\`
object created by \[new_transition_model()\]. The three supported types
are \`"ordered_logit"\`, \`"mnl"\`, and \`"custom"\`.

## See also

\[new_transition_model()\], \[nfxp_solve()\], \[build_P_from_gamma()\]
