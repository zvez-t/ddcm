# Estimate a DDC model with partially observed states via HMM filtering

Convenience wrapper around \[ddcm()\] that validates \`obs_model\`,
restricts the algorithm to \`"nfxp"\` (the only estimator compatible
with HMM filtering), and passes all arguments through.

## Usage

``` r
ddcm_hmm(
  formula,
  data,
  util_fn,
  theta_init,
  beta,
  obs_model,
  id_var = NULL,
  hmm_init_dist = "uniform",
  ...
)
```

## Arguments

- formula:

  A formula of the form \`choice ~ sv1 + sv2 \| time_var\`. The state
  variables on the right-hand side are interpreted as \*\*observed\*\*
  (possibly noisy) state variables. The structural state space is built
  from these observations and the emission model maps structural states
  to observed ones.

- data:

  A \`data.frame\` or \`data.table\`.

- util_fn, theta_init, beta:

  Standard \[ddcm()\] arguments.

- obs_model:

  A \`"ddcm_hmm_obs"\` object from \[new_hmm_obs()\].

- id_var:

  Character. Agent/unit identifier column. Required when the data
  contain multiple agents; used to group observation sequences.

- hmm_init_dist:

  Initial state distribution for the forward algorithm. \`"uniform"\`
  (default), \`"ergodic"\`, or a numeric probability vector of length S.

- ...:

  Additional arguments forwarded to \[ddcm()\] (e.g., \`breaks\`,
  \`bellman_tol\`, \`inner_algo\`, \`engine\`).

## Value

A fitted \`"ddcm"\` object with two additional fields:

- \`obs_model\`:

  The supplied observation model.

- \`belief_states\`:

  A list of S × T filtered belief matrices, one per agent.

## Details

When \`obs_model\` is provided, the outer log-likelihood is computed via
the HMM forward algorithm: \$\$\ell(\theta) = \sum_i \log \prod_t
\left\[\sum_s b_t(s)\\ P(a\_{it} \mid s;\\\theta)\right\]\$\$ where
\\b_t(s)\\ is the econometrician's filtered belief about the true state
at time t, computed from the observed state emissions and the Markov
transition law.

## See also

\[new_hmm_obs()\], \[hmm_filter()\], \[hmm_smoother()\], \[ddcm()\]

## Examples

``` r
if (FALSE) { # \dontrun{
# Bus replacement with noisy mileage observation
E <- diag(0.85, 5L) + 0.15 / 5L * matrix(1, 5L, 5L)
obs <- new_hmm_obs("matrix", emission = E)
fit <- ddcm_hmm(
  formula    = choice ~ miles | t,
  data       = bus_panel,
  util_fn    = util_fn,
  theta_init = c(cost = -0.5, RC = -5.0),
  beta       = 0.9,
  id_var     = "id",
  obs_model  = obs
)
} # }
```
