# Construct a `"ddcm"` S3 object

Low-level constructor. Prefer \[ddcm()\] for interactive use.

## Usage

``` r
new_ddcm(
  call,
  formula,
  formula_parsed,
  beta,
  algorithm,
  horizon,
  theta,
  loglik,
  converged,
  V,
  ccp,
  P,
  state_space,
  breaks,
  n_obs,
  state_ids,
  action_ids,
  util_fn,
  inner,
  time_ids = NULL,
  time_origin = NULL,
  engine = "auto",
  engine_used = NULL,
  inner_algo = "vfi",
  opts = bellman_opts(),
  error_dist = "ev1",
  error_sep = TRUE,
  n_sim_draws = 500L,
  shock_process = NULL,
  obs_model = NULL,
  hmm_init_dist = "uniform",
  belief_states = NULL,
  gamma = NULL,
  transition_model = NULL
)
```

## Arguments

- call, formula, formula_parsed, beta, algorithm, horizon:

  Metadata fields — see \[ddcm()\] for descriptions.

- theta, loglik, converged:

  Estimation results.

- V:

  Value function (\`numeric\` vector for infinite horizon, \`S x T\`
  matrix for finite horizon).

- ccp:

  Conditional choice probabilities (\`S x K\` matrix for infinite
  horizon, list of T \`S x K\` matrices for finite horizon).

- P:

  A \`ddcm_transitions\` object.

- state_space:

  List returned by \[build_state_space()\].

- breaks:

  The \`breaks\` argument that was passed to \[ddcm()\].

- n_obs:

  Integer. Number of observations in the estimation data.

- state_ids, action_ids:

  Integer vectors of in-sample state and action indices.

- util_fn:

  The utility function closure.

- inner:

  The raw solver output (\`ddcm_nfxp\`, \`ddcm_ccp\`, or a plain list
  for finite-horizon).

- time_ids:

  Integer vector of in-sample finite-horizon period indices, or \`NULL\`
  for infinite-horizon models.

- time_origin:

  Integer scalar giving the minimum observed calendar time used to map
  future data onto finite-horizon period indices.

- error_sep, n_sim_draws, shock_process:

  Extension-5 settings controlling non-separable errors and the latent
  shock process.

## Value

An object of class \`"ddcm"\`.
