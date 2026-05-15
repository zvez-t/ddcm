# Vectorised per-individual log-likelihood contribution

Computes each individual's \*\*total\*\* log-likelihood under a given
type's CCP matrix and (optionally) transition matrix. Individuals are
identified by \`id_var\` via \`rowsum()\` aggregation. This is the
building block for both the E-step and the observable-data
log-likelihood in finite-mixture estimation.

## Usage

``` r
indiv_loglik(
  ccp,
  P_dense,
  obs_s,
  obs_a,
  group,
  n_indiv,
  trans_from = NULL,
  trans_act = NULL,
  trans_to = NULL,
  trans_group = NULL
)
```

## Arguments

- ccp:

  S - K matrix of conditional choice probabilities.

- P_dense:

  A list of K dense S - S numeric matrices (row-stochastic), or
  \`NULL\`. When non-\`NULL\`, the transition log-likelihood component
  is also included.

- obs_s:

  Integer vector of observed state indices (1..S).

- obs_a:

  Integer vector of observed action indices (1..K).

- group:

  Integer vector mapping each row to an individual (must be 1-based and
  contiguous, as produced by \`.extract_obs_indices()\`). Length must
  equal \`length(obs_s)\`.

- n_indiv:

  Total number of individuals.

- trans_from:

  Integer vector of from-state indices (for transition LL), or \`NULL\`.

- trans_act:

  Integer vector of action indices for transitions, or \`NULL\`.

- trans_to:

  Integer vector of to-state indices, or \`NULL\`.

- trans_group:

  Integer vector mapping each transition triple to an individual, or
  \`NULL\`.

## Value

Numeric vector of length \`n_indiv\`. Element \`i\` is \\\ell\_{ik} =
\sum_t \[\log P(a_t\|s_t) + \log P(s\_{t+1}\|s_t,a_t)\]\\.
