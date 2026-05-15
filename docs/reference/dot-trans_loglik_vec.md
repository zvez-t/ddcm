# Transition log-likelihood given (from, action, to) triples

Computes \\\sum_i \log P(s'\_i \mid s_i, a_i;\hat\gamma)\\ for a
pre-materialised list of dense transition matrices.

## Usage

``` r
.trans_loglik_vec(P_dense, from, action_id, to)
```

## Arguments

- P_dense:

  A list of K S×S dense numeric matrices (row-stochastic).

- from:

  Integer vector: starting state indices.

- action_id:

  Integer vector: action indices (1..K).

- to:

  Integer vector: next-state indices.

## Value

Scalar log-likelihood.
