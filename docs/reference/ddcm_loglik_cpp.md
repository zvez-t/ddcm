# Conditional log-likelihood from choice-specific values (C++/Armadillo)

Given the S × K matrix of choice-specific values \\v(s, a) = u(s, a) +
\beta\\E\[V(s') \mid s, a\]\\ and vectors of observed (state, action)
pairs, returns the scalar conditional log-likelihood under logit errors:
\$\$\ell = \sum\_{i=1}^{N} \bigl\[v(s_i, a_i) - \log \sum_a \exp v(s_i,
a)\bigr\]\$\$

## Usage

``` r
ddcm_loglik_cpp(v, state_idx, action_idx)
```

## Arguments

- v:

  Numeric matrix, S × K. Choice-specific values.

- state_idx:

  Integer vector (1-based), length N. State index per obs.

- action_idx:

  Integer vector (1-based), length N. Action index per obs.

## Value

Scalar log-likelihood (double).

## Details

Numerically stable: the log-sum-exp is computed with a per-row max
shift. Only rows that appear in `state_idx` are processed.
