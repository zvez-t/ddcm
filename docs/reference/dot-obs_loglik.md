# Per-observation choice log-likelihoods

Extracts the log conditional choice probability for each observed
(state, action) pair. This is the innermost kernel of every NLL closure
in the DDC solvers — the one-liner that was previously written out
independently in six places.

## Usage

``` r
.obs_loglik(ccp, obs_s, obs_a)
```

## Arguments

- ccp:

  S × K matrix of conditional choice probabilities, as returned by
  \[bellman_operator()\] or \[ccp_policy_value()\].

- obs_s:

  Integer vector of observed state indices (1-indexed, length N).

- obs_a:

  Integer vector of observed action indices (1-indexed, length N).

## Value

Numeric vector of length `N`. Element `i` equals
`log(max(ccp[obs_s[i], obs_a[i]], .Machine$double.eps))`.
