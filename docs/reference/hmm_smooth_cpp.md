# HMM forward-backward smoother for a single agent sequence

Combines the forward and backward passes to produce the smoothed
marginal state probabilities \\P(s_t \mid \text{all observations and
actions})\\.

## Usage

``` r
hmm_smooth_cpp(obs_seq, act_seq, ccp, P_list, emit, init)
```

## Arguments

- obs_seq:

  Integer vector, length T. 0-indexed observed state ids.

- act_seq:

  Integer vector, length T. 0-indexed action ids.

- ccp:

  Numeric matrix, S × K. Conditional choice probabilities.

- P_list:

  List of K dgCMatrix sparse S × S matrices.

- emit:

  Numeric matrix, S × S_obs. Emission probabilities.

- init:

  Numeric vector, length S. Initial state distribution.

## Value

Named list:

- \`gamma\`:

  S × T matrix — smoothed state probabilities (rows sum to 1 at each t).

- \`alpha\`:

  S × T matrix — normalised forward variables.

- \`beta\`:

  S × T matrix — normalised backward variables.

- \`loglik\`:

  Scalar — sequence log-likelihood.
