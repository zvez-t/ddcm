# HMM forward algorithm for a single agent sequence

Runs the scaled forward algorithm and returns both the normalised
forward variables (for smoothing) and the sequence log-likelihood.

## Usage

``` r
hmm_forward_cpp(obs_seq, act_seq, ccp, P_list, emit, init)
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

- \`alpha\`:

  Numeric matrix S × T — normalised forward variables.

- \`loglik\`:

  Scalar double — log-likelihood of the sequence.
