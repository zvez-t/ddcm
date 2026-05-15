# HMM backward algorithm for a single agent sequence

Runs the scaled backward algorithm, returning the normalised backward
variables needed for the forward-backward smoother.

## Usage

``` r
hmm_backward_cpp(obs_seq, act_seq, ccp, P_list, emit)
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

## Value

Numeric matrix S × T — normalised backward variables.
