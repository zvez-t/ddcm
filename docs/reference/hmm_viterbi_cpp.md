# Viterbi algorithm for MAP state-sequence decoding

Finds the most probable hidden state sequence \\s^\* =
\arg\max\_{s\_{1:T}} P(s\_{1:T} \mid \text{obs, actions})\\ using the
Viterbi dynamic programming algorithm in log-space.

## Usage

``` r
hmm_viterbi_cpp(obs_seq, act_seq, log_ccp, P_list, log_emit, log_init)
```

## Arguments

- obs_seq:

  Integer vector, length T. 0-indexed observed state ids.

- act_seq:

  Integer vector, length T. 0-indexed action ids.

- log_ccp:

  Numeric matrix, S × K. \*\*Log\*\* conditional choice probabilities.

- P_list:

  List of K dgCMatrix sparse S × S transition matrices.

- log_emit:

  Numeric matrix, S × S_obs. \*\*Log\*\* emission probabilities.

- log_init:

  Numeric vector, length S. \*\*Log\*\* initial state distribution.

## Value

Named list:

- \`path\`:

  Integer vector, length T — 0-indexed MAP state sequence.

- \`logp\`:

  Scalar double — log-probability of the optimal path.
