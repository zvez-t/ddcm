# Viterbi MAP state-sequence decoding for a single agent sequence

Finds the most probable hidden state sequence \\\arg\max\_{s\_{1:T}}
P(s\_{1:T} \mid y\_{1:T}, a\_{1:T}; \theta)\\.

## Usage

``` r
hmm_viterbi(
  obs_seq,
  act_seq,
  ccp,
  P,
  obs_model,
  init_dist = "uniform",
  engine = c("auto", "cpp", "r")
)
```

## Arguments

- obs_seq:

  Integer vector, length T. Observed state indices (1-indexed).

- act_seq:

  Integer vector, length T. Action indices (1-indexed).

- ccp:

  S × K matrix of conditional choice probabilities.

- P:

  A \`ddcm_transitions\` object.

- obs_model:

  A \`"ddcm_hmm_obs"\` object from \[new_hmm_obs()\].

- init_dist:

  Initial state distribution. Default \`"uniform"\`.

- engine:

  \`"auto"\`, \`"cpp"\`, or \`"r"\`.

## Value

Named list with:

- \`path\`:

  Integer vector, length T — MAP state sequence (1-indexed).

- \`logp\`:

  Scalar — log-probability of the MAP path.

## See also

\[hmm_filter()\], \[hmm_smoother()\]
