# HMM forward-backward smoother for a single agent sequence

Combines the forward and backward passes to compute the smoothed
marginal state probabilities \\P(s_t \mid y\_{1:T}, a\_{1:T}; \theta)\\
and the posterior state-pair probabilities.

## Usage

``` r
hmm_smoother(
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

An S3 object of class \`"ddcm_hmm_smoother"\` with elements:

- \`gamma\`:

  S × T matrix of smoothed marginal state probabilities.

- \`alpha\`:

  S × T forward variables.

- \`beta\`:

  S × T backward variables.

- \`loglik\`:

  Scalar sequence log-likelihood.

- \`smoothed_state\`:

  Integer vector, length T — MAP state at each period under the
  full-sequence posterior.

## See also

\[hmm_filter()\], \[hmm_viterbi()\], \[ddcm_hmm()\]
