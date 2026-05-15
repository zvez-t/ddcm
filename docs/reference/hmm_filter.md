# HMM forward filter for a single agent sequence

Runs the scaled forward algorithm to compute the filtered state
probabilities \\P(s_t \mid y\_{1:t}, a\_{1:t}; \theta)\\ and the
sequence log-likelihood.

## Usage

``` r
hmm_filter(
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

  Integer vector, length T. Observed state indices (1-indexed, as
  produced by \[build_state_space()\]).

- act_seq:

  Integer vector, length T. Action indices (1-indexed, aligned with
  \[estimate_transitions()\] action levels).

- ccp:

  Numeric matrix, S × K. Conditional choice probabilities \[from
  bellman_operator() or nfxp_solve()\].

- P:

  A \`ddcm_transitions\` object.

- obs_model:

  A \`"ddcm_hmm_obs"\` object from \[new_hmm_obs()\].

- init_dist:

  Initial state distribution. \`"uniform"\` (default), \`"ergodic"\`
  (stationary distribution of the CCP-mixed chain), or a numeric
  probability vector of length S.

- engine:

  \`"auto"\` (default), \`"cpp"\`, or \`"r"\`. Controls whether the
  C++/Armadillo acceleration is used.

## Value

An S3 object of class \`"ddcm_hmm_filter"\` with elements:

- \`alpha\`:

  S × T matrix of normalised forward probabilities — the filtered state
  beliefs at each period.

- \`loglik\`:

  Scalar sequence log-likelihood.

- \`filtered_state\`:

  Integer vector, length T — the most probable state at each period
  (mode of the filtered distribution).

- \`obs_seq\`,\`act_seq\`:

  The input sequences (1-indexed).

## Details

The inputs are the structural model components at the current parameter
estimates (\`ccp\`, \`P\`, the CCPs and transition matrices), together
with an observation model (\`obs_model\`) that maps structural states to
observed emissions.

## See also

\[hmm_smoother()\], \[hmm_viterbi()\], \[ddcm_hmm()\]
