# Total HMM log-likelihood for a panel of agent sequences

Runs the scaled forward algorithm for every agent in the panel and
accumulates the log-likelihood. This is the performance-critical path
called thousands of times during NFXP optimisation.

## Usage

``` r
hmm_panel_loglik_cpp(obs_list, act_list, ccp, P_list, emit, init)
```

## Arguments

- obs_list:

  List of integer vectors — observed state ids (0-indexed) for each
  agent.

- act_list:

  List of integer vectors — action ids (0-indexed) for each agent. Must
  have the same length and per-element length as \`obs_list\`.

- ccp:

  Numeric matrix, S × K. Conditional choice probabilities.

- P_list:

  R list of K dgCMatrix sparse S × S transition matrices. Element
  `P_list[[k]]` is the transition matrix under action k.

- emit:

  Numeric matrix, S × S_obs. Emission probability matrix: `emit[s, y]` =
  P(observe y \| true state s). Row-stochastic.

- init:

  Numeric vector, length S. Initial state distribution.

## Value

Scalar double — total log-likelihood across all agents.
