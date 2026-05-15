# HMM panel log-likelihood

Computes the total log-likelihood for all agents in a panel by running
the forward algorithm for each agent sequence. This is the objective
function minimised during NFXP optimisation with HMM.

## Usage

``` r
hmm_loglik(panel_data, ccp, P, emit, init, engine = "auto")
```

## Arguments

- panel_data:

  List with \`obs_list\` and \`act_list\` fields (0-indexed), as
  returned by \[\`.prepare_hmm_panel()\`\].

- ccp:

  S × K CCP matrix.

- P:

  \`ddcm_transitions\` object.

- emit:

  S × S_obs emission matrix.

- init:

  S-vector initial state distribution.

- engine:

  \`"cpp"\` or \`"r"\`.

## Value

Scalar log-likelihood.
