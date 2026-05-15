# Select the estimation algorithm based on state space characteristics

When \`algorithm = "auto"\`, compares \`n_states\` against
\`ccp_threshold\` and returns \`"nfxp"\` for small state spaces and
\`"ccp"\` for large ones.

## Usage

``` r
ddcm_dispatch(n_states, n_actions, algorithm, ccp_threshold = 500L)
```

## Arguments

- n_states:

  Integer. Number of discrete states S.

- n_actions:

  Integer. Number of discrete actions K.

- algorithm:

  Character. One of \`"auto"\`, \`"nfxp"\`, \`"ccp"\`, \`"mpec"\`,
  \`"smm"\`, \`"gmm"\`, or \`"msl"\`. Explicit choices are returned
  unchanged. \`"auto"\` routes to \`"nfxp"\` or \`"ccp"\` based on
  state-space cardinality; it does \*\*not\*\* automatically select
  MPEC, SMM, GMM, or MSL.

- ccp_threshold:

  Integer. States above this threshold use CCP when \`algorithm =
  "auto"\`.

## Value

Character scalar — \`"nfxp"\`, \`"ccp"\`, \`"mpec"\`, \`"smm"\`,
\`"gmm"\`, or \`"msl"\`.
