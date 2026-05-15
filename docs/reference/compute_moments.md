# Compute empirical moment conditions for SMM/GMM estimation

Returns the vector of joint (state, action) frequencies from observed
data: the proportion of agent-period observations with state index \\s\\
and action index \\a\\. The resulting \\S \times K\\ vector forms the
empirical counterpart to the model moments minimised by \[smm_solve()\]
and \[gmm_solve()\].

## Usage

``` r
compute_moments(dt, P, state_var = "state_id", action_var)
```

## Arguments

- dt:

  A \`data.table\` (or \`data.frame\`) with at least the columns
  \`state_var\` and \`action_var\`.

- P:

  A \`ddcm_transitions\` object (see \[estimate_transitions()\]). Used
  to infer \`S\`, \`K\`, and the ordered action levels.

- state_var:

  Name of the integer state-id column (1-indexed). Default
  \`"state_id"\`.

- action_var:

  Name of the observed action column. Matched against \`attr(P,
  "action_levels")\`.

## Value

A named numeric vector of length \\S \times K\\ with names of the form
\`"s\<i\>\_a\<j\>"\`.
