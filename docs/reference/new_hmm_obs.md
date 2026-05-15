# Specify an observation / emission distribution for HMM filtering

Returns a structured \`"ddcm_hmm_obs"\` object consumed by
\[ddcm_hmm()\], \[hmm_filter()\], and related functions. Three
observation types are supported:

## Usage

``` r
new_hmm_obs(
  type = c("identity", "matrix", "custom"),
  emission = NULL,
  emission_fn = NULL,
  n_obs_states = NULL
)
```

## Arguments

- type:

  Character. One of \`"identity"\` (default), \`"matrix"\`, or
  \`"custom"\`.

- emission:

  For \`type = "matrix"\`: a numeric matrix with \\S\\ rows and
  \\S\_\text{obs}\\ columns. Each row must sum to 1 (or will be
  normalised with a warning). Row index is the \*true\* state; column
  index is the \*observed\* state. Default \`NULL\`.

- emission_fn:

  For \`type = "custom"\`: a function \`function(s, y, ...)\` returning
  a non-negative probability scalar. Default \`NULL\`.

- n_obs_states:

  For \`type = "identity"\` or \`"matrix"\`: the number of distinct
  observable states. When \`NULL\` (default) it is inferred from
  \`emission\` (number of columns) or assumed equal to the structural
  state space size at solve time.

## Value

An S3 object of class \`"ddcm_hmm_obs"\` with fields:

- \`type\`:

  Character emission type.

- \`emission\`:

  Emission matrix or \`NULL\`.

- \`emission_fn\`:

  Emission function or \`NULL\`.

- \`n_obs_states\`:

  Integer number of observable states or \`NULL\`.

## Details

\* \*\*\`"identity"\`\*\* — the observed and true state are the same
(\\y_t = s_t\\). Equivalent to perfect state measurement. The HMM
likelihood collapses to the standard NFXP likelihood in this case. \*
\*\*\`"matrix"\`\*\* — the user supplies an \\S \times S\_\text{obs}\\
\*\*row-stochastic\*\* matrix \`emission\` where \`emission\[s, y\]\` =
\\P(\text{observe } y \mid \text{true state } s)\\. \\S\_\text{obs}\\
may equal \\S\\ (square matrix) or differ. \* \*\*\`"custom"\`\*\* — the
user supplies a function \`emission_fn(s, y, ...)\` that returns a
scalar probability. Called for every (s, y) pair at every time step; a
pure-R path only.

## See also

\[ddcm_hmm()\], \[hmm_filter()\], \[hmm_smoother()\]

## Examples

``` r
# Identity emission (no noise)
obs <- new_hmm_obs("identity")

# Matrix emission: 4 true states, observed with 80% accuracy
S <- 4L
E <- diag(0.8, S) + 0.2 / S * matrix(1, S, S)
obs_noisy <- new_hmm_obs("matrix", emission = E)
```
