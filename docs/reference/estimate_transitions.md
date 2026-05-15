# Estimate empirical transition matrices from panel data

Counts state-to-state transitions conditional on each action level and
normalises to conditional probabilities: \$\$\hat{P}(s' \mid s, a) =
\frac{\\(s,\\ a,\\ s')}{\\(s,\\ a)}\$\$

The result is a named list of sparse \[\`Matrix::dgCMatrix\`\] objects,
one per unique action level, ready for use in Bellman iterations.

## Usage

``` r
estimate_transitions(
  dt,
  state_var = "state_id",
  action_var,
  id_var = NULL,
  time_var = NULL,
  n_states = NULL
)
```

## Arguments

- dt:

  A \`data.frame\` or \`data.table\` containing at least \`state_var\`
  and \`action_var\` columns, plus optionally \`id_var\` / \`time_var\`
  for panel data.

- state_var:

  Character scalar: integer state-index column (e.g. the \`"state_id"\`
  column produced by \[build_state_space()\]). Defaults to
  \`"state_id"\`.

- action_var:

  Character scalar: column of the discrete action taken.

- id_var:

  Character scalar or \`NULL\`. Panel unit identifier. When \`NULL\` the
  entire dataset is treated as a single time series.

- time_var:

  Character scalar or \`NULL\`. Integer time-index column. When
  non-\`NULL\`, only transitions between \*consecutive\* periods (gap
  \`== 1\`) are counted, preventing spurious cross-unit transitions.

- n_states:

  Positive integer or \`NULL\`. Dimension S of the returned matrices.
  Defaults to \`max(dt\[\[state_var\]\])\`.

## Value

A named list of S x S \[\`Matrix::sparseMatrix\`\] objects in
\`dgCMatrix\` (compressed-column) format. Names are the original action
values coerced to character strings in sorted order. The list carries
three attributes:

- \`n_states\`:

  Integer scalar — S.

- \`n_actions\`:

  Integer scalar — K.

- \`action_levels\`:

  Original action values in sorted order.

## See also

\[build_state_space()\], \[discretize()\], \[impute_panel()\]

## Examples

``` r
if (FALSE) { # \dontrun{
library(data.table)
set.seed(1L)
dt <- data.table(
  id       = rep(1:20, each = 10),
  t        = rep(1:10, times = 20),
  state_id = sample(1:5, 200, replace = TRUE),
  action   = sample(0:1, 200, replace = TRUE)
)
P <- estimate_transitions(dt, action_var = "action",
                           id_var = "id", time_var = "t")
P[["0"]]   # 5x5 sparse transition matrix for action = 0
rowSums(P[["1"]])  # each observed row sums to 1
} # }
```
