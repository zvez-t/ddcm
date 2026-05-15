# Build a discrete state space index

Enumerates all unique combinations of the specified state variables in
\`dt\`, assigns each a stable 1-indexed \`state_id\`, and merges that
key back into the data. States are ordered lexicographically by
\`state_vars\` so the mapping is reproducible across runs.

## Usage

``` r
build_state_space(dt, state_vars, min_obs = 0L)
```

## Arguments

- dt:

  A \`data.frame\` or \`data.table\`.

- state_vars:

  Character vector of column names that define the state.

- min_obs:

  Non-negative integer. State cells with fewer than \`min_obs\`
  observations are excluded from the index; their rows receive
  \`state_id = NA\` in the returned data. Defaults to \`0L\` (keep all).

## Value

A named list with three elements:

- \`states\`:

  \`data.table\` with one row per unique (included) state. Columns:
  \`state_vars\`, \`n_obs\` (observation count), \`state_id\`.

- \`data\`:

  \`data.table\` — original data with \`state_id\` and \`n_obs\` merged
  in. Rows in excluded states have \`state_id = NA\`.

- \`n_states\`:

  Integer scalar: total number of states in the index.

## Examples

``` r
if (FALSE) { # \dontrun{
library(data.table)
dt <- data.table(
  x_bin = c(1L, 1L, 2L, 2L, 3L),
  y_bin = c(1L, 2L, 1L, 2L, 1L)
)
ss <- build_state_space(dt, state_vars = c("x_bin", "y_bin"))
ss$states
ss$n_states
} # }
```
