# Build a Cartesian-product joint state space for N agents

Takes a named list of per-agent \`ddcm_space\` objects (typically
produced by \[build_state_space()\]) and returns the Cartesian product
of all per-agent state spaces as a single \`ddcm_space\`. The resulting
\`state_id\` column indexes the joint states in row-by-row order (agent
1 varies fastest).

## Usage

``` r
build_joint_state_space(agent_spaces)
```

## Arguments

- agent_spaces:

  A named list of \`ddcm_space\` objects, one per agent. Names are used
  to prefix per-agent \`state_id\` columns in the output (e.g. for two
  agents named \`"firm1"\` and \`"firm2"\`, the joint state table
  contains columns \`"firm1_state_id"\` and \`"firm2_state_id"\`).

## Value

A \`ddcm_space\` object whose \`\$states\` table has one row per joint
state, one column per agent named \`\<agent\>\_state_id\`, a
\`state_id\` column (joint integer index), and an \`n_obs\` column set
to \`NA\` (not computable without data). \`\$n_states\` equals the
product of per-agent state counts. \`\$data\` is \`NULL\` (no panel data
is aggregated here).

## Examples

``` r
if (FALSE) { # \dontrun{
library(data.table)
dt1 <- data.table(x_bin = 1:3)
dt2 <- data.table(y_bin = 1:2)
ss1 <- build_state_space(dt1, state_vars = "x_bin")
ss2 <- build_state_space(dt2, state_vars = "y_bin")
jss <- build_joint_state_space(list(firm1 = ss1, firm2 = ss2))
jss$n_states  # 6
} # }
```
