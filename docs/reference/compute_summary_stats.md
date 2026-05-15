# Compute summary statistics from a panel dataset

Converts a panel dataset into a fixed-length numeric feature vector for
use as conditioning summary statistics in \[ddcm_sbi()\]. The vector
captures action frequencies, state occupation proportions, and
action-conditional state moments.

## Usage

``` r
compute_summary_stats(
  dt,
  n_states,
  action_var = "action",
  state_var = "state_id",
  action_levels = NULL
)
```

## Arguments

- dt:

  A \`data.frame\` or \`data.table\` with at least columns \`state_var\`
  and \`action_var\`.

- n_states:

  Positive integer. Total number of discrete states.

- action_var:

  Character scalar. Name of the action column. Default \`"action"\`.

- state_var:

  Character scalar. Name of the state column. Default \`"state_id"\`.

- action_levels:

  Optional character vector of action level labels. If \`NULL\`, levels
  are derived from \`dt\[\[action_var\]\]\` in sorted order.

## Value

A named numeric vector of length \`3 \* K + S + 2\`, where \`K\` is the
number of distinct actions and \`S = n_states\`. Element names follow
the pattern \`af\_\<action\>\`, \`so\_\<state\>\`, \`ams\_\<action\>\`,
\`avs\_\<action\>\`, \`mean_state\`, \`var_state\`.

## See also

\[ddcm_sbi()\], \[sbi_simulate()\], \[sbi_predict()\]

## Examples

``` r
set.seed(1L)
dt <- data.frame(
  state_id = sample(1:5, 200, replace = TRUE),
  action   = sample(c("1", "2"), 200, replace = TRUE)
)
compute_summary_stats(dt, n_states = 5L)
#>       af_1       af_2       so_1       so_2       so_3       so_4       so_5 
#>   0.560000   0.440000   0.235000   0.200000   0.170000   0.195000   0.200000 
#>      ams_1      ams_2      avs_1      avs_2 mean_state  var_state 
#>   2.892857   2.965909   2.096525   2.217215   2.925000   2.140075 
```
