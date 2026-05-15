# Build the expanded state-action data frame

Produces a \`data.frame\` with \`S \* K\` rows: \`S\` rows per action,
ordered action-first (rows 1:S = action 1, rows (S+1):(2S) = action 2,
…).

## Usage

``` r
.make_state_action_df(state_space, action_levels)
```

## Arguments

- state_space:

  List returned by \[build_state_space()\].

- action_levels:

  Character vector of action labels.

## Value

A \`data.frame\` with \`S \* K\` rows.

## Details

State feature columns are taken from \`state_space\$states\`, excluding
the internal \`n_obs\` and \`state_id\` bookkeeping columns. One integer
indicator column (0/1) is appended for each action, named by the
corresponding \`action_levels\` entry.
