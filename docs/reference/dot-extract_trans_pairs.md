# Extract consecutive (from_state, action_id, to_state) triples from panel

Replicates the consecutive-observation logic in
\[estimate_transitions()\] to produce the (s_t, a_t, s_t1) triples
needed for the transition log-likelihood component of the joint NFXP
objective.

## Usage

``` r
.extract_trans_pairs(
  dt,
  state_var,
  action_var,
  action_levels,
  id_var,
  time_var
)
```

## Arguments

- dt:

  data.table with state / action / optional id / time.

- state_var:

  Name of the integer state-index column.

- action_var:

  Name of the action column.

- action_levels:

  Action levels vector (for mapping to 1..K integers).

- id_var:

  Panel unit identifier, or \`NULL\`.

- time_var:

  Integer time column, or \`NULL\`.

## Value

A list with elements \`from\` (integer), \`action_id\` (integer), \`to\`
(integer) — all of the same length N' ≤ N.
