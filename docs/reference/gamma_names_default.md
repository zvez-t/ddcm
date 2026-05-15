# Default parameter names for a parametric transition model

Auto-generates a character vector of parameter names for \\\gamma\\. For
\`"custom"\` models the names stored in the object are returned, or
\`"gamma_1"\`, \`"gamma_2"\`, ... are used as a fallback.

## Usage

``` r
gamma_names_default(tm, S, K, action_levels = seq_len(K))
```

## Arguments

- tm:

  A \`"ddcm_transition_model"\` object.

- S:

  Integer. Number of states.

- K:

  Integer. Number of actions.

- action_levels:

  Character vector of length \`K\`. Action labels.

## Value

Character vector.
