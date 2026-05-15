# Number of parameters in a parametric transition model

Returns the total number of \\\gamma\\ parameters given the state-space
dimensions \`S\` and \`K\`. For \`"custom"\` models this is \`NA\` since
the dimension is not determined by the type alone.

## Usage

``` r
gamma_dim(tm, S, K)
```

## Arguments

- tm:

  A \`"ddcm_transition_model"\` object.

- S:

  Integer. Number of states.

- K:

  Integer. Number of actions.

## Value

Integer scalar, or \`NA_integer\_\` for \`"custom"\` models.
