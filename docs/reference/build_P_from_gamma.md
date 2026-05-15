# Evaluate the parametric transition matrix at gamma

Given a parameter vector \\\gamma\\ and a \[new_transition_model()\]
specification, constructs and returns the corresponding
\`ddcm_transitions\` object (a named list of \\S \times S\\
row-stochastic sparse matrices).

## Usage

``` r
build_P_from_gamma(tm, gamma, S, K, action_levels = seq_len(K))
```

## Arguments

- tm:

  A \`"ddcm_transition_model"\` object.

- gamma:

  Numeric vector of transition parameters.

- S:

  Integer. Number of states.

- K:

  Integer. Number of actions.

- action_levels:

  Character vector of action labels. Used as list names on the returned
  object. Default \`1:K\`.

## Value

A \`ddcm_transitions\` object.
