# Pre-compute the MNL feature tensor for a given state space

Materialises the \\(K \times S \times S \times p)\\ feature tensor and
stores it in a copy of \`tm\` as \`tm\$feature_tensor\`. Subsequent
calls to \[build_P_from_gamma()\] then use the pre-built tensor instead
of calling \`features_fn\` on every iteration, yielding a substantial
speed-up in the optimisation inner loop.

## Usage

``` r
precompute_mnl_features(tm, S, K)
```

## Arguments

- tm:

  A \`"ddcm_transition_model"\` object with \`type = "mnl"\`.

- S:

  Integer. Number of states.

- K:

  Integer. Number of actions.

## Value

A copy of \`tm\` with \`tm\$feature_tensor\` set (or \`tm\` unchanged if
not an \`"mnl"\` model).
