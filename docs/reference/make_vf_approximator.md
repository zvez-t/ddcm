# Create a value-function approximator object

Builds an unfitted approximator container that is later updated inside
\[approx_bellman_iterate()\] via \[.fit_vf()\].

## Usage

``` r
make_vf_approximator(spec, state_features)
```

## Arguments

- spec:

  Validated \[check_approx_vf()\] list.

- state_features:

  Data frame with one row per state and one column per state feature
  (e.g. mileage, cost_shock). Produced from the state-space table inside
  \[approx_bellman_iterate()\].

## Value

An unfitted \`"ddcm_vf_approx"\` object.
