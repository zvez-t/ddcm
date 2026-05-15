# Convert a fitted finite-mixture DDC model to a mixture DGP

Creates a \[new_mixture_dgp()\] object from the estimated parameters,
useful for simulation-based post-estimation analysis and Monte Carlo
studies centred on the estimated mixture.

## Usage

``` r
# S3 method for class 'ddcm_mixture'
as_dgp(x, initial_dist = "ergodic", obs_design = NULL, ...)
```

## Arguments

- x:

  A \`"ddcm_mixture"\` object.

- initial_dist:

  Passed to each component \[new_dgp()\]. Default \`"ergodic"\`.

- obs_design:

  Observation-layer design. Default \`NULL\`.

- ...:

  Additional arguments passed to \[new_dgp()\].

## Value

A \`"ddcm_mixture_dgp"\` object.
