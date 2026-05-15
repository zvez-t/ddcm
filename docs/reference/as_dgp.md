# Convert an object to a structural DGP specification

Generic. The \`"ddcm"\` method converts a fitted \[ddcm()\] model into a
solved \`"ddcm_dgp"\` object, using the estimated parameters as the
"true" parameters. This is useful for generating synthetic data that
matches the properties of a real dataset or for running Monte Carlo
studies centred on an empirically estimated point.

## Usage

``` r
as_dgp(x, ...)

# S3 method for class 'ddcm'
as_dgp(x, initial_dist = "ergodic", obs_design = NULL, ...)
```

## Arguments

- x:

  A \`"ddcm"\` object.

- ...:

  Ignored.

- initial_dist:

  Initial-state distribution. Default \`"ergodic"\`.

- obs_design:

  Optional observation-layer spec. Default \`NULL\`.

## Value

A solved \`"ddcm_dgp"\` object.

## See also

\[new_dgp()\], \[solve_dgp()\]
