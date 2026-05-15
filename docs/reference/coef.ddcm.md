# Extract coefficients from a fitted DDC model

Extract coefficients from a fitted DDC model

## Usage

``` r
# S3 method for class 'ddcm'
coef(object, which = c("all", "theta", "gamma"), ...)
```

## Arguments

- object:

  A \`"ddcm"\` object.

- which:

  Character scalar. \`"all"\` (default) returns the full parameter
  vector — both utility parameters \`theta\` and, for jointly estimated
  models, transition parameters \`gamma\`. \`"theta"\` returns only the
  utility parameters. \`"gamma"\` returns only the transition parameters
  (a zero-length vector for non-joint models).

- ...:

  Ignored.

## Value

Named numeric vector.
