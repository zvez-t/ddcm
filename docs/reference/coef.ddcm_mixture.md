# Extract coefficients from a finite-mixture DDC model

Extract coefficients from a finite-mixture DDC model

## Usage

``` r
# S3 method for class 'ddcm_mixture'
coef(object, which = c("all", "theta", "gamma", "weights"), type = NULL, ...)
```

## Arguments

- object:

  A \`"ddcm_mixture"\` object.

- which:

  Character. \`"all"\` (default), \`"theta"\`, \`"gamma"\`, or
  \`"weights"\`.

- type:

  Optional integer or character identifying a single type. E.g. \`type =
  1\` or \`type = "type1"\`. When \`NULL\` (default), parameters for all
  types are concatenated with type-labelled names.

- ...:

  Ignored.

## Value

Named numeric vector.
