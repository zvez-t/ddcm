# Predict from a finite-mixture DDC model

Predict from a finite-mixture DDC model

## Usage

``` r
# S3 method for class 'ddcm_mixture'
predict(object, newdata = NULL, type = c("posterior", "prob"), ...)
```

## Arguments

- object:

  A \`"ddcm_mixture"\` object.

- newdata:

  Optional. Not currently used; predictions are in-sample.

- type:

  Character. \`"posterior"\` (default) returns the \\N_i \times K\\
  matrix of posterior type probabilities (the E-step output). \`"prob"\`
  returns average predicted choice probabilities for each individual
  (posterior-weighted sum of type-specific CCPs).

- ...:

  Ignored.

## Value

\* \`type = "posterior"\`: N_i - K numeric matrix with row names equal
to the agent identifiers and column names equal to
\`object\$type_labels\`. \* \`type = "prob"\`: N_i - K_actions matrix of
posterior-weighted CCPs.
