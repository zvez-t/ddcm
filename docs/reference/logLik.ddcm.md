# Extract the log-likelihood from a fitted DDC model

Extract the log-likelihood from a fitted DDC model

## Usage

``` r
# S3 method for class 'ddcm'
logLik(object, ...)
```

## Arguments

- object:

  A \`"ddcm"\` object.

- ...:

  Ignored.

## Value

A \`"logLik"\` object with attributes \`df\` (number of parameters) and
\`nobs\` (number of observations used in estimation).
