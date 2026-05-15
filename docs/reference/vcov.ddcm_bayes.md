# Posterior covariance matrix of parameters

Returns the sample covariance matrix of the posterior draws, which
serves as the Bayesian analogue of the frequentist variance-covariance
matrix.

## Usage

``` r
# S3 method for class 'ddcm_bayes'
vcov(object, ...)
```

## Arguments

- object:

  A \`"ddcm_bayes"\` object.

- ...:

  Ignored.

## Value

A \\p \times p\\ numeric matrix.
