# Posterior covariance matrix from a trained SBI model

Posterior covariance matrix from a trained SBI model

## Usage

``` r
# S3 method for class 'ddcm_sbi'
vcov(object, dt, n_samples = 2000L, ...)
```

## Arguments

- object:

  A \`"ddcm_sbi"\` object.

- dt:

  The observed dataset.

- n_samples:

  Number of posterior draws. Default \`2000L\`.

- ...:

  Ignored.

## Value

Symmetric covariance matrix (parameters × parameters).
