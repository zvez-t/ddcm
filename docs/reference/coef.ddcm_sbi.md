# Extract the posterior mean from a trained SBI model

Draws 2000 posterior samples for the observed dataset and returns their
column means.

## Usage

``` r
# S3 method for class 'ddcm_sbi'
coef(object, dt, n_samples = 2000L, ...)
```

## Arguments

- object:

  A \`"ddcm_sbi"\` object.

- dt:

  The observed dataset.

- n_samples:

  Number of posterior draws used to estimate the mean. Default
  \`2000L\`.

- ...:

  Ignored.

## Value

Named numeric vector of posterior means.
