# Plot posterior marginals from a trained SBI model

Produces a grid of density plots (one per parameter) of the amortised
posterior evaluated at the observed dataset.

## Usage

``` r
# S3 method for class 'ddcm_sbi'
plot(x, dt, n_samples = 2000L, true_theta = NULL, ...)
```

## Arguments

- x:

  A \`"ddcm_sbi"\` object.

- dt:

  The observed dataset.

- n_samples:

  Number of posterior draws. Default \`2000L\`.

- true_theta:

  Optional named numeric vector of true parameter values (e.g. from a
  DGP); plotted as vertical red lines.

- ...:

  Ignored.

## Value

Invisibly returns the posterior draw matrix.
