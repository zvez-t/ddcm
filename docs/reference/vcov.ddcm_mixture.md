# Variance-covariance matrix for a finite-mixture DDC model

Computes the inverse of the observed information matrix by evaluating a
numerical Hessian of the mixture negative log-likelihood at the
estimated parameters. For EM estimates the Hessian is evaluated at the
EM solution (which is \*\*not\*\* guaranteed to be a stationary point of
the full-data likelihood; use \`method = "mle"\` for asymptotically
valid SEs).

## Usage

``` r
# S3 method for class 'ddcm_mixture'
vcov(object, ...)
```

## Arguments

- object:

  A \`"ddcm_mixture"\` object.

- ...:

  Ignored.

## Value

Numeric matrix of dimension \`n_par - n_par\`. Contains \`NA\` when the
Hessian is singular or when the object was estimated with EM (where
analytical SEs are not available without the Louis formula).
