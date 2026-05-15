# Variance-covariance matrix of estimated parameters

Computes the variance-covariance matrix by numerically inverting the
observed information matrix (Hessian of the negative log-likelihood at
the MLE). The log-likelihood is reconstructed from stored model
components so no original data is needed.

## Usage

``` r
# S3 method for class 'ddcm'
vcov(object, ...)
```

## Arguments

- object:

  A \`"ddcm"\` object.

- ...:

  Ignored.

## Value

A \\p \times p\\ named numeric matrix, or a matrix of \`NA\` with a
warning if the Hessian is singular or could not be computed.

## Details

For SMM and GMM models, the sandwich delta-method variance is used
instead: \$\$V(\hat\theta) = \frac{1}{n}(J^\top W J)^{-1} J^\top W
\Omega W J (J^\top W J)^{-1}\$\$ where \\J = \partial
m(\hat\theta)/\partial\theta'\\ is the numerical Jacobian of the model
moments, \\W\\ is the weight matrix used in estimation, and \\\Omega =
\text{diag}(\hat{m}) - \hat{m}\hat{m}'\\ is the multinomial variance of
the empirical moments.

The exact log-likelihood (Bellman-based) is used for all algorithms,
including models originally estimated with \`"ccp"\`. Standard errors
are therefore consistent and comparable with those from NFXP.

For finite-horizon models, \`time_ids\` must be stored in the object;
this requires fitting with the current package version.
