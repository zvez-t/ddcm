# Variance-covariance matrix for a CCP / NPL estimator

Returns the variance-covariance matrix of \\\hat\theta\\. When the
object was fitted with the current version of the package, the Hessian
of the pseudo log-likelihood is pre-computed inside \[ccp_solve()\] and
cached as \`\$hessian\`/\`\$vcov\`; this method simply returns that
cache. For legacy objects that lack the cache, the Hessian is recomputed
via \[stats::optimHess()\].

## Usage

``` r
# S3 method for class 'ddcm_ccp'
vcov(object, ...)
```

## Arguments

- object:

  A \`"ddcm_ccp"\` object.

- ...:

  Ignored.

## Value

Numeric matrix of dimension \`p x p\`, or a matrix of \`NA\` values when
the Hessian is singular.
