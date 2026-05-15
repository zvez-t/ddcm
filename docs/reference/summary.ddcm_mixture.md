# Summarise a finite-mixture DDC model

Computes standard errors and z-values for all free parameters via the
observed information matrix (numerical Hessian of the mixture log-
likelihood, evaluated at the MLE). For EM estimates the Hessian is
computed at the EM solution.

## Usage

``` r
# S3 method for class 'ddcm_mixture'
summary(object, ...)
```

## Arguments

- object:

  A \`"ddcm_mixture"\` object.

- ...:

  Ignored.

## Value

An object of class \`"summary.ddcm_mixture"\` (invisibly).
