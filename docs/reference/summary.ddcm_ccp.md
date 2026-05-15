# Summarise a CCP / NPL fitted model

Prints a formatted coefficient table with estimates, standard errors,
z-statistics and p-values. Standard errors are computed via
\[vcov.ddcm_ccp()\].

## Usage

``` r
# S3 method for class 'ddcm_ccp'
summary(object, ...)
```

## Arguments

- object:

  A \`"ddcm_ccp"\` object.

- ...:

  Ignored.

## Value

An object of class \`"summary.ddcm_ccp"\` (invisibly).
