# Summarise a Bayesian DDC fit

Computes and formats a credible interval table for all parameters.

## Usage

``` r
# S3 method for class 'ddcm_bayes'
summary(object, probs = c(0.025, 0.25, 0.5, 0.75, 0.975), ...)
```

## Arguments

- object:

  A \`"ddcm_bayes"\` object.

- probs:

  Numeric vector of quantile probabilities to report. Default \`c(0.025,
  0.25, 0.5, 0.75, 0.975)\`.

- ...:

  Ignored.

## Value

An object of class \`"summary.ddcm_bayes"\` (invisibly), auto-printed as
a formatted table.
