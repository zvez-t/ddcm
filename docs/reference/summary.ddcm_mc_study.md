# Summarise a Monte Carlo study result

Computes and prints bias, root-mean-squared error (RMSE), mean absolute
deviation (MAD), and convergence rate for every (estimator, parameter)
pair.

## Usage

``` r
# S3 method for class 'ddcm_mc_study'
summary(object, ...)
```

## Arguments

- object:

  A \`"ddcm_mc_study"\` object.

- ...:

  Ignored.

## Value

Invisibly returns a \`data.table\` with the summary statistics.
