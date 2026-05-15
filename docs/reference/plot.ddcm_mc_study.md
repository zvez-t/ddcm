# Plot Monte Carlo study results

Produces a panel of violin/box plots showing the sampling distribution
of estimates from each estimator relative to the true parameter value.

## Usage

``` r
# S3 method for class 'ddcm_mc_study'
plot(x, param = NULL, ...)
```

## Arguments

- x:

  A \`"ddcm_mc_study"\` object.

- param:

  Character vector. Which parameters to plot. Default: all.

- ...:

  Additional graphical parameters forwarded to \[graphics::boxplot()\].

## Value

Invisibly returns \`x\`.
