# Trace plots and posterior density plots for a Bayesian DDC fit

Produces a two-panel figure per parameter: the MCMC trace plot on the
left and the marginal posterior density on the right. If bayesplot is
installed it is used; otherwise base R graphics are used as a fallback.

## Usage

``` r
# S3 method for class 'ddcm_bayes'
plot(x, pars = NULL, type = "both", ...)
```

## Arguments

- x:

  A \`"ddcm_bayes"\` object.

- pars:

  Character vector of parameter names to plot. Default: all.

- type:

  Character. \`"both"\` (default), \`"trace"\`, or \`"density"\`.

- ...:

  Ignored.

## Value

Invisibly returns \`x\`.
