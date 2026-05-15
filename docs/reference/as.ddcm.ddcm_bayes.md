# Convert a Bayesian DDC fit to a point-estimate \`"ddcm"\` object

Extracts the posterior mean of \\\theta\\, solves the Bellman equation
to full convergence at that point, and wraps the result as a
\`"ddcm_nfxp"\`-like object. All standard S3 methods (\`predict()\`,
\`simulate()\`, \`vcov()\`, \`coef()\`, etc.) then work unchanged.

## Usage

``` r
# S3 method for class 'ddcm_bayes'
as.ddcm(x, ...)
```

## Arguments

- x:

  A \`"ddcm_bayes"\` object from \[ddcm_bayes()\].

- ...:

  Ignored.

## Value

A list of class \`c("ddcm_nfxp", "ddcm")\`.

## See also

\[ddcm_bayes()\], \[nfxp_solve()\]
