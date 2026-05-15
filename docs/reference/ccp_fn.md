# Conditional choice probabilities — dispatches on error distribution

Computes \\P(a \mid s; \theta)\\ for each state row of \`v\`, using the
specified error distribution.

## Usage

``` r
ccp_fn(v, error_dist = "ev1", ...)
```

## Arguments

- v:

  Numeric matrix, S × K.

- error_dist:

  Character scalar or list from \[make_error_dist()\]. Default
  \`"ev1"\`.

- ...:

  Additional arguments forwarded to the active back-end.

## Value

Numeric matrix, S × K, with rows summing to 1.

## Details

\| \`error_dist\` \| Formula \| \|—\|—\| \| \`"ev1"\` \| Logit softmax
(analytic) \| \| \`"normal"\` \| Monte Carlo frequency estimator \| \|
\`"gev"\` \| Single-nest nested-logit formula (analytic) \| \|
\`"custom"\` \| User-supplied function in \`error_dist\$ccp_fn\` \|

## See also

\[emax_fn()\], \[make_error_dist()\]
