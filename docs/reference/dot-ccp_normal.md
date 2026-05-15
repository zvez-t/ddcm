# Conditional choice probabilities under Normal errors — Monte Carlo

Called by \[ccp_fn()\] when \`error_dist = "normal"\`.

## Usage

``` r
.ccp_normal(v, error_dist = "normal", ...)
```

## Arguments

- v:

  Numeric matrix, S × K.

- error_dist:

  Character \`"normal"\` or a list from \[make_error_dist()\].

- ...:

  Ignored.

## Value

Numeric matrix, S × K, row-stochastic.
