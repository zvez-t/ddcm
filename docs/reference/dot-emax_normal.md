# Emax under Normal errors — Monte Carlo

Called by \[emax_fn()\] when \`error_dist = "normal"\`. Uses the
compiled \[emax_normal_cpp()\] when available, otherwise falls back to a
pure-R loop.

## Usage

``` r
.emax_normal(v, error_dist = "normal", ...)
```

## Arguments

- v:

  Numeric matrix, S × K.

- error_dist:

  Character \`"normal"\` or a list from \[make_error_dist()\].

- ...:

  Ignored.

## Value

Numeric vector of length S.
