# Compute choice-specific continuation values

Computes the S x K matrix of expected continuation values \\EV(s,a) =
\sum\_{s'} P(s' \mid s, a)\\ V(s')\\ for every state-action pair by
multiplying each sparse transition matrix against the current value
vector.

## Usage

``` r
compute_ev(P, V)
```

## Arguments

- P:

  A \`ddcm_transitions\` list of K sparse S x S matrices.

- V:

  Numeric vector of length S.

## Value

Numeric matrix with S rows and K columns. Entry (s, a) equals the
probability-weighted sum of V over next-period states under action a.
