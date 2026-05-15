# Emax via general Monte Carlo from user-supplied draws

For each state row computes the average of the row-wise maximum of
\`v\[s, \] + draws\[r, \]\` over all R rows of \`draws\`. The caller is
responsible for pre-generating the draw matrix (e.g. quasi-MC,
antithetic variates, or importance sampling).

## Usage

``` r
emax_mc_cpp(v, draws)
```

## Arguments

- v:

  Numeric matrix, S × K. Choice-specific values.

- draws:

  Numeric matrix, R × K. One row of shock realisations per draw; columns
  correspond to actions.

## Value

Numeric vector of length S.
