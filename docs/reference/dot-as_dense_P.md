# Convert a `ddcm_transitions` object to a list of dense matrices

Replaces the repeated `lapply(P, as.matrix)` /
`lapply(unclass(P), as.matrix)` pattern throughout the codebase. Strips
the S3 class wrapper before coercion so both `dgCMatrix` (sparse) and
plain `matrix` inputs are handled correctly and without spurious S4
method overhead.

## Usage

``` r
.as_dense_P(P)
```

## Arguments

- P:

  A `"ddcm_transitions"` object, or any list of matrices.

## Value

A plain (unclassed) list of dense `matrix` objects, one per action.
