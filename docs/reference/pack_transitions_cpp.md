# Convert a dgCMatrix list to a cached C++ sp_mat collection (XPtr)

Parses each S4 dgCMatrix slot exactly once and stores the resulting
\`arma::sp_mat\` objects in a heap-allocated struct managed by an R
external pointer. Pass the returned object to \[bellman_prebuilt_cpp()\]
or \[howard_prebuilt_cpp()\] to eliminate per-call S4 parsing overhead.

## Usage

``` r
pack_transitions_cpp(P_list)
```

## Arguments

- P_list:

  R list of K dgCMatrix S x S transition matrices.

## Value

An R external pointer wrapping the cached sp_mat collection.
