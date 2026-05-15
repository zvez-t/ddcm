# Pre-convert a ddcm_transitions object for the C++ hot path

Calls \[pack_transitions_cpp()\] once to parse the R S4 dgCMatrix slots
and store the resulting \`arma::sp_mat\` objects in a heap-allocated C++
struct managed by an R external pointer (\`XPtr\`). Pass the returned
object to \[bellman_prebuilt_cpp()\] / \[howard_prebuilt_cpp()\] so the
conversion is done exactly once per NFXP estimation, not on every
likelihood evaluation.

## Usage

``` r
.ddcm_prebuilt_transitions(P)
```

## Arguments

- P:

  A \`ddcm_transitions\` object.

## Value

An R external pointer (\`XPtr\<SpMatCache\>\`), or \`NULL\`.

## Details

Returns \`NULL\` silently when Rcpp is not available.
