# Pure-R Bellman VFI — reference implementation

Thin wrapper around the pure-R VFI body so \`test-rcpp.R\` can invoke it
explicitly by name without having to set \`engine = "r"\` on every call.
This avoids any risk of accidentally routing to the C++ path during
numerical-equivalence tests.

## Usage

``` r
bellman_iterate_r_ref(util, P, beta, tol, max_iter, V_init, error_dist = "ev1")
```
