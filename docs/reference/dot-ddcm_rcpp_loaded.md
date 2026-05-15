# Check whether the Rcpp acceleration layer was compiled and loaded

Returns \`TRUE\` when the compiled \`bellman_iterate_cpp\` native
routine is actually callable, i.e. the package shared library was
compiled with Rcpp \*\*and\*\* has been loaded into the current session.

## Usage

``` r
.ddcm_rcpp_loaded()
```

## Details

The check works by probing the symbol via \[getNativeSymbolInfo()\] with
a fallback to a safe test \`.Call()\`, handling both the standard
\`library(ddcm)\` load path and the \`pkgload::load_all()\` path used by
\`devtools\` / \`testthat\`.
