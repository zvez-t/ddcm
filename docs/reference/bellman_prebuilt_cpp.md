# Bellman VFI using a pre-cached sp_mat collection

Identical to \[bellman_iterate_cpp()\] but accepts the \`XPtr\` returned
by \[pack_transitions_cpp()\], so the dgCMatrix S4 parse is skipped
entirely.

## Usage

``` r
bellman_prebuilt_cpp(
  cache,
  util,
  V_init,
  beta,
  tol = 1e-10,
  max_iter = 10000L,
  warn = TRUE
)
```

## Arguments

- cache:

  External pointer from \[pack_transitions_cpp()\].

- util:

  Numeric matrix, S x K.

- V_init:

  Numeric vector, length S.

- beta, tol, max_iter, warn:

  Same as \[bellman_iterate_cpp()\].

## Value

Same named list as \[bellman_iterate_cpp()\].
