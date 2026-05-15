# Howard's PI using a pre-cached sp_mat collection

Howard's PI using a pre-cached sp_mat collection

## Usage

``` r
howard_prebuilt_cpp(
  cache,
  util,
  V_init,
  beta,
  tol = 1e-10,
  max_iter = 500L,
  warn = TRUE
)
```

## Arguments

- cache:

  External pointer from \[pack_transitions_cpp()\].

- util, V_init, beta, tol, max_iter, warn:

  Same as \[howard_iterate_cpp()\].

## Value

Same named list as \[howard_iterate_cpp()\].
