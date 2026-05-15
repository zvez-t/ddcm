# Bellman value-function iteration — C++/Armadillo inner loop

Bellman value-function iteration — C++/Armadillo inner loop

## Usage

``` r
bellman_iterate_cpp(
  P_list,
  util,
  V_init,
  beta,
  tol = 1e-10,
  max_iter = 10000L,
  warn = TRUE
)
```

## Arguments

- P_list:

  R list of K dgCMatrix sparse S x S transition matrices.

- util:

  Numeric matrix, S x K. Per-period utilities.

- V_init:

  Numeric vector, length S. Starting value function.

- beta:

  Discount factor in \[0, 1).

- tol:

  Sup-norm convergence tolerance.

- max_iter:

  Maximum VFI iterations.

- warn:

  Warn when max_iter reached without convergence.

## Value

Named list: V, EV, ccp, iter, tol_achieved, converged.
