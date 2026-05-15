# Anderson mixing accelerated VFI (C++)

Maintains a window of `m` past residuals and solves a small
least-squares problem to find the optimal affine combination.

## Usage

``` r
anderson_iterate_cpp(
  P_list,
  util,
  V_init,
  beta,
  tol = 1e-10,
  max_iter = 10000L,
  warn = TRUE,
  m = 5L
)
```

## Arguments

- P_list:

  R list of K dgCMatrix sparse S × S transition matrices.

- util:

  S × K numeric utility matrix.

- V_init:

  Starting value vector, length S.

- beta:

  Discount factor.

- tol:

  Sup-norm convergence tolerance.

- max_iter:

  Maximum iterations.

- warn:

  Warn on non-convergence.

- m:

  Window size (past iterates to retain). Default 5.

## Value

Named list: V, EV, ccp, iter, tol_achieved, converged.
