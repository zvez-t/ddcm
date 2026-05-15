# Successive over-relaxation (SOR) Gauss-Seidel VFI (C++)

Updates states sequentially, immediately re-using updated values.
`omega = 1` is Gauss-Seidel; `omega > 1` is SOR.

## Usage

``` r
sor_iterate_cpp(
  P_list,
  util,
  V_init,
  beta,
  tol = 1e-10,
  max_iter = 10000L,
  warn = TRUE,
  omega = 1.5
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

- omega:

  Relaxation parameter in (0, 2). Default 1.5.

## Value

Named list: V, EV, ccp, iter, tol_achieved, converged.
