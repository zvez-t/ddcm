# Two-level multigrid warm-start VFI (C++)

Solves a coarse-grid problem first, then uses the interpolated solution
as a warm start for fine-grid VFI.

## Usage

``` r
multigrid_iterate_cpp(
  P_list,
  util,
  V_init,
  beta,
  tol = 1e-10,
  max_iter = 10000L,
  warn = TRUE,
  n_coarse = 0L,
  coarse_tol = 0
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

- n_coarse:

  Number of coarse groups. Default `max(2, min(S/5, 20))`.

- coarse_tol:

  Coarse-grid tolerance. Default `tol * 100`.

## Value

Named list: V, EV, ccp, iter, tol_achieved, converged.
