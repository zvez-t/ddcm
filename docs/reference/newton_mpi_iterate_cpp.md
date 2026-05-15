# Modified Policy Iteration (Newton-MPI) VFI (C++)

Alternates between policy improvement and `k_eval` policy-evaluation
steps. `k_eval = 1` equals VFI; large `k_eval` approaches Howard's exact
PI.

## Usage

``` r
newton_mpi_iterate_cpp(
  P_list,
  util,
  V_init,
  beta,
  tol = 1e-10,
  max_iter = 10000L,
  warn = TRUE,
  k_eval = 20L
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

- k_eval:

  Policy-evaluation steps per improvement. Default 20.

## Value

Named list: V, EV, ccp, iter, tol_achieved, converged.
