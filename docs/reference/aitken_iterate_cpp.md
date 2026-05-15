# Aitken Δ² component-wise accelerated VFI (C++)

After every pair of Bellman steps, applies the Aitken Δ² extrapolation
component-wise to accelerate convergence.

## Usage

``` r
aitken_iterate_cpp(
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

## Value

Named list: V, EV, ccp, iter, tol_achieved, converged.
