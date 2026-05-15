# Monotone concavity argmax-bounding VFI (C++)

Exploits a monotone optimal policy to restrict per-state argmax search.
The lower bound of the argmax scan is advanced from the previous state's
optimum. Best for problems with a concave value function and ordered
action space.

## Usage

``` r
concave_monotone_iterate_cpp(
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
