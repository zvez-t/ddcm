# SQUAREM squared-extrapolation accelerated VFI (C++)

Implements the SQUAREM scheme (Varadhan & Roland 2008). Computes a
scalar step-length from two auxiliary Bellman steps and extrapolates V.
A monotone safeguard restores the plain VFI step when extrapolation
overshoots.

## Usage

``` r
squarem_iterate_cpp(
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
