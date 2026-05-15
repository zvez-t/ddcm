# Randomised asynchronous VFI (C++)

Updates a random subset of states per sweep.

## Usage

``` r
randomized_iterate_cpp(
  P_list,
  util,
  V_init,
  beta,
  tol = 1e-10,
  max_iter = 10000L,
  warn = TRUE,
  frac = 0.3,
  seed = 42L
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

- frac:

  Fraction of states updated per sweep. Default 0.3.

- seed:

  Random seed. Default 42.

## Value

Named list: V, EV, ccp, iter, tol_achieved, converged.
