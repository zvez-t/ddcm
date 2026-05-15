# Howard's policy-function iteration — C++/Armadillo

Alternates between a greedy CCP policy-improvement step and policy
evaluation. For smaller problems this uses an exact sparse direct solve;
for larger problems it switches to modified policy iteration, which
avoids repeatedly rebuilding the policy-weighted sparse matrix and is
often substantially faster in practice.

## Usage

``` r
howard_iterate_cpp(
  P_list,
  util,
  V_init,
  beta,
  tol = 1e-10,
  max_iter = 500L,
  warn = TRUE
)
```

## Arguments

- P_list:

  R list of K dgCMatrix sparse S x S transition matrices.

- util:

  Numeric matrix, S x K.

- V_init:

  Numeric vector, length S.

- beta:

  Discount factor in \[0, 1).

- tol:

  Convergence tolerance on sup-norm of delta-V.

- max_iter:

  Maximum Howard sweeps.

- warn:

  Warn on non-convergence.

## Value

Named list: V, EV, ccp, iter, tol_achieved, converged.
