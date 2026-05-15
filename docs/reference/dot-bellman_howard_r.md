# Howard's policy-function iteration for the infinite-horizon DDC model

Internal implementation called by \[bellman_operator()\] when
\`inner_algo = "howard"\`. Alternates between: 1. \*\*Policy
evaluation\*\* — exact linear solve \\(I - \beta P\_\pi) V = u\_\pi\\
via \[Matrix::solve()\]. 2. \*\*Policy improvement\*\* — CCP update from
the new V via softmax.

## Usage

``` r
.bellman_howard_r(util, P, beta, tol, max_iter, V_init, error_dist = "ev1")
```

## Arguments

- util, P, beta, tol, max_iter:

  Same as \[bellman_operator()\].

- V_init:

  Starting value vector of length S.

## Value

Same named list as \[bellman_operator()\].

## Details

Converges in far fewer iterations than plain VFI on well-behaved
problems because the linear solve gives the \*exact\* value of the
current policy in one step (rather than iterating it to convergence).
