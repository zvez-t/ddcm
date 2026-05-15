# Modified Policy Iteration (Newton-MPI) VFI (pure R)

After each greedy policy-improvement step, evaluates the policy for
`k_eval` steps. `k_eval = 1` equals VFI; large `k_eval` approaches
Howard's exact PI.

## Usage

``` r
bellman_newton_mpi_r(
  util,
  P,
  beta,
  tol = 1e-10,
  max_iter = 10000L,
  V_init = NULL,
  k_eval = 20L,
  error_dist = "ev1"
)
```

## Arguments

- util:

  Numeric matrix, S rows × K columns. Per-period utility \\u(s, a)\\.
  The solver does \*\*not\*\* add any structural parameters; the caller
  must supply the evaluated utility matrix.

- P:

  A \`ddcm_transitions\` list of K sparse S × S transition matrices
  produced by \[estimate_transitions()\].

- beta:

  Numeric scalar in \[0, 1). Discount factor.

- tol:

  Convergence tolerance on the sup-norm. Defaults to \`1e-10\`.

- max_iter:

  Maximum number of Bellman iterations. Defaults to \`10000\`.

- V_init:

  Optional starting value vector of length S. Defaults to zero.

- k_eval:

  Number of policy-evaluation steps per improvement. Default 20.

- error_dist:

  Character scalar or object from \[make_error_dist()\]. Controls the
  private-information shock distribution used in the Emax and CCP
  computations. Supported values are \`"ev1"\` (default), \`"normal"\`,
  \`"gev"\`, and \`"custom"\`. Non-EV1 distributions automatically route
  to the pure-R Bellman path because the compiled Bellman kernels encode
  the EV1 log-sum formula.

## Value

Same named list as \[bellman_operator()\].
