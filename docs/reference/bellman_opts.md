# Create a Bellman solver options object

Bundles the 12 Bellman-operator tuning parameters into a single
validated list. Pass the returned object to any function that accepts an
\`opts\` argument (e.g. \[ddcm()\], \[nfxp_solve()\],
\[bellman_operator()\]).

## Usage

``` r
bellman_opts(
  tol = 1e-10,
  max_iter = 10000L,
  inner_algo = c("auto", "vfi", "howard", "aitken", "steffensen", "squarem", "anderson",
    "epsilon", "newton_mpi", "sor", "randomized", "multigrid", "concave_monotone"),
  engine = c("auto", "cpp", "r"),
  error_dist = "ev1",
  m = 5L,
  k_eval = 20L,
  omega = 1.5,
  frac = 0.3,
  seed = 42L,
  n_coarse = NULL,
  coarse_tol = NULL
)
```

## Arguments

- tol:

  Convergence tolerance on the sup-norm \\\\V^{(n+1)} -
  V^{(n)}\\\_\infty\\. Default \`1e-10\`.

- max_iter:

  Maximum number of Bellman iterations. Default \`10000L\`.

- inner_algo:

  Inner-loop algorithm. One of \`"auto"\` (default, picks the best
  method by state-space size), \`"vfi"\`, \`"howard"\`, \`"aitken"\`,
  \`"steffensen"\`, \`"squarem"\`, \`"anderson"\`, \`"epsilon"\`,
  \`"newton_mpi"\`, \`"sor"\`, \`"randomized"\`, \`"multigrid"\`, or
  \`"concave_monotone"\`. See \[bellman_operator()\] for details.

- engine:

  Compute engine. One of \`"auto"\` (default), \`"cpp"\`, or \`"r"\`.

- error_dist:

  Error distribution for the private-information shock. Supported
  character values: \`"ev1"\` (default), \`"normal"\`, \`"gev"\`,
  \`"custom"\`. Can also be an object from \[make_error_dist()\].

- m:

  Anderson-mixing window size (number of past iterates). Used when
  \`inner_algo = "anderson"\`. Default \`5L\`.

- k_eval:

  Policy-evaluation steps per Newton-MPI improvement sweep. Used when
  \`inner_algo = "newton_mpi"\`. Default \`20L\`.

- omega:

  Successive-over-relaxation parameter in \\(0, 2)\\. Used when
  \`inner_algo = "sor"\`. Default \`1.5\`.

- frac:

  Fraction of states updated per asynchronous sweep. Used when
  \`inner_algo = "randomized"\`. Default \`0.3\`.

- seed:

  Random seed for the randomized async sweep. Used when \`inner_algo =
  "randomized"\`. Default \`42L\`.

- n_coarse:

  Number of coarse state groups for the multigrid warm start. Used when
  \`inner_algo = "multigrid"\`. Default \`NULL\` (auto-sized to \`max(2,
  min(S/5, 20))\`).

- coarse_tol:

  Convergence tolerance for the coarse-grid sub-problem. Used when
  \`inner_algo = "multigrid"\`. Default \`NULL\` (auto-set to \`tol \*
  100\`).

## Value

A list of class \`"bellman_opts"\` containing the validated parameters.

## Details

When \`opts\` is supplied together with individual named arguments the
\*\*individual argument takes precedence\*\* over the corresponding
field in \`opts\`. This lets callers override a single option while
inheriting the rest from a shared \`bellman_opts()\` object.

## See also

\[bellman_operator()\], \[ddcm()\], \[nfxp_solve()\]

## Examples

``` r
# Default options
opts <- bellman_opts()
opts
#> <bellman_opts>
#>   tol        : 1e-10
#>   max_iter   : 10000
#>   inner_algo : auto
#>   engine     : auto
#>   error_dist : ev1
#>   m          : 5
#>   k_eval     : 20
#>   omega      : 1.5
#>   frac       : 0.3
#>   seed       : 42

# Customise tolerance and algorithm
opts_tight <- bellman_opts(tol = 1e-12, inner_algo = "howard")
```
