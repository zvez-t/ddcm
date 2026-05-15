# Bellman operator for the infinite-horizon DDC model

Iterates the Bellman equation \$\$V^{(n+1)}(s) =
\text{emax}\_a\\\bigl\[u(s,a) + \beta\\E\[V^{(n)}(s') \mid s,
a\]\bigr\]\$\$ until the sup-norm \\\\V^{(n+1)} - V^{(n)}\\\_\infty \<
\varepsilon\\ or \`max_iter\` is reached.

## Usage

``` r
bellman_operator(
  util,
  P,
  beta,
  tol = 1e-10,
  max_iter = 10000L,
  V_init = NULL,
  inner_algo = c("auto", "vfi", "howard", "aitken", "steffensen", "squarem", "anderson",
    "epsilon", "newton_mpi", "sor", "randomized", "multigrid", "concave_monotone"),
  engine = c("auto", "cpp", "r"),
  m = 5L,
  k_eval = 20L,
  omega = 1.5,
  frac = 0.3,
  seed = 42L,
  n_coarse = NULL,
  coarse_tol = NULL,
  error_dist = "ev1",
  error_sep = TRUE,
  n_sim_draws = 500L,
  shock_process = NULL,
  util_fn = NULL,
  theta = NULL,
  opts = NULL,
  ...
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

- inner_algo:

  Character. One of \`"vfi"\` (default), \`"howard"\`, \`"aitken"\`,
  \`"steffensen"\`, \`"squarem"\`, \`"anderson"\`, \`"epsilon"\`,
  \`"newton_mpi"\`, \`"sor"\`, \`"randomized"\`, \`"multigrid"\`, or
  \`"concave_monotone"\`. When \`"auto"\` the solver selects the best
  method based on the state-space size: \* S ≤ 50 → \`"howard"\` (exact
  sparse solve) \* S ≤ 500 → \`"squarem"\` (fast scalar extrapolation)
  \* S \> 500 → \`"anderson"\` (window mixing for large spaces)

- engine:

  Character. One of \`"auto"\` (default), \`"cpp"\`, or \`"r"\`.
  Controls the compute engine for the VFI inner loop:

  \`"auto"\`

  :   Uses the Rcpp/Armadillo C++ loop when the package was compiled
      with Rcpp; falls back to pure R otherwise.

  \`"cpp"\`

  :   Forces the C++ path. Falls back to pure R with a message if Rcpp
      is not available.

  \`"r"\`

  :   Always uses the pure-R reference implementation.

- m:

  Integer. Anderson-mixing window size (number of past iterates). Used
  when \`inner_algo = "anderson"\`. Default \`5L\`.

- k_eval:

  Integer. Policy-evaluation steps per Newton-MPI improvement sweep.
  Used when \`inner_algo = "newton_mpi"\`. Default \`20L\`.

- omega:

  Numeric. Successive-over-relaxation parameter in (0, 2). Used when
  \`inner_algo = "sor"\`. Default \`1.5\`.

- frac:

  Numeric. Fraction of states updated per asynchronous sweep. Used when
  \`inner_algo = "randomized"\`. Default \`0.3\`.

- seed:

  Integer. Random seed for reproducibility of the randomized async
  sweep. Used when \`inner_algo = "randomized"\`. Default \`42L\`.

- n_coarse:

  Integer. Number of coarse state groups for the multigrid warm start.
  Used when \`inner_algo = "multigrid"\`. Default \`max(2, min(S/5,
  20))\`.

- coarse_tol:

  Numeric. Convergence tolerance for the coarse-grid sub-problem. Used
  when \`inner_algo = "multigrid"\`. Default \`tol \* 100\`.

- error_dist:

  Character scalar or object from \[make_error_dist()\]. Controls the
  private-information shock distribution used in the Emax and CCP
  computations. Supported values are \`"ev1"\` (default), \`"normal"\`,
  \`"gev"\`, and \`"custom"\`. Non-EV1 distributions automatically route
  to the pure-R Bellman path because the compiled Bellman kernels encode
  the EV1 log-sum formula.

- error_sep:

  Logical. \`TRUE\` (default) assumes additive-separable utility.
  \`FALSE\` activates the non-separable / correlated-error Monte Carlo
  Bellman path.

- n_sim_draws:

  Positive integer. Number of Monte Carlo draws used by the
  non-separable Bellman path. Ignored when \`error_sep = TRUE\`.

- shock_process:

  Optional named list describing the latent shock process used when
  \`error_sep = FALSE\`. See \[draw_shocks()\].

- util_fn:

  Optional utility closure used by the non-separable path when the shock
  enters utility non-linearly.

- theta:

  Optional parameter vector forwarded to \`util_fn\` in the
  non-separable path.

- opts:

  An optional \[bellman_opts()\] object. When supplied, it provides
  defaults for all Bellman tuning parameters (\`tol\`, \`max_iter\`,
  \`inner_algo\`, \`engine\`, \`error_dist\`, \`m\`, \`k_eval\`,
  \`omega\`, \`frac\`, \`seed\`, \`n_coarse\`, \`coarse_tol\`); any
  explicitly named argument still takes precedence.

- ...:

  Additional arguments passed to the selected inner-loop function.

## Value

A named list:

- \`V\`:

  Numeric vector of length S — converged value function.

- \`EV\`:

  S × K matrix — expected continuation values.

- \`ccp\`:

  S × K matrix — conditional choice probabilities \\P(a \mid s)\\ under
  logit errors.

- \`iter\`:

  Integer — number of iterations taken.

- \`tol_achieved\`:

  Numeric — sup-norm at convergence.

- \`converged\`:

  Logical — whether the tolerance was met.

## See also

\[bellman_finite()\], \[nfxp_solve()\], \[ccp_solve()\]
